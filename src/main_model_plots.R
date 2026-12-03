# this script plots oMHN cross-validation performance results and final theta matrices after training

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load packages
library(jsonlite)
library(ComplexHeatmap)
library(circlize)

# set directory path that contains subdirs for each cancer type / trained MHN
base_dir <- "results"

# set absolute threshold at which to plot theta interaction string labels
interaction_threshold <- 0.3

####################################################################################################

##### load files and perform input checks
####################################################################################################

# check dirpath
if (!(is.character(base_dir) && length(base_dir) == 1 && !is.na(base_dir) && nzchar(trimws(base_dir)))) {stop("base_dir must be a single, non-empty character string.")}
if (!dir.exists(base_dir)) {stop(sprintf("base_dir does not point to an existing directory: %s", base_dir))}

# get subdirs
subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)

# iterate over subdirs looking for the necessary files
for (sd in subdirs) {
  
  # set expected paths for input event csv and oMHN subdir
  events_path <- file.path(sd, "training/events.csv")
  omhn_dir <- file.path(sd, "training")

  # check that these exist, skip subdir if not
  if (!file.exists(events_path) || !dir.exists(omhn_dir)) next

  # find required CV files - should be exactly 1 each
  scores_file <- list.files(omhn_dir, pattern = "^lambda_scores.*\\.csv$", full.names = TRUE)
  theta_file <- list.files(omhn_dir, pattern = ".*_1se\\.csv$", full.names = TRUE)
  meta_file <- list.files(omhn_dir, pattern = ".*1se_meta\\.json$", full.names = TRUE)
  if (length(scores_file) > 1) stop(sprintf("More than one lambda_scores*.csv found in: %s", omhn_dir))
  if (length(theta_file) > 1) stop(sprintf("More than one *_1se.csv found in: %s", omhn_dir))
  if (length(meta_file) > 1) stop(sprintf("More than one *1se_meta.json found in: %s", omhn_dir))

  # ignore subdir if not all 4 exist
  if (!(length(scores_file) == 1 && length(theta_file) == 1 && length(meta_file) == 1)) next

  # get the actual filepaths
  scores_path <- scores_file[[1]]
  theta_path <- theta_file[[1]]
  meta_path <- meta_file[[1]]

  # load the data
  events <- read.csv(events_path, check.names = FALSE, row.names = 1)
  scores <- read.csv(scores_path)
  theta <- read.csv(theta_path, check.names = FALSE, row.names = 1)
  meta <- jsonlite::fromJSON(meta_path)

# note we are still in the for loop
####################################################################################################

##### generate CV scores plot
####################################################################################################

  # get observation N used for training
  n_obs <- length(which(events$training_include))

  # get lambdas as multiples of observation N
  lambda_mult <- as.character(round(scores$Lambda.Value * n_obs, 2))

  # make lambda strings for plotting
  scores[["Lambda Value by N"]] <- paste0(lambda_mult, "/", n_obs)
  scores[["Lambda Value to plot"]] <- paste0(
    "lambda = ",
    scores[["Lambda Value by N"]],
    "\n= ",
    round(scores$Lambda.Value, 6)
  )

  # get score means and SEs
  mean_scores <- as.numeric(scores$Mean.Score)
  score_ses <- as.numeric(scores$Standard.Error)
  if (anyNA(mean_scores) || anyNA(score_ses)) stop(sprintf("Non-numeric Mean Score/Standard Error in: %s", scores_path))

  # get lambda seq indices
  idx <- seq_along(mean_scores)

  # get score and se of optimal lambda
  max_idx <- which.max(mean_scores)
  max_mean <- mean_scores[max_idx]
  se_max <- score_ses[max_idx]

  # get index of 1se lambda
  eligible <- which(mean_scores >= (max_mean - se_max))
  one_se_idx <- if (length(eligible) == 0) max_idx else eligible[which.max(scores$Lambda.Value[eligible])]

  # init colors for plot
  orange <- "#E69F00"
  blue <- "#56B4E9"
  point_fill <- rep("black", length(idx))
  err_col <- rep("grey70", length(idx))
  label_col <- rep("black", length(idx))

  # set colors for min and 1se lambdas
  point_fill[max_idx] <- orange
  err_col[max_idx] <- orange
  label_col[max_idx] <- orange
  if (one_se_idx != max_idx) {
    point_fill[one_se_idx] <- blue
    err_col[one_se_idx] <- blue
    label_col[one_se_idx] <- blue
  }

  # init pdf plot
  out_pdf <- file.path(omhn_dir, "cv.pdf")
  pdf(out_pdf, width = 10, height = 6)
  op <- par(no.readonly = TRUE)
  on.exit({ par(op); dev.off() }, add = TRUE)
  par(mar = c(10, 4.5, 3.5, 1) + 1, xpd = NA)
  
  # plot
  plot(
    idx, mean_scores,
    type = "n",
    xaxt = "n",
    xlab = "",
    ylab = "Mean Score",
    main = "Cross-validation mean score (± 1 SE)",
    ylim = c((min(mean_scores - score_ses) - 0.05), (max(mean_scores + score_ses) + 0.05))
  )

  # error bars: mean ± SE
  for (i in idx) {
    y0 <- mean_scores[i] - score_ses[i]
    y1 <- mean_scores[i] + score_ses[i]
    segments(i, y0, i, y1, col = err_col[i], lwd = 2)
    segments(i - 0.12, y0, i + 0.12, y0, col = err_col[i], lwd = 2)
    segments(i - 0.12, y1, i + 0.12, y1, col = err_col[i], lwd = 2)
  }

  # points with black outline always
  points(idx, mean_scores, pch = 21, bg = point_fill, col = "black", cex = 1)

  # x-axis ticks + colored labels (manual labels to allow per-label color)
  axis(1, at = idx, labels = FALSE)
  
  # push labels below plot area
  usr <- par("usr")
  y_lab <- usr[3] - 0.08 * (usr[4] - usr[3])  

  # plot lambda labels
  text(
    x = idx,
    y = y_lab,
    labels = scores[["Lambda Value to plot"]],
    srt = 45,
    adj = 1,
    cex = 1,
    col = label_col
  )
  # shut off plotting device
  dev.off()

# note we are still in the for loop
####################################################################################################

##### generate heatmap of final theta
####################################################################################################

 # copy theta and extract base rates on diagonal
 theta_body <- theta
 base_rates <- c()
 for (r in rownames(theta_body)) {
    for (c in colnames(theta_body)) {
        if (r == c) {base_rates <- c(base_rates, theta_body[r, c]); theta_body[r, c] <- NA}
    }
 }
 theta_body <- as.matrix(theta_body)

 # make colormaps
 base_rate_cmap = colorRamp2(c(floor(min(base_rates)), ceiling(max(base_rates))), c("white", "#0072B2"))
 theta_cmap = colorRamp2(c(floor(min(theta_body, na.rm = T)), 0, ceiling(max(theta_body, na.rm = T))), c("#E69F00", "white", "#009E73"))

 # make legends
 theta_legend = Legend(col_fun = theta_cmap, title = "Dependencies", at = c(floor(min(theta_body, na.rm = T)), 0, ceiling(max(theta_body, na.rm = T))), direction = "horizontal", legend_width = unit(5, "cm"), grid_height = unit(1.5, "cm"), border = "black", title_gp = gpar(cex = 1.5, fontface = "bold"))
 base_rate_legend = Legend(col_fun = base_rate_cmap, title = "Base Rates", at = c(floor(min(base_rates)), ceiling(max(base_rates))), direction = "horizontal", legend_width = unit(5, "cm"), grid_height = unit(1.5, "cm"), border = "black", title_gp = gpar(cex = 1.5, fontface = "bold"))
 legend_packed = packLegend(theta_legend, base_rate_legend, direction = "horizontal", column_gap = unit(2, "cm"))
 
 # make column order
 col_order <- c(which(grepl("(SV)", colnames(theta_body), fixed = T)), which(grepl("(M)", colnames(theta_body), fixed = T)), which(grepl("(Amp)", colnames(theta_body), fixed = T)), which(grepl("(Del)", colnames(theta_body), fixed = T)))

 # make row order
 row_order <- c(which(grepl("(SV)", rownames(theta_body), fixed = T)), which(grepl("(M)", rownames(theta_body), fixed = T)), which(grepl("(Amp)", rownames(theta_body), fixed = T)), which(grepl("(Del)", rownames(theta_body), fixed = T)), nrow(theta_body))

 # set up heatmap
 HM <- Heatmap(theta_body, col = theta_cmap,
               cluster_rows = F, cluster_columns = F,
               show_heatmap_legend = F,
               rect_gp = gpar(col = "lightgrey", lwd = 1),
               row_names_side = "left",
               row_names_gp = gpar(cex = 1),
               column_names_side = "top",
               column_names_rot = 45,
               column_names_gp = gpar(cex = 1),
               row_gap = unit(4, "mm"), column_gap = unit(4, "mm"),
               border = c("black"),
               row_title = NULL,
               column_title = NULL,
               row_order = row_order, column_order = col_order,
               cell_fun = function(j, i, x, y, width, height, fill) {
                 if (i != j) {
                   if (abs(theta_body[i, j]) >= interaction_threshold) {
                     grid.text(sprintf("%.1f", theta_body[i, j]), x, y, gp = gpar(fontsize = 6))
                   }
                 }
               },
               left_annotation =
                rowAnnotation(
                    brs = anno_simple(
                    c(base_rates, 1),
                    pch = c(round(base_rates, 1), ""),
                    col = base_rate_cmap,
                    border = TRUE,
                    width = unit(1, "cm"),
                    pt_size = unit(4, "mm")
                    ),
                    show_annotation_name = FALSE
                )
                )


  # init pdf plot
  out_pdf <- gsub(".csv", ".pdf", theta_file, fixed = TRUE)
  pdf(out_pdf, width = 16, height = 16)
  op <- par(no.readonly = TRUE)
  on.exit({ par(op); dev.off() }, add = TRUE)

 # draw heatmap and legend
 draw(HM, padding = unit(c(3, 2, 1, 2), "cm"))
 draw(legend_packed, x = unit(25, "cm"), y = unit(0.2, "cm"), just = c("right", "bottom"))
 
 # shut off plotting device
 dev.off()

}

####################################################################################################



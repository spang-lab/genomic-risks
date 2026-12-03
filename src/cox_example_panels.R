# draws the two example panels of the prognostic Cox figure for one CIViC item, each as a PDF of the
# size src/assemble_plos_figures.R places it at: an oncoprint of the events that most strongly modify
# the item's genomic event, the target (panel A, left), and the Kaplan-Meier curves of raw overall
# survival in the target's three groups, present, high and normal risk (panel B, right). they sit
# side by side above the prognostic overview table that src/cox_downstream.R draws (panel C)
#
# - the oncoprint covers every patient of the MHN of the item's cancer type: those who carry the
#   target, then the others by descending risk score, split at the high-risk threshold. its rows are
#   the target's events and the three strongest promoting and inhibiting events, as onco_data() in
#   src/helpers.R chooses them; plot_onco() there draws the full version of the same oncoprint. the
#   high-risk patients are drawn several times as wide as the others, so that their block can be told
#   apart beside the two far larger ones. the factor is printed when the script runs
# - the Kaplan-Meier curves are drawn on the patients and outcomes of the item's stored discrete OS
#   fit, read off its model frame, with a note on the item's adjusted HRs above the legend. the axis
#   ends where fewer than 10 patients remain at risk. ggsurvfit draws the curves with their pointwise
#   95% confidence bands
#
# reads src/cox_analysis.R's fit store and the MHN's training data and risk scores, so run those first.
# writes results/misc/cox/example_<id>_oncoprint.pdf and example_<id>_km.pdf

##### set up env
####################################################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
  library(ComplexHeatmap)
  library(ggsurvfit)
})
source("src/helpers.R")

# the item the panels show; the note above its KM panel's legend, filled in with its EID and the stored
# fit's adjusted HRs, broken into lines by hand to stay within the legend's width; and where the panels go
example_id <- 1412
example_note <- "EID%d: Adjusted HRs\n%s (present) and\n%s (high-risk), see Fig. 3C."
out_dir <- "results/misc/cox"

# the MHN directory of each CIViC cancer type
type_dirs <- c("Colorectal Cancer" = "bowel", "Breast Cancer" = "breast", "Non-Small Cell Lung Cancer" = "lung",
               "Pancreatic Cancer" = "pancreas", "Prostate Cancer" = "prostate")

# the score at or above which a patient counts as high risk (project-wide convention)
high_risk_threshold <- 2/3

# the panels' size: half the PLOS page width each, and as tall as the prognostic overview table of
# src/cox_downstream.R (398 pt) leaves of the figure's 8.25 in (594 pt). the height is set in points,
# since cairo_pdf truncates page sizes to whole points. the left 6 mm hold the panel letter
panel_w <- 7.5 / 2
panel_h <- (594 - 398) / 72
left_mm <- 6

# text: Arial, every text at 8 pt, the PLOS minimum
font_family <- "Arial"
base_pt <- 8

# how many times as wide a high-risk patient is drawn as the others
high_width <- 8

# colours: one per KM group, borrowed from the cancer types of src/cox_downstream.R's tables (breast
# for normal risk, colorectal for high risk, prostate for present), and the order the KM curves are
# drawn in, the last on top. the oncoprint names its rows in the colour of the group they go with: the
# target's own events as present, its promoting events as high and its inhibiting ones as normal risk
group_cols <- c(normal_risk = "#56B4E9", high_risk = "#E69F00", present = "#D55E00")
draw_order <- c("present", "normal_risk", "high_risk")
row_cols <- c(target = group_cols[["present"]], promoting = group_cols[["high_risk"]],
              inhibiting = group_cols[["normal_risk"]])
ink <- "#0b0b0b"; ink_2 <- "#52514e"; grid_col <- "#e1e0d9"

check_font(font_family)

# the item, its target's events, and the directory of its cancer type's MHN
civic <- read.csv("data/prepped/civic_annotated.csv")
H <- civic[civic$evidence_id == example_id, ]
stopifnot(nrow(H) == 1, H$evidence_type == "Prognostic", H$CANCER_TYPE %in% names(type_dirs))
targets <- strsplit(H$mhn_events, " OR ", fixed = TRUE)[[1]]
mhn_dir <- file.path("results", type_dirs[[H$CANCER_TYPE]])

####################################################################################################

##### panel A: oncoprint
####################################################################################################

# the MHN's patients, its parameters and the target's risk scores, as the CIViC risk file holds them
events_df <- read.csv(file.path(mhn_dir, "training/events.csv"), check.names = FALSE, row.names = 1)
events <- as.matrix(events_df[, colnames(events_df) != "training_include", drop = FALSE])
theta <- as.matrix(read.csv(file.path(mhn_dir, "training/theta_sym_1se.csv"), check.names = FALSE, row.names = 1))
theta <- theta[rownames(theta) != "Observation", , drop = FALSE]
risks <- read.csv(file.path(mhn_dir, "simulation/civic_event_risks.csv"), check.names = FALSE, row.names = 1)
stopifnot(identical(rownames(risks), rownames(events)), H$mhn_events %in% colnames(risks))
target_risk <- setNames(risks[, H$mhn_events], rownames(risks))

# what the oncoprint shows: the target's events and its three strongest modifiers of each sign
d <- onco_data(theta, events, targets, target_risk, high_risk_threshold, n_top = 3, show_target = TRUE)

# each high-risk patient drawn as high_width columns side by side, all of them its own
copies <- ifelse(d$col_split == "high", high_width, 1)
column <- rep(seq_along(copies), copies)
mat <- d$mat[, column, drop = FALSE]
risk <- d$risk[column]
col_split <- d$col_split[column]
col_order <- unlist(lapply(d$col_order, function(j) which(column == j)))
rownames(mat) <- d$row_events
cat(sprintf("oncoprint: %d patients present, %d high risk, %d normal; high-risk patients drawn %d times as wide, %.0f%% of the width\n",
            sum(d$col_split == "present"), sum(d$col_split == "high"), sum(d$col_split == "normal"),
            high_width, 100 * mean(col_split == "high")))

# the risk scores above the columns, with their axis on the right, before the annotation's name
top_anno <- HeatmapAnnotation(
  "Event risk" = anno_points(risk, pch = 16, size = unit(0.5, "mm"), ylim = c(0, 1),
                             axis_param = list(side = "right", at = c(0, 0.5, 1), labels_rot = 0,
                                               gp = gpar(fontsize = base_pt))),
  annotation_name_gp = gpar(fontsize = base_pt), annotation_name_side = "right", annotation_name_rot = 0)

onco <- suppressMessages(oncoPrint(
  list(events = mat),
  alter_fun = list(events = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                                           gp = gpar(fill = "black", col = NA))),
  col = c(events = "black"),
  row_split = d$row_split,
  column_split = col_split,
  row_order = d$row_order,
  column_order = col_order,
  show_pct = FALSE,
  right_annotation = NULL,
  top_annotation = top_anno,
  row_names_gp = gpar(fontsize = base_pt, col = row_cols[as.character(d$row_split)]),
  # the blocks carry no titles; an empty one still takes a line's height of width unless it lies flat
  row_title = rep("", nlevels(d$row_split)),
  row_title_rot = 0,
  column_title_gp = gpar(fontsize = base_pt),
  row_gap = unit(0.5, "mm"),
  column_gap = unit(0.5, "mm"),
  show_heatmap_legend = FALSE,
  border = TRUE))

# draw the oncoprint, cross out the present patients' empty risk box, dash the high-risk threshold
draw_onco <- function() {
  pushViewport(viewport(x = unit(left_mm, "mm"), width = unit(1, "npc") - unit(left_mm, "mm"),
                        just = "left"))
  draw(onco, newpage = FALSE, padding = unit(c(2, 0, 2, 2), "mm"))
  upViewport()
  slices <- levels(col_split)
  decorate_annotation("Event risk", slice = match("present", slices), {
    grid.lines(c(0, 1), c(0, 1), gp = gpar(col = ink, lwd = 0.5))
    grid.lines(c(0, 1), c(1, 0), gp = gpar(col = ink, lwd = 0.5))
  })
  for (s in setdiff(slices, "present"))
    decorate_annotation("Event risk", slice = match(s, slices),
                        grid.lines(unit(c(0, 1), "npc"), unit(rep(high_risk_threshold, 2), "native"),
                                   gp = gpar(col = "firebrick", lty = "dashed", lwd = 0.8)))
}

file <- file.path(out_dir, sprintf("example_%d_oncoprint.pdf", example_id))
cairo_pdf(file, width = panel_w, height = panel_h, pointsize = base_pt, family = font_family)
draw_onco()
invisible(dev.off())
cat("wrote", file, "\n")

####################################################################################################

##### panel B: Kaplan-Meier curves
####################################################################################################

# the patients and outcomes the item's stored discrete OS fit was made on, by KM group. survfit2() is
# ggsurvfit's survfit(), which lets it name the groups without "group="
fit <- readRDS("results/misc/cox/civic_fit_store.rds")[[sprintf("%d__discrete__OS", example_id)]]
stopifnot(!is.null(fit), identical(levels(fit$model$risk), names(group_cols)))
outcome <- fit$model[[1]]
km_data <- data.frame(months = outcome[, "time"] / (365.2425 / 12), death = outcome[, "status"],
                      group = fit$model$risk)
km <- survfit2(Surv(months, death) ~ group, data = km_data, conf.type = "log-log")

# per group: patients, deaths and median survival, for the figure's legend
med <- summary(km)$table
cat("\nKaplan-Meier groups, from the stored discrete OS fit:\n")
print(data.frame(group = names(group_cols), patients = as.vector(table(km_data$group)),
                 deaths = as.vector(tapply(km_data$death, km_data$group, sum)),
                 median_months = round(unname(med[paste0("group=", names(group_cols)), "median"]), 1)),
      row.names = FALSE)

# the axis ends where fewer than 10 patients remain at risk overall, the last tick rounded up to a year
at_risk <- summary(survfit(Surv(months, death) ~ 1, data = km_data), times = 0:240, extend = TRUE)
x_max <- 12 * ceiling(max(at_risk$time[at_risk$n.risk >= 10]) / 12)
breaks <- seq(0, x_max, by = 12)

# the note's HRs, present and high risk against normal risk, formatted as the overview table prints them
hr <- sprintf("%.2f", exp(coef(fit)[c("riskpresent", "riskhigh_risk")]))
note <- sprintf(example_note, example_id, hr[1], hr[2])

base_theme <- theme_minimal(base_size = base_pt, base_family = font_family) +
  theme(text = element_text(size = base_pt, colour = ink_2), axis.text = element_text(size = base_pt, colour = ink_2),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = grid_col, linewidth = 0.25),
        plot.margin = margin(1, 2, 1, left_mm, unit = "mm"))
x_scale <- scale_x_continuous(breaks = breaks, expand = expansion(mult = c(0.07, 0.04)))

# ggsurvfit draws the risk table as a ggplot of its own and adds this list to it: the curves' x scale,
# so that its grid lines run under the ticks, and short group names
table_theme <- list(
  base_theme +
    # each group named in its curve's colour, bottom to top. ggplot2 warns that one colour per label is
    # not officially supported, and draws them
    theme(axis.text.x = element_blank(),
          axis.text.y = suppressWarnings(element_text(size = base_pt, colour = group_cols[rev(names(group_cols))])),
          plot.title = element_text(size = base_pt, colour = ink_2, margin = margin(b = 1)),
          plot.title.position = "plot"),
  x_scale,
  scale_y_discrete(labels = c(present = "present", high_risk = "high", normal_risk = "normal")),
  labs(x = NULL, y = NULL))

# the curves with their pointwise 95% confidence bands (survfit's default, log-log transformed) and their
# censoring times marked, the groups in drawing order; each curve stops at its last patient or at the
# panel's edge. below them, the patients at risk under each tick
km_plot <- ggsurvfit(km, linewidth = 0.5, theme = base_theme) +
  aes(group = factor(strata, levels = draw_order)) +
  add_confidence_interval(alpha = 0.25) +
  add_censor_mark(shape = "|", size = 1.2, show.legend = FALSE) +
  add_risktable(risktable_stats = "n.risk", stats_label = "patients alive and in follow-up", risktable_height = 0.24,
                theme = table_theme, size = base_pt / .pt, colour = ink_2, family = font_family) +
  # the note stands as the legend's title, so that it sits right above the groups
  scale_colour_manual(values = group_cols, breaks = names(group_cols), name = note,
                      labels = c("normal genomic event risk", "high genomic event risk", "genomic event present")) +
  scale_fill_manual(values = group_cols, guide = "none") +
  x_scale +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0%", "50%", "100%"),
                     expand = expansion(mult = c(0.02, 0.02))) +
  coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1)) +
  labs(x = "months since sequencing", y = "overall survival") +
  theme(legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 1),
        legend.title = element_text(size = base_pt, colour = ink, lineheight = 0.9, margin = margin(b = 3)),
        legend.text = element_text(size = base_pt, colour = ink), legend.key.height = unit(base_pt, "pt"),
        legend.key.width = unit(10, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_rect(fill = scales::alpha("white", 0.8), colour = NA))

# ggsurvfit_build() joins the curves and the risk table. it measures them on the open device, which
# starts the PDF's page, so they are printed onto that page, not onto a second one
file <- file.path(out_dir, sprintf("example_%d_km.pdf", example_id))
cairo_pdf(file, width = panel_w, height = panel_h, pointsize = base_pt, family = font_family)
print(ggsurvfit_build(km_plot), newpage = FALSE)
invisible(dev.off())
cat("wrote", file, "\n")

####################################################################################################

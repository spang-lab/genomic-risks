# this script draws the figure panels shared by both GENIE regression analysis arms
#
# it reads only small summary tables those two scripts write, not the fit objects
#
# inputs, read from results/misc/genie/:
# <arm>_coefficients.csv        one row per fixed effect per fit, with reference levels
# <arm>_per_event_results.csv   one row per event fitted in the per-event loop
#
# outputs, written to results/misc/genie/:
# genie_forest.pdf              Fig 2C, full PLOS width: the risk term of all four main fits, over
#                               the adjustment set of both arms' score fits
# genie_volcanoes.pdf           S1 Text, full text width: per-event effect against significance,
#                               both arms side by side
#
# both are drawn at their final size, in Arial with no text under 8 pt

##### set up environment and user params
####################################################################################################

# clear env
rm(list = ls())

# load packages
suppressPackageStartupMessages({
  library(forestploter)
  library(ggplot2)
  library(ggrepel)
  library(grid)
  library(gridExtra)
  library(patchwork)
})

# source helper functions used for plotting
source("src/helpers.R")

# set the directory
res_dir <- "results/misc/genie"

# set input paths, one pair per arm
paired_coef_path <- file.path(res_dir, "paired_coefficients.csv")
clonal_coef_path <- file.path(res_dir, "clonal_coefficients.csv")
paired_per_event_path <- file.path(res_dir, "paired_per_event_results.csv")
clonal_per_event_path <- file.path(res_dir, "clonal_per_event_results.csv")

# set output filenames
forest_fn <- "genie_forest.pdf"
volcano_fn <- "genie_volcanoes.pdf"

# define that covariate fit metrics are reported from the fit using labels as risk term
# (could also be the score fit, discrepancies are reported to the console)
score_fit <- "main_scores"
label_fit <- "main_labels"
covariate_fit <- label_fit

# set colour per cancer type, matching src/cox_downstream.R
type_colours <- c(bowel = "#E69F00", breast = "#56B4E9", lung = "#009E73",
                  pancreas = "#CC79A7", prostate = "#D55E00")

# how the cancer types are named on a figure
type_display <- c(bowel = "Colorectal", breast = "Breast", lung = "Lung",
                  pancreas = "Pancreas", prostate = "Prostate")

# one fill per arm, taken from the two Okabe-Ito hues the cancer types do not use
arm_fills <- c(paired = "#0072B2", clonal = "#F0E442")
arm_shapes <- c(paired = 21, clonal = 23)
arm_outline <- "black"

# how the arms are named on a figure
arm_display <- c(paired = "Approach 1\n(paired metastases)",
                 clonal = "Approach 2\n(subclonal mutations)")
arm_short <- c(paired = "app. 1", clonal = "app. 2")

# tint for forest header cells
header_tint <- 0.4
arm_headers <- sapply(arm_fills, function(f)
  rgb(t(header_tint * col2rgb(f) + (1 - header_tint) * 255), maxColorValue = 255))

# significance level, applied to nominal p values in the forest (bold) and to BH-adjusted p values
# in the volcanoes (filled markers)
sig_level <- 0.05

# plotting params
forest_width_in <- 7.5
volcano_width_in <- 6.5
volcano_height_in <- 3.0
base_pt <- 8

# forestploter custom padding
block_top_mm <- 1.6
block_pad_mm <- 0.6
block_gap_mm <- 2.4

row_pad_mm <- 2
header_pad_mm <- 3

label_gutter_mm <- 7
edge_mm <- 0.7

# more custom sizes and gaps
point_size <- 0.5
arm_nudge <- 0.3
ci_t_mm <- 0.7

# the arm key's marker size
key_point_mm <- 3.3

# alternating row fill
row_fills <- c("white", "#F2F2F2")

# set font, and stop if it is not installed rather than let cairo substitute another one
plot_family <- "Arial"
check_font(plot_family)

# axis labels, looked up by term name
term_labels <- c(
  "risk_score_c" = "Risk score, per 0.1",
  "risk_labelhigh_risk" = "High vs normal risk",
  "cancer_typebowel" = "Colorectal",
  "cancer_typebreast" = "Breast",
  "cancer_typelung" = "Lung",
  "cancer_typepancreas" = "Pancreas",
  "cancer_typeprostate" = "Prostate",
  "tmb_binLow (<2)" = "TMB low, <2/Mb",
  "tmb_binMid (2-16)" = "TMB mid, 2-16/Mb",
  "tmb_binHigh (>16)" = "TMB high, >16/Mb",
  "tmb_z" = "TMB, per SD",
  "days_since_chord_z" = "Resample lag, per SD",
  "base_freq_z" = "Base frequency, per SD",
  "event_classM" = "Mutation",
  "event_classAmp" = "Amplification",
  "event_classDel" = "Deletion",
  "event_classSV" = "Structural variant")

####################################################################################################


##### load what the two analysis scripts wrote
####################################################################################################

# the columns each input must carry
coef_cols <- c("arm", "fit", "term", "variable", "level", "is_reference",
               "odds_ratio", "ci_low", "ci_high", "p_wald")
per_event_cols <- c("cancer_type", "event_id", "coef", "p_lrt", "p_adj")

# read a results table, stop if the file or one of its required columns is missing
read_checked <- function(path, script, required) {
  if (!file.exists(path)) stop("Not found: ", path, " - run ", script, " first")
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  missing <- setdiff(required, names(d))
  if (length(missing) > 0) {
    stop(path, " is missing the column(s): ", paste(missing, collapse = ", "),
         "\n  it was written by an older src/helpers.R. rerun ", script, " to refresh it")
  }
  d
}

paired_coef <- read_checked(paired_coef_path, "src/genie/analyse_paired_risks.R", coef_cols)
clonal_coef <- read_checked(clonal_coef_path, "src/genie/analyse_clonal_risks.R", coef_cols)
paired_per_event <- read_checked(paired_per_event_path, "src/genie/analyse_paired_risks.R", per_event_cols)
clonal_per_event <- read_checked(clonal_per_event_path, "src/genie/analyse_clonal_risks.R", per_event_cols)

coefs <- rbind(paired_coef, clonal_coef)
per_event <- list(paired = paired_per_event, clonal = clonal_per_event)

# get T/F whether events' adjusted p values are significant
for (a in names(per_event)) {
  per_event[[a]]$sig <- per_event[[a]]$p_adj < sig_level
}

# the display label of a model term, or the term itself if it has none
pretty_term <- function(x) ifelse(x %in% names(term_labels), term_labels[x], x)

####################################################################################################


##### how far apart the two risk encodings put the adjustment set
####################################################################################################

# the covariate block draws the score fits alone
keep <- c("arm", "term", "estimate", "se", "p_wald")
enc <- merge(coefs[coefs$fit == score_fit & !coefs$is_reference, keep],
             coefs[coefs$fit == label_fit & !coefs$is_reference, keep],
             by = c("arm", "term"), suffixes = c(".score", ".label"))
enc <- enc[!grepl("^risk_", enc$term), ]
enc$delta <- abs(enc$estimate.score - enc$estimate.label)

# report differences in adjustment set coefficients between both encodings
cat("\nAdjustment set, score fit against label fit, per arm:\n")
for (a in names(arm_fills)) {

  x <- enc[enc$arm == a, ]

  cat(sprintf("  %s (%d covariates)\n", a, nrow(x)))
  cat(sprintf("    median |difference in log odds ratio| : %.4f  (odds ratio shifts by %.1f%%)\n",
              median(x$delta), 100 * (exp(median(x$delta)) - 1)))
  cat(sprintf("    maximum |difference in log odds ratio|: %.4f  (%s, shifts by %.1f%%)\n",
              max(x$delta), x$term[which.max(x$delta)], 100 * (exp(max(x$delta)) - 1)))
  cat(sprintf("    the same, in standard errors         : median %.3f, max %.3f\n",
              median(x$delta / x$se.score), max(x$delta / x$se.score)))

  # a median difference can hide the one term the choice of encoding actually decides
  flip <- x[(x$p_wald.score < sig_level) != (x$p_wald.label < sig_level), ]
  if (nrow(flip) == 0) {
    cat(sprintf("    no covariate changes significance at p < %.2f\n", sig_level))
  } else {
    for (i in seq_len(nrow(flip))) {
      cat(sprintf("    significance depends on the encoding: %s (score p %.3f, label p %.3f)\n",
                  flip$term[i], flip$p_wald.score[i], flip$p_wald.label[i]))
    }
  }
}

####################################################################################################


##### assemble the two forest blocks
####################################################################################################

# block A is the result: one row per risk encoding, one marker per arm, so all four main fits appear
# on a scale where their intervals are legible. block B is the adjustment set on its own, much wider
# scale, which the copy-number event classes stretch to an odds ratio of 8

# odds ratio, interval and p of one coefficient of one fit, all NA if the fit has no such term
pick <- function(arm, fit, term) {
  r <- coefs[coefs$arm == arm & coefs$fit == fit & coefs$term == term, ]
  if (nrow(r) == 0) return(data.frame(odds_ratio = NA_real_, ci_low = NA_real_,
                                      ci_high = NA_real_, p = NA_real_, is_reference = FALSE))
  data.frame(odds_ratio = r$odds_ratio[1], ci_low = r$ci_low[1], ci_high = r$ci_high[1],
             p = r$p_wald[1], is_reference = r$is_reference[1])
}

# the risk block
risk_rows <- data.frame(
  fit = c(score_fit, label_fit),
  term = c("risk_score_c", "risk_labelhigh_risk"),
  label = pretty_term(c("risk_score_c", "risk_labelhigh_risk")), stringsAsFactors = FALSE)

blockA <- risk_rows["label"]
for (a in names(arm_fills)) {
  got <- do.call(rbind, Map(function(f, t) pick(a, f, t), risk_rows$fit, risk_rows$term))
  blockA[[paste0("or.", a)]] <- got$odds_ratio
  blockA[[paste0("lo.", a)]] <- got$ci_low
  blockA[[paste0("hi.", a)]] <- got$ci_high
  blockA[[paste0("p.", a)]] <- got$p
  blockA[[paste0("ref.", a)]] <- got$is_reference
}

# the covariate block, in the row order the coefficients file already carries: model order, with
# each factor's reference level sitting directly above its first fitted level
cov_terms <- unique(unlist(lapply(names(arm_fills), function(a)
  coefs$term[coefs$arm == a & coefs$fit == covariate_fit & !grepl("^risk_", coefs$term)])))

blockB <- data.frame(label = pretty_term(cov_terms), stringsAsFactors = FALSE)
for (a in names(arm_fills)) {
  got <- do.call(rbind, lapply(cov_terms, function(t) pick(a, covariate_fit, t)))
  blockB[[paste0("or.", a)]] <- got$odds_ratio
  blockB[[paste0("lo.", a)]] <- got$ci_low
  blockB[[paste0("hi.", a)]] <- got$ci_high
  blockB[[paste0("p.", a)]] <- got$p
  blockB[[paste0("ref.", a)]] <- got$is_reference
}

####################################################################################################


##### draw the forest
####################################################################################################

# an odds ratio with its interval as table text, "ref." for a reference level
fmt_est <- function(or, lo, hi, ref) {
  out <- sprintf("%.2f (%.2f-%.2f)", or, lo, hi)
  out[ref] <- "ref."
  out[is.na(or)] <- ""
  out
}
# a p-value: three decimals, "<0.001" below 0.001
fmt_p <- function(p) {
  out <- ifelse(p < 1e-3, "<0.001", sprintf("%.3f", p))
  out[is.na(p)] <- ""
  out
}

# one forest block: a table of terms with a shared CI column and each arm's odds ratio and p
forest_block <- function(d, xlim, ticks, title, xlab = NULL) {

  # the CI column holds a single space: its width is set once both blocks exist, to whatever the
  # other columns leave of the page width
  tab <- data.frame(Term = d$label, ` ` = " ", check.names = FALSE)
  for (a in names(arm_fills)) {
    tab[[paste(arm_short[a], "OR (95% CI)")]] <-
      fmt_est(d[[paste0("or.", a)]], d[[paste0("lo.", a)]], d[[paste0("hi.", a)]],
              d[[paste0("ref.", a)]])
    tab[[paste(arm_short[a], "p")]] <- fmt_p(d[[paste0("p.", a)]])
  }

  tm <- forest_theme(
    base_size = base_pt,
    # fillable shapes with a black border, so the yellow arm reads against the panel
    ci_pch = unname(arm_shapes), ci_col = rep(arm_outline, length(arm_fills)),
    ci_fill = unname(arm_fills), ci_lwd = 0.8,
    # the values are still required for a two-group forest even though the key is drawn into the
    # table's own empty cells further down rather than by forestploter
    legend_name = "", legend_value = names(arm_fills), legend_position = "none",
    refline_gp = gpar(col = "grey55", lwd = 0.6, lty = "dashed"),
    ci_Theight = unit(ci_t_mm, "mm"),
    core = list(bg_params = list(fill = row_fills), padding = unit(c(4, row_pad_mm), "mm")),
    colhead = list(fg_params = list(fontface = 1), padding = unit(c(4, header_pad_mm), "mm")),
    # the axis title goes under the middle of the axis rather than under the reference line,
    # which is the left end of block A's axis
    xlab_adjust = "center",
    title_gp = gpar(fontsize = base_pt, fontface = "bold"), title_just = "left")

  # a reference row is drawn at an odds ratio of 1 with no interval, which forestploter reports as a
  # missing limit on every one of them. that is the intended encoding, so only that warning is
  # muted here and anything else it raises still surfaces
  p <- withCallingHandlers(
    forest(tab,
           est = lapply(names(arm_fills), function(a) d[[paste0("or.", a)]]),
           lower = lapply(names(arm_fills), function(a) d[[paste0("lo.", a)]]),
           upper = lapply(names(arm_fills), function(a) d[[paste0("hi.", a)]]),
           ci_column = 2, ref_line = 1, x_trans = "log", xlim = xlim, ticks_at = ticks,
           xlab = xlab, title = title, theme = tm,
           sizes = point_size, nudge_y = arm_nudge),
    warning = function(w) {
      if (grepl("Missing lower and/or upper limit", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    })

  # each arm owns the two columns after the CI column: tint their headers to match the arm key, and
  # set the significant p-values bold
  for (i in seq_along(arm_fills)) {
    a <- names(arm_fills)[i]
    p_col <- 2 + 2 * i
    p <- edit_plot(p, col = (p_col - 1):p_col, part = "header", which = "background",
                   gp = gpar(fill = arm_headers[[a]], col = NA))
    sig_rows <- which(d[[paste0("p.", a)]] < sig_level)
    if (length(sig_rows) > 0) {
      p <- edit_plot(p, row = sig_rows, col = p_col, which = "text", gp = gpar(fontface = "bold"))
    }
  }
  p
}

pdf(NULL)

# the axis title sits under block A alone. block B's axis is a different scale but the same
# quantity, and repeating the label costs a row of height for nothing
pA <- forest_block(blockA, c(1, 3.4), c(1, 1.5, 2, 3), "Risk term (one per fit)",
                   "odds ratio (95% CI)")
pB <- forest_block(blockB, c(0.3, 11), c(0.5, 1, 2, 5, 10),
                   "Adjustment set (from risk label fits)")

# the arm key goes into the block B cells the clonal arm leaves empty, which is cheaper in height
# than a legend row of its own. the rows are found rather than counted, so the key follows the
# table if a covariate is added or dropped. every arm name takes two lines, so two rows per arm
empty_clonal <- which(is.na(blockB$or.clonal))
run_end <- max(empty_clonal)
run_start <- run_end
while ((run_start - 1) %in% empty_clonal) run_start <- run_start - 1
if (run_end - run_start + 1 < 2 * length(arm_fills)) {
  stop("Not enough empty clonal rows in block B to hold the arm key")
}
key_rows <- run_start:(run_start + 2 * length(arm_fills) - 1)

# the arm key as a grob: each arm's point and name, stacked
arm_key <- function(...) {
  n <- length(arm_fills)
  y <- unit((rev(seq_len(n)) - 0.5) / n, "npc")
  gTree(children = gList(
    pointsGrob(x = unit(rep(0.04, n), "npc"), y = y,
               pch = unname(arm_shapes), size = unit(key_point_mm, "mm"),
               gp = gpar(fill = unname(arm_fills), col = NA)),
    # same size and family as the table body, so the key does not read as a different register
    textGrob(unname(arm_display), x = unit(rep(0.12, n), "npc"), y = y,
             just = "left",
             gp = gpar(fontsize = base_pt, fontfamily = plot_family, col = "black"))))
}
pB <- add_grob(pB, row = key_rows, col = 5:6, part = "body", gb_fn = arm_key)

# harmonise the two gtables so the CI area and the numeric columns line up between the blocks. then
# stretch the table to the page width: the outer padding columns become the gutter and the edge,
# and the CI area (gtable column 3, after the padding column and Term) takes what the rest leave
if (ncol(pA) != ncol(pB)) stop("Forest blocks have different column counts and cannot be aligned")
shared_widths <- unit.pmax(pA$widths, pB$widths)
shared_widths[1] <- unit(label_gutter_mm, "mm")
shared_widths[length(shared_widths)] <- unit(edge_mm, "mm")
shared_widths[3] <- unit(forest_width_in, "in") - sum(shared_widths[-3])
pA$widths <- shared_widths
pB$widths <- shared_widths

# each block carries its own title, header, rows, axis and legend, so a height split by row count
# alone starves the two-row block. asking each gtable what it needs avoids that, and gives the
# device its height as a by-product

# set the heights of forestploter's 5 mm pad rows, which sit first and last in each block
trim_pad <- function(p, top_mm, bottom_mm) {
  p$heights[1] <- unit(top_mm, "mm")
  p$heights[length(p$heights)] <- unit(bottom_mm, "mm")
  p
}
pA <- trim_pad(pA, block_top_mm, block_gap_mm / 2)
pB <- trim_pad(pB, block_gap_mm / 2, block_pad_mm)

# cairo_pdf() truncates the page to whole points, which would clip the table's edges. rounding the
# height up to the next 1/8 in gives whole points, and whole pixels when the assembly rasterises
# the page at 600 dpi
heights <- unit.c(sum(pA$heights), sum(pB$heights))
height_in <- ceiling(sum(convertHeight(heights, "in", valueOnly = TRUE)) * 8) / 8

invisible(dev.off())

cairo_pdf(file.path(res_dir, forest_fn), width = forest_width_in,
          height = height_in, pointsize = base_pt, family = plot_family)
grid.newpage()
# the empty row under the blocks takes the rounding slack, so the table starts at the top edge
grid.draw(arrangeGrob(pA, pB, nullGrob(), ncol = 1, heights = unit.c(heights, unit(1, "null"))))
invisible(dev.off())
cat(sprintf("Wrote %s (%.2f x %.3f in)\n", file.path(res_dir, forest_fn),
            forest_width_in, height_in))

####################################################################################################


##### draw the per-event volcanoes, both arms in one figure
####################################################################################################

# the x axis is forced symmetric about 0 so the two sides can be compared by eye, and shared by both
# arms so that their ticks match. an event is named, not keyed: the cancer type is already
# carried by the colour, and event_id repeats across types by design

# one arm's volcano plot of the per-event fits, significant events named
volcano_panel <- function(d, arm, show_key = TRUE) {

  # every significant event is named
  d$lab <- ifelse(d$sig, d$event_id, "")

  # room beyond the most extreme event of either arm for its repelled label, which is drawn inside
  # the panel
  xm <- max(sapply(per_event, function(e) max(abs(e$coef), na.rm = TRUE))) * 1.45

  # the arm name and the cancer type key are drawn inside the panel, in the empty upper left. the
  # counts either side of zero used to sit there too; they go to the console instead, since they
  # are a sentence for the write-up rather than something to read off the figure
  d$type_label <- factor(type_display[d$cancer_type], levels = unname(type_display))

  p <- ggplot(d, aes(coef, -log10(p_adj))) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3)

  # the BH threshold: events above the line have q < sig_level
  p <- p + geom_hline(yintercept = -log10(sig_level), linetype = "dotted",
                      colour = "grey50", linewidth = 0.3)

  p + geom_point(aes(colour = type_label, fill = ifelse(sig, as.character(type_label), NA)),
                 shape = 21, size = 1.0, stroke = 0.3, na.rm = TRUE) +
    geom_text_repel(aes(label = lab), size = base_pt / .pt, colour = "grey20",
                    segment.colour = "grey70", segment.size = 0.2, min.segment.length = 0,
                    box.padding = 0.3, point.padding = 0.3, max.overlaps = Inf,
                    seed = 1, na.rm = TRUE) +
    annotate("text", x = -xm, y = Inf, label = arm_display[[arm]], hjust = 0, vjust = 1.2,
             lineheight = 0.9,
             size = base_pt / .pt, colour = "grey10", fontface = "bold") +
    scale_colour_manual(values = setNames(unname(type_colours), unname(type_display)),
                        name = NULL, na.value = "grey60") +
    scale_fill_manual(values = setNames(unname(type_colours), unname(type_display)),
                      name = NULL, na.value = "white", guide = "none") +
    scale_x_continuous(limits = c(-xm, xm)) +
    labs(x = "log odds ratio per 0.1 of risk score", y = expression(-log[10](italic(q)))) +
    theme_plos(base = base_pt, family = plot_family, base_theme = theme_classic) +
    theme(axis.text = element_text(colour = "grey20"),
          axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.25),
          # inside the panel, under the arm name, in the space the counts used to occupy. the key
          # is the same for both arms, so only one panel draws it
          legend.position = if (show_key) "inside" else "none",
          legend.position.inside = c(0.01, 0.84),
          legend.justification = c(0, 1),
          legend.background = element_blank(),
          legend.key = element_blank(),
          legend.key.height = unit(2.5, "mm"),
          legend.key.width = unit(2.5, "mm"),
          legend.text = element_text(margin = margin(l = -1)),
          plot.margin = margin(2, 2, 1, 2)) +
    # the keys are filled, unlike the open markers a non-significant event gets, because a legend
    # key identifies a colour and not a result
    guides(colour = guide_legend(ncol = 1,
                                 override.aes = list(size = 1.1, stroke = 0.3,
                                                     fill = unname(type_colours))))
}

# the counts the panel no longer carries, for the write-up
for (a in names(per_event)) {
  d <- per_event[[a]]
  neg <- d$coef < 0
  cat(sprintf("\n%s arm: %d of %d fitted events significant at BH p < %.2f\n",
              a, sum(d$sig), nrow(d), sig_level))
  cat(sprintf("  effect above zero: %d events (%d significant)\n", sum(!neg), sum(!neg & d$sig)))
  cat(sprintf("  effect below zero: %d events (%d significant)\n", sum(neg), sum(neg & d$sig)))
}

# the two arms side by side, at the size S1 Text prints them
cairo_pdf(file.path(res_dir, volcano_fn), width = volcano_width_in,
          height = volcano_height_in, pointsize = base_pt, family = plot_family)
print(volcano_panel(per_event$paired, "paired") +
        volcano_panel(per_event$clonal, "clonal", show_key = FALSE))
invisible(dev.off())
cat(sprintf("Wrote %s (%.2f x %.2f in)\n", file.path(res_dir, volcano_fn),
            volcano_width_in, volcano_height_in))

####################################################################################################
# this script draws overview figures on the main analysis risk scores, relating them to the events
# they score and to the oMHN model fits that produced them
#
# two figures are produced:
#
# 1. risk score distributions against how many patients carry the event being scored. every scored
#    patient x event cell is binned on the count of its event, i.e. its column sum in events.csv,
#    between the edges set in the user params, so that a bin pools the scores of every event of every
#    cancer type whose count falls into it. the violins are of equal width, with the quartiles of
#    their scores drawn across them, and a table above the panel gives per bin the number of events,
#    the number of scores and the share of scores at or above the high-risk threshold. an event's
#    scores average exactly 0.5 by construction, and a bin holds whole events, so every bin's mean is
#    0.5 as well: the bins differ in the spread and shape of their scores only
#
# 2. risk score distributions against how much of a patient's own profile actually modulates the
#    event being scored. for every scored patient x event cell, the events present in that patient
#    are split by the sign of their entry in that event's theta row, counting only entries beyond
#    +/- theta_threshold so that numerically negligible ones do not register.
#    the cell is binned on the difference of positive - negative active interactions, taken relative
#    to the event's median patient: the difference minus its median over the patients scored for
#    that event. a violin's hue says which side of zero its bin is on, its
#    opacity how many scores the bin holds. bins holding fewer than min_bin_cells scores are not
#    drawn
#
# the script also reports how many of all risk scores sit close to 0.5 and how many reach a high-risk
# call, figure 1's numbers per bin, and how many modifiers are active where a score reaches a
# high-risk call
#
# outputs, written to results/misc/main/:
# main_score_by_event_count.pdf               figure 1
# main_score_by_modifier_count.pdf            figure 2

##### set up environment and user params
####################################################################################################

# clear env
rm(list = ls())

# load packages
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# load helpers (for PLOS CB plotting)
source("src/helpers.R")

# set the cancer types to process
ctype_dir_codes <- c("bowel", "breast", "lung", "pancreas", "prostate")

# set the base directory
base_dir <- "results"

# set the relative paths of the three matrices read per cancer type
events_relpath <- "training/events.csv"
theta_relpath <- "training/theta_sym_1se.csv"
risks_relpath <- "simulation/base_event_risks.csv"

# the edges of figure 1's bins, in patients carrying the event. a bin runs from one edge up to the
# next, the first from the smallest count up to the first edge and the last from the last edge up
count_edges <- c(50, 100, 200, 500, 1000)

# the magnitude an entry of a theta row must reach to count as a modifier in figure 2
theta_threshold <- 0.1

# minimum number of cells in a figure 2 bin to be plotted
min_bin_cells <- 500

# set the output directory
out_dir <- "results/misc/main"

# set output filenames
count_fn <- "main_score_by_event_count.pdf"
violin_fn <- "main_score_by_modifier_count.pdf"

# plotting params. both figures are half a column wide
col_width_mm <- 131
half_width_mm <- col_width_mm / 2
count_height_mm <- 60
violin_height_mm <- 60

# plotting params for PLOS CB figures
# final printed size = this panel's slot in make_Fig1.R (half width, bottom third)
panel_w_in <- 7.5 / 2     # fig_w / 2
panel_h_in <- 7.5 / 3     # h_BC
plot_family <- "Arial"
base_pt <- 8           # PLOS minimum, now also for the table, tick labels and threshold name
table_row_mm <- 3.6         # height of one table row at 8 pt

# check that arial is actually available
check_font(plot_family)


# figure 1's violins: one fill for all of them, as nothing but their position sets them apart, and
# the colour of the quartile lines drawn across them
count_fill <- "grey75"
quartile_col <- "#00798C"

# one hue per arm of figure 2: blue where inhibiting events outnumber promoting ones, red the other
# way round, grey for the bin where they balance
fill_low <- "cornflowerblue"
fill_mid <- "grey70"
fill_high <- "firebrick"

# the high-risk threshold line of both figures, its label, and figure 1's row of high-risk shares
threshold_col <- "firebrick"

# the score at or above which an event counts as high risk, drawn as a line across both figures and
# counted in figure 1's table
high_risk_threshold <- 2/3

####################################################################################################

##### load the three matrices per cancer type and derive the figures' quantities
####################################################################################################

if (!dir.exists(base_dir)) stop("Not found: ", base_dir)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# one row per cancer type x event, which figure 1's table counts the events of a bin in, and one row
# per scored cell for both figures
event_list <- list()
cell_list <- list()

for (ct in ctype_dir_codes) {

  events_path <- file.path(base_dir, ct, events_relpath)
  theta_path <- file.path(base_dir, ct, theta_relpath)
  risks_path <- file.path(base_dir, ct, risks_relpath)

  for (p in c(events_path, theta_path, risks_path)) {
    if (!file.exists(p)) stop("Not found: ", p, " - run the main analysis for ", ct, " first")
  }

  # observed profiles, with the training exclusion flag split off from the events themselves
  events_df <- read.csv(events_path, check.names = FALSE, row.names = 1)
  events <- as.matrix(events_df[, colnames(events_df) != "training_include", drop = FALSE])

  # the trained oMHN, reduced to the interactions: the observation row is dropped, and the diagonal,
  # which holds each event's log base rate rather than an interaction, is cleared
  theta <- as.matrix(read.csv(theta_path, check.names = FALSE, row.names = 1))
  theta <- theta[rownames(theta) != "Observation", , drop = FALSE]
  diag(theta) <- 0

  # the scored risks, NA wherever the event was present at observation
  risks <- as.matrix(read.csv(risks_path, check.names = FALSE, row.names = 1))

  # all three describe the same events in the same order, and everything below indexes them
  # positionally against each other, so a mismatch has to stop the run rather than be recycled
  if (!identical(colnames(theta), colnames(events))) {
    stop(sprintf("event names differ between theta and events.csv in %s", ct))
  }
  if (!identical(rownames(theta), colnames(events))) {
    stop(sprintf("theta rows are not the events of events.csv, in the same order, in %s", ct))
  }
  if (!identical(colnames(risks), colnames(events))) {
    stop(sprintf("event names differ between the risk scores and events.csv in %s", ct))
  }
  if (!identical(rownames(risks), rownames(events))) {
    stop(sprintf("patient IDs differ between the risk scores and events.csv in %s", ct))
  }

  # the cells that carry a score, needed by everything below, and the event each of them belongs to
  scored <- !is.na(risks)
  cell_event <- col(risks)[scored]

  # figure 1: each event's bin, from the number of patients carrying it. findInterval counts the
  # edges at or below that number, so the first bin holds the counts below the first edge
  count_bin <- findInterval(colSums(events), count_edges) + 1L

  # store one row per event for the current cancer type
  event_list[[ct]] <- data.table(cancer_type = ct, event = colnames(events), count_bin = count_bin)

  # figure 2: the two counts for every patient x event cell at once. the masks are events x events,
  # so events %*% t(mask) gives, in one product, how many of each patient's present events fall on
  # that side of each event's theta row
  pos_mask <- (theta > theta_threshold) * 1
  neg_mask <- (theta < -theta_threshold) * 1
  n_pos <- events %*% t(pos_mask)
  n_neg <- events %*% t(neg_mask)
  net <- n_pos - n_neg

  # figure 2 takes the difference relative to the event's median patient: its median over the
  # patients scored for the event. it is an integer for every event of the five models, and has to
  # stay one for the bins to be counts
  net_median <- vapply(seq_len(ncol(events)), function(y) median(net[scored[, y], y]), numeric(1))
  if (any(net_median != round(net_median))) {
    stop(sprintf("non-integer median net count of active modifiers in %s for: %s", ct,
                 paste(colnames(events)[net_median != round(net_median)], collapse = ", ")))
  }

  # store results per scored cell: the bin of its event's count, which figure 1 bins on, the two
  # counts, their difference, and the difference relative to the event's median patient, which
  # figure 2 bins on
  cell_list[[ct]] <- data.table(cancer_type = ct,
                                count_bin = count_bin[cell_event],
                                n_pos = as.integer(n_pos[scored]),
                                n_neg = as.integer(n_neg[scored]),
                                net = as.integer(net[scored]),
                                bin = as.integer(net[scored] - net_median[cell_event]),
                                score = risks[scored])
}

# bind across types
events_dt <- rbindlist(event_list)
cells_dt <- rbindlist(cell_list)

# rm the large per-type objects
rm(events_df, events, theta, risks, n_pos, n_neg, net, scored, cell_event, event_list, cell_list)

cat(sprintf("\nLoaded %d cancer types: %s events, %s scored cells\n\n",
            length(ctype_dir_codes), format(nrow(events_dt), big.mark = ","),
            format(nrow(cells_dt), big.mark = ",")))

# how much of the scoring is flat: the band either side of 0.5 is where a patient sits when the
# model separates them from nobody, against the tail that actually reaches a high-risk call. the
# threshold is inclusive here, as it is in derive_risk_groups()
n_flat <- cells_dt[score >= 0.45 & score <= 0.55, .N]
n_high <- cells_dt[score >= high_risk_threshold, .N]
cat(sprintf("Risk scores: %s in total, %s (%.1f%%) within [0.45, 0.55], %s (%.1f%%) at or above %.3f\n\n",
            format(nrow(cells_dt), big.mark = ","),
            format(n_flat, big.mark = ","), 100 * n_flat / nrow(cells_dt),
            format(n_high, big.mark = ","), 100 * n_high / nrow(cells_dt), high_risk_threshold))

####################################################################################################

##### figure 1: risk score distributions by the number of patients carrying the event
####################################################################################################

# per bin, the events and scores it holds, the share of those scores at or above the high-risk
# threshold, inclusive as it is in derive_risk_groups(), and their quartiles, which the violins carry.
# the bins are named by their counts in the printout, for the write-up
count_labels <- c(paste0("<", count_edges[1]),
                  paste0(head(count_edges, -1), "-", count_edges[-1] - 1),
                  paste0(">=", tail(count_edges, 1)))
count_summary <- cells_dt[, .(scores = .N,
                              high_risk = mean(score >= high_risk_threshold),
                              q25 = quantile(score, 0.25, names = FALSE),
                              q50 = median(score),
                              q75 = quantile(score, 0.75, names = FALSE)), keyby = count_bin]
count_summary[events_dt[, .(events = .N), by = count_bin], on = "count_bin", events := i.events]

cat("Figure 1, risk scores by the number of patients carrying the event:\n")
print(count_summary[, .(patients = count_labels[count_bin], events, scores,
                        high_risk = sprintf("%.2f%%", 100 * high_risk),
                        q25 = round(q25, 3), median = round(q50, 3), q75 = round(q75, 3))])
cat("\n")

# a bin's violin sits at its number, the first at 1, and the panel and the table above it share the
# x range around them
count_xlim <- c(0.5, length(count_edges) + 1.5)

p_count <- ggplot(cells_dt, aes(x = count_bin, y = score)) +
  # abline at score = 0.5
  geom_hline(yintercept = 0.5, linewidth = 0.3, colour = "grey55") +
  # abline at high risk threshold
  geom_hline(yintercept = high_risk_threshold, linetype = "dashed", linewidth = 0.3,
             colour = threshold_col) +
  # ggplot's own density settings, as in figure 2, with a slightly heavier outline. the quartile
  # lines are the exact quartiles of each bin's scores (computed from the data since ggplot2 4.0),
  # drawn across the violin as wide as it is at that height, in their own colour
  geom_violin(aes(group = count_bin), scale = "width", width = 0.85, fill = count_fill,
              linewidth = 0.25, colour = "grey30",
              quantiles = c(0.25, 0.5, 0.75), quantile.linetype = "solid",
              quantile.colour = quartile_col, quantile.linewidth = 0.45) +
  # the threshold named just inside the left edge of the panel, drawn last so that it sits in front
  # of the violins, which are thin at that height in the first bins
  annotate("text", x = count_xlim[1] + 0.1, y = high_risk_threshold,
           label = "high-risk\nthreshold", hjust = 0, vjust = -0.15, lineheight = 0.9,
           size = base_pt / .pt, colour = threshold_col, family = plot_family) +
  # the ticks sit between the violins, at the edges of the bins
  scale_x_continuous(breaks = seq_along(count_edges) + 0.5, labels = count_edges,
                     limits = count_xlim, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "patients carrying the event", y = "risk score") +
  # Arial at 8 pt throughout; axis titles as large as the tick labels, as in panel C
  theme_plos(base = base_pt, family = plot_family, base_theme = theme_minimal) +
  theme(axis.title = element_text(size = base_pt),
        panel.grid.minor = element_blank(),
        # 5.5 pt on the outside, as in panels A and C; 2 pt below the table, as before
        plot.margin = margin(2, 5.5, 5.5, 5.5))
 
# the table above the panel: one row per number, one column per bin, on the panel's x range so that
# each column stands over its violin. the scores are given in thousands, as every bin holds tens of
# thousands, and the high-risk share in the threshold's colour, to one decimal below 1%
table_rows <- c("events", "scores", "high-risk")
table_dt <- count_summary[, .(count_bin = rep(count_bin, 3),
                              row = factor(rep(table_rows, each = .N), levels = rev(table_rows)),
                              label = c(events, paste0(round(scores / 1e3), "k"),
                                        sprintf(fifelse(high_risk < 0.01, "%.1f%%", "%.0f%%"),
                                                100 * high_risk)),
                              colour = rep(c("grey20", "grey20", threshold_col), each = .N))]
 
p_table <- ggplot(table_dt, aes(x = count_bin, y = row, label = label, colour = colour)) +
  geom_text(size = base_pt / .pt, family = plot_family) +
  scale_colour_identity() +
  scale_x_continuous(limits = count_xlim, expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = 0.55)) +
  # the panel letter goes on the table, the top of the stack, so it sits above "events"
  labs(x = NULL, y = NULL, tag = "B") +
  # theme_void, not theme_plos: theme_plos would switch the x labels back on
  theme_void(base_size = base_pt, base_family = plot_family) +
  # the row names stand where the panel's tick labels do
  theme(axis.text.y = element_text(size = base_pt, hjust = 1, colour = "grey20",
                                   margin = margin(r = 2)),
        plot.tag = element_text(size = 12, face = "bold"),
        plot.tag.position = "topleft",
        plot.margin = margin(5.5, 5.5, 0, 5.5))
 
# patchwork stacks the two on one x axis, the table at its fixed height and the panel below it,
# in a PDF of exactly the slot size
cairo_pdf(file.path(out_dir, count_fn), width = panel_w_in, height = panel_h_in,
          family = plot_family)
print(p_table / p_count +
        plot_layout(heights = unit(c(table_row_mm * length(table_rows), 1), c("mm", "null"))))
invisible(dev.off())

cat("Wrote ", file.path(out_dir, count_fn), "\n", sep = "")

####################################################################################################

##### figure 2: risk score distributions by the net count of active modifiers
####################################################################################################

# one row per bin, over all cancer types
bin_counts <- cells_dt[, .(n_cells = .N), by = bin][order(bin)]

# report bin drops because of scarce cell number
keep_bins <- bin_counts[n_cells >= min_bin_cells, bin]
kept_n <- bin_counts[bin %in% keep_bins, n_cells]
dropped <- cells_dt[!bin %in% keep_bins, .N]
cat(sprintf("Bins with at least %s cells: %d to %d (%d bins); %s of %s cells fall outside them (%.3f%%)\n\n",
            format(min_bin_cells, big.mark = ","), min(keep_bins), max(keep_bins), length(keep_bins),
            format(dropped, big.mark = ","), format(nrow(cells_dt), big.mark = ","),
            100 * dropped / nrow(cells_dt)))

cells_plot <- cells_dt[bin %in% keep_bins]

# what the x axis is made of where a score reaches a high-risk call: the mean number of promoting
# modifiers active in those cells, of suppressing ones, and of their difference, then the mean of
# that difference relative to the event's median patient, which is the axis itself. taken over every
# such score, whether or not its bin is drawn. the threshold is inclusive, as it is in
# derive_risk_groups()
high_mods <- cells_dt[score >= high_risk_threshold,
                      .(n_cells = .N, promoting = mean(n_pos), suppressing = mean(n_neg),
                        difference = mean(net), relative = mean(bin))]
cat(sprintf("Mean active modifiers of the %s scores at or above %.3f: %.2f promoting, %.2f suppressing, difference %.2f\n",
            format(high_mods$n_cells, big.mark = ","), high_risk_threshold, high_mods$promoting,
            high_mods$suppressing, high_mods$difference))
cat(sprintf("Mean difference of the same scores relative to the event's median patient, figure 2's axis: %.2f\n\n",
            high_mods$relative))

# violins are width-scaled, so their shapes stay comparable across bins whose cell counts differ by
# three orders of magnitude. that count comes back as the opacity of the fill, on a log scale, while
# the hue only says which arm the bin is on. the two are combined into one colour per bin, which the
# violins then take as it is
log_n_span <- range(log10(kept_n))
bin_cols <- data.table(
  bin = keep_bins,
  fill_col = scales::alpha(c("-1" = fill_low, "0" = fill_mid, "1" = fill_high)[as.character(sign(keep_bins))],
                           scales::rescale(log10(kept_n), to = c(0.25, 1), from = log_n_span)))
cells_plot[bin_cols, on = "bin", fill_col := i.fill_col]

# the legend keys the opacity at three round counts, faded off the same span so that a key and a
# violin holding that many scores are drawn alike. one key covers both arms: it is drawn as the two
# hues side by side, which keeps the whole guide to a single row and leaves no gap within a pair to
# be read as a gap between two of them
legend_counts <- c("1k" = 1e3, "10k" = 1e4, "100k" = 1e5)
legend_alpha <- scales::rescale(log10(legend_counts), to = c(0.25, 1), from = log_n_span)
# legend key covering both arms: their two fill colours side by side, at the key's opacity
draw_arm_pair <- function(data, params, size) {
  grid::grobTree(
    grid::rectGrob(x = 0.28, width = 0.44, gp = grid::gpar(fill = scales::alpha(fill_low, data$alpha),
                                                           col = "grey30", lwd = 0.3)),
    grid::rectGrob(x = 0.72, width = 0.44, gp = grid::gpar(fill = scales::alpha(fill_high, data$alpha),
                                                           col = "grey30", lwd = 0.3)))
}

# ggplot draws a key only for a break some layer actually holds data for, so the three keys ride in
# on three points of size zero, which the guide then redraws at a visible size
legend_dt <- data.table(bin = 0, score = 0.5,
                        count_key = factor(names(legend_counts), levels = names(legend_counts)))

p_violin <- ggplot(cells_plot, aes(x = bin, y = score)) +
  # abline at score = 0.5
  geom_hline(yintercept = 0.5, linewidth = 0.3, colour = "grey55") +
  # abline at high risk threshold
  geom_hline(yintercept = high_risk_threshold, linetype = "dashed", linewidth = 0.3,
             colour = threshold_col) +
  annotate("text", x = min(keep_bins), y = high_risk_threshold, label = "high-risk threshold",
           hjust = 0, vjust = -0.5, size = base_pt / .pt, colour = threshold_col,
           family = plot_family) +
  geom_violin(aes(group = bin, fill = fill_col), scale = "width", width = 0.85,
              linewidth = 0.15, colour = "grey30") +
  stat_summary(aes(group = bin), fun = median, geom = "point", size = 0.35, colour = "grey15") +
  geom_point(data = legend_dt, aes(alpha = count_key), shape = 22, size = 0, stroke = 0,
             colour = NA, na.rm = TRUE, key_glyph = draw_arm_pair) +
  scale_fill_identity() +
  scale_alpha_manual(values = legend_alpha, name = "scores in bin",
                     guide = guide_legend(nrow = 1)) +
  # every second bin is labelled
  scale_x_continuous(breaks = keep_bins[seq(1, length(keep_bins), 2)]) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "promoting - suppressing active modifiers,\nrelative to the event's median patient",
       y = "risk score") +
  theme_minimal(base_size = base_pt, base_family = plot_family) +
  theme(axis.title = element_text(size = base_pt),
        axis.text = element_text(size = base_pt),
        legend.title = element_text(size = base_pt),
        legend.text = element_text(size = base_pt),
        legend.position = "top",
        legend.key.height = unit(2.6, "mm"),
        legend.key.width = unit(5.4, "mm"),
        legend.key.spacing.x = unit(2.4, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"),
        panel.grid.minor = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

cairo_pdf(file.path(out_dir, violin_fn), width = half_width_mm / 25.4,
          height = violin_height_mm / 25.4, pointsize = base_pt, family = plot_family)
print(p_violin)
invisible(dev.off())
cat("Wrote ", file.path(out_dir, violin_fn), "\n", sep = "")

####################################################################################################

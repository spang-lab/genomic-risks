# this script summarises how much the per-patient event risk scores move when the oMHNs are
# re-inferred on bootstrap resamples of their training cohorts.
#
# we only compare patient x absent-event pairs, i.e., absent event instances. present events are ignored
#
# console prints, pooled over all pairs, so events and cancer types weigh in by their pair count:
# - across-replicate SD: sd of a pair's B replicate scores, median and IQR over all pairs
# - RMSD from main analysis: per pair, we sum the squared differences across its B main-replicate
#   comparisons, divide by B and take the square root. median and IQR over all pairs
# - label flips: on the comparison level, i.e., pairs x replicates (binary outcome), the fraction
#   whose risk group label differs from the main one, plus the fraction of pairs that flip at least
#   once. a table then breaks both down over score bins, one centred on the high-risk threshold,
#   and adds each bin's share of all flips
# - for the contour plot, how much of the panel each region takes up
#
# results/misc/bootstrap/bootstrap_risk_summary_by_event.csv holds one row per cancer type x event.
# its rmsd is one RMSD over all of the event's pairs x replicates: we square the pair RMSDs back
# up, take their mean and the square root. main_sd is the sd of the main-analysis scores over the
# same pairs, the between-patient signal to hold rmsd against
#
# bootstrap_risk_contour.pdf, in the same dir, plots main-analysis against replicate scores

##### set up environment
####################################################################################################

rm(list = ls())

# load packages
library(data.table)
library(matrixStats)
library(ggplot2)

# load helper functions
source("src/helpers.R")

base_dir <- "results"

# set input data paths
main_relpath <- "simulation/base_event_risks.csv"
boot_reldir <- "bootstrap/risks"
boot_pattern <- "^base_event_risks_b[0-9]+\\.csv$"

# set output dir
out_dir <- "results/misc/bootstrap"

# the cutoff the risk group labels the flip fraction counts are derived at
high_risk_threshold <- 2/3

# width of the score bins the flip rate is broken down over
flip_bin_width <- 0.1

event_tbl_fn <- "bootstrap_risk_summary_by_event.csv"
contour_fn <- "bootstrap_risk_contour.pdf"

# plot settings. the plot does not draw the ~10.5M comparisons themselves but, for each share set
# here, the smallest region of the panel that holds that share of them.
region_shares <- c(0.5, 0.9, 0.99, 0.999)

# the density the regions are cut from. the comparisons are counted on a grid of this many cells
# per axis, and the counts are smoothed with a gaussian kernel of this standard deviation, in units
# of the score. a narrower kernel leaves the edge of the outermost region to trace single
# comparisons, a wider one blurs the pile at 0.5
density_grid <- 400
density_bandwidth <- 0.012

# the region fill: a ColorBrewer sequential palette, light to dark as the regions close in
region_palette <- "Blues"

# the high-risk threshold lines
threshold_col <- "firebrick"

# set plotting specs
panel_w_in <- 7.5 / 2
panel_h_in <- 7.5 / 3
plot_family <- "Arial"
base_pt <- 8
legend_inside <- FALSE

# check that Arial is actually available
check_font(plot_family)

####################################################################################################

##### load risk matrices and check them against each other
####################################################################################################

if (!(is.character(base_dir) && length(base_dir) == 1 && !is.na(base_dir) && nzchar(trimws(base_dir)))) {stop("base_dir must be a single, non-empty character string.")}
if (!dir.exists(base_dir)) {stop(sprintf("base_dir does not point to an existing directory: %s", base_dir))}

subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)

main_mats <- list()
boot_mats <- list()

for (sd in subdirs) {

  dir_type <- basename(sd)
  main_path <- file.path(sd, main_relpath)
  boot_dir <- file.path(sd, boot_reldir)

  if (!file.exists(main_path) || !dir.exists(boot_dir)) {
    cat(paste0("Necessary files not found in subdir ", dir_type, ", skipping\n"))
    next
  }

  boot_files <- list.files(boot_dir, pattern = boot_pattern, full.names = TRUE)
  if (length(boot_files) == 0) {
    cat(paste0("No bootstrap risk matrices in subdir ", dir_type, ", skipping\n"))
    next
  }

  cat(paste0("Loading ", dir_type, ": main + ", length(boot_files), " bootstrap replicates...\n"))

  main <- as.matrix(read.csv(main_path, check.names = FALSE, row.names = 1))
  reps <- lapply(boot_files, function(f) as.matrix(read.csv(f, check.names = FALSE, row.names = 1)))
  names(reps) <- sub("\\.csv$", "", basename(boot_files))

  # the replicates must describe exactly the same patients and events as the main analysis, in the
  # same order: everything below indexes the matrices positionally against each other
  for (nm in names(reps)) {
    if (!identical(colnames(reps[[nm]]), colnames(main))) {
      stop(sprintf("event names differ between %s and the main analysis in subdir %s", nm, dir_type))
    }
    if (!identical(rownames(reps[[nm]]), rownames(main))) {
      stop(sprintf("patient IDs differ between %s and the main analysis in subdir %s", nm, dir_type))
    }
    # presence at observation comes from the observed state, so it cannot vary across replicates
    if (!identical(is.na(reps[[nm]]), is.na(main))) {
      stop(sprintf("NA pattern differs between %s and the main analysis in subdir %s - presence at observation should be identical everywhere", nm, dir_type))
    }
  }

  main_mats[[dir_type]] <- main
  boot_mats[[dir_type]] <- reps

}

rm(main, reps)

####################################################################################################

##### build one row per patient x absent-event pair
####################################################################################################

# init aggregators
pair_list <- list()
comp_list <- list()

# iterate over cancer type (dirs)
for (ct in names(main_mats)) {

  # get main and replicate score matrices
  main <- main_mats[[ct]]
  reps <- boot_mats[[ct]]

  # get dimensions
  n_pat <- nrow(main); n_ev <- ncol(main); B <- length(reps)

  # flatten into a matrix of event instances per row (patients * events) and 
  # replicate comparisons (B) per column, still containing present events
  main_vec <- as.vector(main)
  boot_cells <- matrix(NA_real_, nrow = n_pat * n_ev, ncol = B)
  for (b in seq_len(B)) boot_cells[, b] <- as.vector(reps[[b]])

  # for the rows where the event was missing (i.e., a risk score comparison is valid)
  # store the two comparison vectors of length B into a list
  keep <- !is.na(main_vec)
  comp_list[[ct]] <- data.table(main_score = rep(main_vec[keep], times = B),
                                rep_score = as.vector(boot_cells[keep, ]))

  # label flips, counted against the main-analysis label of the same pair
  lab_main <- derive_risk_groups(main, high_risk_threshold)
  flip_count <- matrix(0L, nrow = n_pat, ncol = n_ev)
  for (b in seq_len(B)) {
    flip_count <- flip_count + (derive_risk_groups(reps[[b]], high_risk_threshold) != lab_main)
  }

  # per-event patient counts, constant down each event's rows
  n_present <- colSums(is.na(main))
  n_absent <- colSums(!is.na(main))

  # keep only pairs whose event was absent at observation
  pair_list[[ct]] <- data.table(
    patient_id = rep(rownames(main), times = n_ev)[keep],
    cancer_type = ct,
    event = rep(colnames(main), each = n_pat)[keep],
    n_present = rep(n_present, each = n_pat)[keep],
    n_absent = rep(n_absent, each = n_pat)[keep],
    main_score = main_vec[keep],
    boot_sd = rowSds(boot_cells)[keep],
    rmsd_from_main = sqrt(rowMeans((boot_cells - main_vec)^2))[keep],
    flip_fraction = as.vector(flip_count)[keep] / B,
    n_reps = B
  )

}

# bind across cancer types
pairs_dt <- rbindlist(pair_list)
comps_dt <- rbindlist(comp_list)

rm(main, reps, boot_cells, main_vec, keep, lab_main, flip_count, pair_list, comp_list, main_mats,
   boot_mats)

# summarise for each of the 367 distinct events
events_dt <- pairs_dt[, .(n_reps = n_reps[1],
                          n_absent = .N,
                          # how many patients the event is called high risk for in the main analysis
                          n_high_main = sum(main_score >= high_risk_threshold),
                          main_sd = sd(main_score),
                          rmsd = sqrt(mean(rmsd_from_main^2))),
                      by = .(cancer_type, event)]

####################################################################################################

##### print summary
####################################################################################################

cat(sprintf("\nPOOLED over %s pairs and %d events\n",
            format(nrow(pairs_dt), big.mark = ","), nrow(events_dt)))
cat(sprintf("  across-replicate SD      median %.4f   IQR %.4f - %.4f\n",
            median(pairs_dt$boot_sd),
            quantile(pairs_dt$boot_sd, 0.25), quantile(pairs_dt$boot_sd, 0.75)))
cat(sprintf("  RMSD from main analysis  median %.4f   IQR %.4f - %.4f\n",
            median(pairs_dt$rmsd_from_main),
            quantile(pairs_dt$rmsd_from_main, 0.25), quantile(pairs_dt$rmsd_from_main, 0.75)))
cat(sprintf("  label flips              %.2f%% of pair-replicate comparisons; %.2f%% of pairs flip at least once\n",
            100 * mean(pairs_dt$flip_fraction), 100 * mean(pairs_dt$flip_fraction > 0)))

# the same flips, broken down over score bins laid out so that the high-risk threshold sits at the
# centre of one of them rather than wherever a grid anchored at 0 happens to put it. a bin's flip
# rate then reads as a distance from the threshold. the outermost bin per side is closed off at 0
# and at 1, which leaves those two a little wider than the rest
flip_breaks <- high_risk_threshold + flip_bin_width * (seq(-10, 10) + 0.5)
flip_breaks <- c(0, flip_breaks[flip_breaks > flip_bin_width / 2 & flip_breaks < 1 - flip_bin_width / 2], 1)

# a pair contributes flip_fraction * n_reps flipped comparisons, so summing that over a bin counts
# the flips it holds. pct_of_all_flips therefore says where the flips sit, not how likely one is
total_flips <- sum(pairs_dt$flip_fraction * pairs_dt$n_reps)

flip_tbl <- pairs_dt[, .(n_pairs = .N,
                         pct_comparisons = round(100 * mean(flip_fraction), 2),
                         pct_pairs_ever = round(100 * mean(flip_fraction > 0), 2),
                         pct_of_all_flips = round(100 * sum(flip_fraction * n_reps) / total_flips, 2)),
                     by = .(bin = cut(main_score, breaks = flip_breaks, include.lowest = TRUE,
                                      dig.lab = 3))][order(bin)]
cat("\n")
print(flip_tbl, row.names = FALSE)

####################################################################################################

##### write outputs
####################################################################################################

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

fwrite(events_dt, file.path(out_dir, event_tbl_fn))
cat(paste0("\nWrote ", file.path(out_dir, event_tbl_fn), "\n"))

####################################################################################################

##### contour plot of main-analysis score against every replicate score
####################################################################################################

# the regions are cut from the density of the comparisons over the panel, built in three steps
#
# 1. count the comparisons on the grid. counts[i, j] holds those whose main-analysis score falls in
#    cell i and whose replicate score falls in cell j. a score of exactly 1 goes to the last cell
grid_mid <- (seq_len(density_grid) - 0.5) / density_grid
cell_x <- pmin(floor(comps_dt$main_score * density_grid) + 1, density_grid)
cell_y <- pmin(floor(comps_dt$rep_score * density_grid) + 1, density_grid)
counts <- matrix(tabulate((cell_y - 1) * density_grid + cell_x, nbins = density_grid^2),
                 nrow = density_grid)

# 2. smooth the counts along both axes. kernel[i, k] is the weight cell k passes on to cell i. the
#    scores end at 0 and at 1, so a cell near an edge would pass part of its weight to cells that do
#    not exist, and the density would come out too low along the edges. that part is folded back in
#    by mirroring the kernel at both edges, which also keeps the smoothed counts summing to the
#    number of comparisons
kernel <- outer(grid_mid, grid_mid, function(a, b) {
  dnorm(a - b, sd = density_bandwidth) + dnorm(a + b, sd = density_bandwidth) +
    dnorm(a + b - 2, sd = density_bandwidth)
}) / density_grid
smoothed <- kernel %*% counts %*% kernel

# 3. find the density each region ends at. a region is all cells at or above one density, which
#    makes it the smallest one for whatever share it holds, every cell outside it being less dense
#    than every cell inside. the cells are walked from the densest down, adding up the comparisons
#    they actually hold, and a region ends at the density of the cell where that sum first reaches
#    its share
region_shares <- sort(region_shares)
by_density <- order(smoothed, decreasing = TRUE)
share_held <- cumsum(counts[by_density]) / sum(counts)
region_floor <- vapply(region_shares, function(s) smoothed[by_density][which(share_held >= s)[1]],
                       numeric(1))

# how much of the panel each region takes up, and how many comparisons the outermost one leaves
# out, for the write-up
region_labels <- paste0(format(100 * region_shares, drop0trailing = TRUE, trim = TRUE), "%")
cat("\n")
for (i in seq_along(region_shares)) {
  cat(sprintf("Region holding %s of the comparisons: %.1f%% of the panel\n", region_labels[i],
              100 * mean(smoothed >= region_floor[i])))
}
cat(sprintf("Comparisons outside the outermost region: %s of %s\n\n",
            format(sum(counts[smoothed < min(region_floor)]), big.mark = ","),
            format(sum(counts), big.mark = ",")))

# one row per grid cell for the plot. as.vector() walks smoothed down its columns, so the
# main-analysis score runs through all its cells before the replicate score moves on by one
density_dt <- data.table(main_score = rep(grid_mid, times = density_grid),
                         rep_score = rep(grid_mid, each = density_grid),
                         density = as.vector(smoothed))

# one fill per region: the palette's nine steps, thinned out evenly from its third, the lightest
# that still stands out against the panel, to its darkest
region_fills <- RColorBrewer::brewer.pal(9, region_palette)[
  round(seq(3, 9, length.out = length(region_shares)))]

p <- ggplot(density_dt, aes(x = main_score, y = rep_score)) +
  # the bands between one region's edge and the next, from the outermost region inwards. each is
  # filled and labelled as the region it completes, so that the legend reads as nested regions
  geom_contour_filled(aes(z = density), breaks = c(rev(region_floor), Inf)) +
  # thin, so that it does not cover the innermost region, which sits right on it
  geom_abline(slope = 1, intercept = 0, linewidth = 0.25, colour = "grey20") +
  geom_hline(yintercept = high_risk_threshold, linetype = "dashed", linewidth = 0.3,
             colour = threshold_col) +
  geom_vline(xintercept = high_risk_threshold, linetype = "dashed", linewidth = 0.3,
             colour = threshold_col) +
  # annotate the high-risk threshold line
  annotate("text", x = 0, y = high_risk_threshold,
          label = "high-risk\nthreshold", hjust = 0, vjust = -0.15, lineheight = 0.9,
          size = base_pt / .pt, colour = threshold_col, family = plot_family) +
  # the bands come ordered from the least dense, hence the light-to-dark fills against the labels
  # in reverse. the legend is then turned round to list the regions from the inside out
  scale_fill_manual(values = region_fills, labels = rev(region_labels), name = "share inside",
                    guide = guide_legend(reverse = TRUE)) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "risk score, main analysis",
       y = "risk score, bootstrap replicates",
       tag = "C") +
  theme_plos(base = base_pt, family = plot_family, base_theme = theme_minimal) +
  theme(axis.title = element_text(size = base_pt),
        legend.title = element_text(size = base_pt, margin = margin(b = 1)),
        legend.key.height = unit(2.3, "mm"),
        legend.key.width = unit(3.2, "mm"),
        legend.key.spacing.y = unit(0.2, "mm"),
        panel.grid.minor = element_blank())
 
if (legend_inside) {
  p <- p + theme(legend.position = "inside",
                 legend.position.inside = c(0.02, 0.98),
                 legend.justification = c(0, 1),
                 legend.background = element_rect(fill = adjustcolor("white", alpha.f = 0.7),
                                                  colour = NA),
                 legend.margin = margin(1, 2, 1, 2))
} else {
  p <- p + theme(legend.position = "right",
                 legend.justification = c(0, 1),
                 legend.margin = margin(0, 0, 0, 2))
}
 
out_file <- file.path(out_dir, contour_fn)
cairo_pdf(out_file, width = panel_w_in, height = panel_h_in, family = plot_family)
print(p)
invisible(dev.off())

cat("Wrote ", file.path(out_dir, contour_fn), "\n", sep = "")

####################################################################################################

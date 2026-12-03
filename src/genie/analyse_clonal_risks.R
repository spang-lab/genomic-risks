# this script correlates MHN risk scores/labels against a subclonal-masking ground truth in
# GENIE-exclusive samples that have no MSK-CHORD counterpart
#
# src/genie/compile_events.R takes each such sample's real genomic profile, identifies likely
# subclonal mutations by VAF, and flips them 1 -> 0. src/genie/sc_masked_simulations.py and
# src/genie/process_sc_masked_sims_against_model_patients.R then score the masked profile against
# the model cohort.
#   outcome = 1  the event was masked, i.e. it IS present in the real profile
#   outcome = 0  the event was genuinely absent in the real profile
#
# here, first we build the data table the regressions are based on:
# one row = one event absent in the masked, risk-labeled state of a sample, paired with that same
# sample's real observation as the confirmation. 
#
# what differs from the paired analysis, and why:
#  - only mutations are masked and we have only one physical sample per patient, so the event
#    class and time lag covars of the paired analysis do not apply here.
#  - base_freq is MSK-CHORD prevalence, exactly as in the paired analysis. it deliberately does not
#    come from this cohort: the masked and real profiles differ by precisely the masking that
#    defines the outcome, so a prevalence taken from either would be a function of the outcome
#  - an additional requirement for sample inclusion is that masking succeeded for at least 1 event
#
# outputs, written to results/misc/genie/:
# clonal_analysis_data.csv      the filtered subset the models were fitted on
# clonal_per_event_results.csv  one row per event fitted in the per-event loop
# clonal_model_summary.csv      one row per fit, with what it says about the risk term
# clonal_coefficients.csv       one row per fixed effect per fit, with reference levels
# clonal_random_effects.csv     one row per variance component of the two main fits
# clonal_fit_objects.rds        fitted models and per-event results

##### set up environment
####################################################################################################

# clear env
rm(list = ls())

# load packages
library(lme4)

# source helper functions
source("src/helpers.R")

# set the cancer types to process, named as their results/ subdirectory
ctype_dir_codes <- c("bowel", "breast", "lung", "pancreas", "prostate")

# set input paths shared across cancer types
unmatched_meta_path <- "data/prepped/genie/unmatched_samples_metadata.csv"
tmb_path <- "data/genie/tmb_20.0-public.tsv"
masking_log_path <- "results/misc/genie/sc_masking_log.csv"

# set the directories holding the real (unmasked) event matrices and the masked-state risk scores
genie_events_dir <- "results/misc/genie/events"
risk_scores_dir <- "results/misc/genie/risks"

# set the relative path of the MSK-CHORD risk scores, read only to derive base_freq
chord_scores_relpath <- "simulation/base_event_risks.csv"

# set the output directory
out_dir <- "results/misc/genie"

# in preliminary analyses we found that the effect for continuous scores does not seem to 
# be linear but particularly strong for very high TMB. therefore we decided to use a binned
# covar (bins according to the cBioPortal convention)
tmb_bin_breaks <- c(-Inf, 2, 16, Inf)
tmb_bin_labels <- c("Low (<2)", "Mid (2-16)", "High (>16)")

# guards for the per-event loop to avoid trying fits on sparse data: 
# min_scan_high_frac - minimum fraction of all risk scores for that event which must be exceeding the 
#                      high-risk threshold. main bottleneck
# min_scan_rarer_out - minimum count of either outcome (gained/not gained) for that event. 
#                      usually applies to the gained part
# min_scan_patients -  minimum patients contributing
min_scan_high_frac <- 0.05
min_scan_rarer_out <- 10
min_scan_patients <- 50

# risk group label threshold (should be a project-wide convention)
high_risk_threshold <- 2/3

####################################################################################################


##### input checks and shared inputs
####################################################################################################

if (!file.exists(unmatched_meta_path)) stop("Not found: ", unmatched_meta_path, " - run src/genie/find_samples.R first")
if (!file.exists(masking_log_path)) stop("Not found: ", masking_log_path, " - run src/genie/compile_events.R first")
if (!dir.exists(risk_scores_dir)) stop("Not found: ", risk_scores_dir, " - run src/genie/process_sc_masked_sims_against_model_patients.R first")
if (!file.exists(tmb_path)) stop("Not found: ", tmb_path)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# get patient - sample mapping
unmatched_meta <- read.csv(unmatched_meta_path, stringsAsFactors = FALSE)
sample_patient_id <- setNames(as.character(unmatched_meta$PATIENT_ID), unmatched_meta$SAMPLE_ID)

# per-sample TMB. the released column is per base, and multiplying by 1e6 reproduces the file's own
# tmb_bin boundaries, so this puts it on the mutations per megabase scale MSK-CHORD reports. the
# file keys samples with the GENIE centre prefix that our sample IDs have had stripped
tmb_table <- read.delim(tmb_path, check.names = FALSE, stringsAsFactors = FALSE,
                        na.strings = c("NA", ""))
sample_tmb <- setNames(as.numeric(tmb_table$tmb) * 1e6,
                       sub("^GENIE-MSK-", "", tmb_table$SAMPLE_ID))

# only samples in which masking actually flipped an event are relevant here
masking_log <- read.csv(masking_log_path, stringsAsFactors = FALSE)
masked_sample_ids <- masking_log$SAMPLE_ID[masking_log$masking_status == "masking successful"]

# how many events masking flipped per sample, used by the single-mask sensitivity refit below
sample_n_masked <- setNames(as.integer(masking_log$n_masked), masking_log$SAMPLE_ID)

cat(paste0("\n", length(masked_sample_ids), " of ", nrow(masking_log),
           " samples were successfully masked\n"))

####################################################################################################


##### build per-event outcome/predictor table
####################################################################################################

ctype_frames <- list()

for (code in ctype_dir_codes) {

  cat(paste0("Building rows for ", code, "...\n"))

  genie_events_path <- file.path(genie_events_dir, paste0(code, "_events.csv"))
  risk_scores_path <- file.path(risk_scores_dir, paste0(code, "_sc_masked_event_risks.csv"))
  chord_scores_path <- file.path("results", code, chord_scores_relpath)

  if (!file.exists(risk_scores_path)) {
    stop("Not found: ", risk_scores_path,
         " - run src/genie/process_sc_masked_sims_against_model_patients.R first")
  }
  if (!file.exists(chord_scores_path)) {
    stop("Not found: ", chord_scores_path, " - run src/process_main_simulations.R first")
  }

  # real (unmasked) profiles are the confirmation; the risk scores describe the masked state
  genie_events <- read.csv(genie_events_path, check.names = FALSE, row.names = 1)
  risk_scores <- read.csv(risk_scores_path, check.names = FALSE, row.names = 1)
  chord_scores <- read.csv(chord_scores_path, check.names = FALSE, row.names = 1)
  risk_groups <- derive_risk_groups(risk_scores, high_risk_threshold)

  events <- colnames(risk_groups)

  # sanity check that all event sets are identical
  if (!identical(colnames(genie_events), events) || !identical(colnames(chord_scores), events)) {
    stop("Event columns differ between the event, risk score and MSK-CHORD tables for cancer type: ",
         code, ". Expected identical names in identical order.")
  }

  genie_events <- as.matrix(genie_events)
  risk_scores <- as.matrix(risk_scores)

  # event baseline frequency: proportion of MSK-CHORD samples carrying the event, which is where a
  # score is NA. the same quantity the paired analysis uses, and external to this cohort
  base_freq_vec <- colMeans(is.na(as.matrix(chord_scores)))

  # only mutations can be masked, so only they carry signal
  mut_events <- grep(" \\(M\\)$", events, value = TRUE)

  # the confirmation cases: successfully masked samples of this cancer type
  sample_ids <- rownames(risk_groups)[rownames(risk_groups) %in% masked_sample_ids]

  cat(paste0("  ", length(sample_ids), " successfully masked samples, ",
             length(mut_events), " mutation events\n"))

  if (length(sample_ids) == 0) next

  sample_frames <- vector("list", length(sample_ids))

  for (i in seq_along(sample_ids)) {

    sid <- sample_ids[i]
    risk_row <- risk_groups[sid, ]

    # mutation events absent in the masked state are the ones at stake. an event present in the
    # masked state was never a candidate, and one absent in both states is a genuine negative
    absent_events <- mut_events[risk_row[mut_events] != "present"]
    if (length(absent_events) == 0) next

    sample_frames[[i]] <- data.frame(
      PATIENT_ID = sample_patient_id[[sid]],
      SAMPLE_ID = sid,
      cancer_type = code,
      tmb = sample_tmb[[sid]],
      n_masked = sample_n_masked[[sid]],
      event_id = absent_events,
      base_freq = unname(base_freq_vec[absent_events]),
      risk_label = unname(risk_row[absent_events]),
      risk_score = unname(risk_scores[sid, absent_events]),
      # outcome = if the event is present in the real profile, i.e. if it was masked
      outcome = unname(as.numeric(genie_events[sid, absent_events] == 1)),
      stringsAsFactors = FALSE
    )
  }

  ctype_frames[[code]] <- do.call(rbind, sample_frames)
}

out_df <- do.call(rbind, ctype_frames)
rownames(out_df) <- NULL

if (is.null(out_df) || nrow(out_df) == 0) stop("No masked samples found - nothing to analyse")

cat(paste0("\nBuilt ", nrow(out_df), " rows over ", length(unique(out_df$PATIENT_ID)), " patients\n"))

####################################################################################################


##### enforce column types/order and flag complete rows
####################################################################################################

out_df$PATIENT_ID <- as.character(out_df$PATIENT_ID)
out_df$SAMPLE_ID <- as.character(out_df$SAMPLE_ID)
out_df$cancer_type <- factor(out_df$cancer_type, levels = ctype_dir_codes)
out_df$tmb <- as.numeric(out_df$tmb)
out_df$tmb_bin <- cut(out_df$tmb, breaks = tmb_bin_breaks, labels = tmb_bin_labels)
out_df$n_masked <- as.integer(out_df$n_masked)
out_df$event_id <- as.character(out_df$event_id)
out_df$base_freq <- as.numeric(out_df$base_freq)
out_df$risk_score <- as.numeric(out_df$risk_score)
out_df$outcome <- as.numeric(out_df$outcome)

# levels taken from what actually occurs, with the reference set explicitly, so no declared-but-empty
# level can contribute an all-zero design column and no observed value can be coerced to NA
out_df$risk_label <- relevel(factor(out_df$risk_label), ref = "normal_risk")

# make event key - concatenation of event identity and the model's cancer type
out_df$event_key <- paste(out_df$cancer_type, out_df$event_id, sep = ":")

col_order <- c("PATIENT_ID", "SAMPLE_ID", "cancer_type", "tmb", "tmb_bin", "n_masked",
               "event_id", "event_key",
               "base_freq", "risk_label", "risk_score", "outcome")
out_df <- out_df[, col_order]

# valid = row has no missing values across any column
out_df$valid <- complete.cases(out_df)

# report incompleteness
if (!all(out_df$valid)) {
  na_counts <- colSums(is.na(out_df[, col_order, drop = FALSE]))
  cat(paste0("\n", sum(!out_df$valid), " of ", nrow(out_df), " rows incomplete. NAs per column:\n"))
  print(na_counts[na_counts > 0])
}

####################################################################################################


##### assemble the analysis subset
####################################################################################################

main_df <- out_df[which(out_df$valid), ]

if (nrow(main_df) == 0) stop("Analysis subset is empty")

# center/scale continuous predictors so their coefficients are comparable to one another; no other
# transformation.
#
# the risk score is the exception: we center at 0.5 and scale to units of 0.1 (as in the survival analysis)
score_centre <- 0.5
score_scale <- 0.1

base_freq_mean <- mean(main_df$base_freq); base_freq_sd <- sd(main_df$base_freq)

main_df$risk_score_c <- as.numeric(scale(main_df$risk_score, score_centre, score_scale))
main_df$base_freq_z <- as.numeric(scale(main_df$base_freq, base_freq_mean, base_freq_sd))
main_df <- droplevels(main_df)

# report what the main models are fitted on
cat("\nMain subset:\n")
cat(sprintf("  %6d patients, one masked sample each\n", length(unique(main_df$PATIENT_ID))))
cat(sprintf("  %6d cancer type x event combinations\n", length(unique(main_df$event_key))))
cat(sprintf("  %6d risk-outcome rows, gain rate %.4f\n", nrow(main_df), mean(main_df$outcome)))

# report patient counts per cancer type
ctype_pat <- unique(main_df[, c("PATIENT_ID", "cancer_type")])
ctype_n <- sort(table(droplevels(ctype_pat$cancer_type)), decreasing = TRUE)

cat(paste0("\nPatients per cancer type in the main subset (", length(ctype_n), " types):\n"))
for (ct in names(ctype_n)) {
  cat(sprintf("  %-8s %4d patients (%.1f%%)\n",
              ct, ctype_n[[ct]], 100 * ctype_n[[ct]] / length(unique(main_df$PATIENT_ID))))
}

####################################################################################################


##### main models: mixed-effects logistic regression
####################################################################################################

# crossed random intercepts for the event and the patient

# the same non-default optimizer the paired analysis needs, so the two arms are fitted identically
glmer_ctrl <- glmerControl(optimizer = "bobyqa")

random_effects <- "(1 | event_key) + (1 | PATIENT_ID)"

# no event_class: only mutations are in play. no time lag or sample type: one sample per pair
fixed_effects <- "cancer_type + tmb_bin + base_freq_z"

# risk encoded as the categorical label (normal_risk reference)
main_labels <- glmer(as.formula(paste("outcome ~ risk_label +", fixed_effects, "+", random_effects)),
                     data = main_df, family = binomial, control = glmer_ctrl)

cat("\n=== MAIN: mixed effects, risk label ===\n")
print(summary(main_labels), correlation = FALSE)

# risk encoded as the continuous MHN score
main_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", fixed_effects, "+", random_effects)),
                     data = main_df, family = binomial, control = glmer_ctrl)

cat("\n=== MAIN: mixed effects, risk score ===\n")
print(summary(main_scores), correlation = FALSE)

####################################################################################################


##### per-event loop over the main subset
####################################################################################################

scan <- per_event_scan(main_df,
                       covariates = "tmb_bin",
                       min_high_frac = min_scan_high_frac,
                       min_rarer_out = min_scan_rarer_out,
                       min_patients = min_scan_patients)
event_stats <- scan$event_stats
scan_df <- scan$scan_df

if (!is.null(scan_df)) {
  write.csv(scan_df, file = file.path(out_dir, "clonal_per_event_results.csv"), row.names = FALSE)
}

####################################################################################################


##### sensitivity refits (supplementary)
####################################################################################################

# each refit changes exactly one thing about the main models

# without the random effect - this estimates a population-averaged effect, 
# closer to 0 by construction, similar to what a marginal OR would be for the main fits
fixed_labels <- glm(as.formula(paste("outcome ~ risk_label +", fixed_effects)), data = main_df, family = binomial)
fixed_scores <- glm(as.formula(paste("outcome ~ risk_score_c +", fixed_effects)), data = main_df, family = binomial)

# the risk score centred within patient, and then scaled to 0.1 units as always
main_df$risk_score_within <- (main_df$risk_score -
                                ave(main_df$risk_score, main_df$PATIENT_ID)) / score_scale
within_scores <- glmer(as.formula(paste("outcome ~ risk_score_within +", fixed_effects, "+", random_effects)),
                       data = main_df, family = binomial, control = glmer_ctrl)

# restricted to samples in which masking flipped exactly one event
single_mask_df <- droplevels(main_df[main_df$n_masked == 1, ])
single_mask_re <- "(1 | event_key)"
single_mask_labels <- glmer(as.formula(paste("outcome ~ risk_label +", fixed_effects, "+", single_mask_re)),
                            data = single_mask_df, family = binomial, control = glmer_ctrl)
single_mask_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", fixed_effects, "+", single_mask_re)),
                            data = single_mask_df, family = binomial, control = glmer_ctrl)

# with the events the per-event loop's high-risk-share guard excludes dropped
spread_df <- droplevels(main_df[main_df$event_key %in% event_stats$event_key[!event_stats$fail_high], ])
spread_labels <- glmer(as.formula(paste("outcome ~ risk_label +", fixed_effects, "+", random_effects)),
                       data = spread_df, family = binomial, control = glmer_ctrl)
spread_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", fixed_effects, "+", random_effects)),
                       data = spread_df, family = binomial, control = glmer_ctrl)

####################################################################################################


##### summarise every fit into one table
####################################################################################################

fits <- list(main_labels = main_labels, main_scores = main_scores,
             fixed_labels = fixed_labels, fixed_scores = fixed_scores,
             single_mask_labels = single_mask_labels, single_mask_scores = single_mask_scores,
             spread_labels = spread_labels, spread_scores = spread_scores,
             within_scores = within_scores)

fit_data <- list(main_labels = main_df, main_scores = main_df,
                 fixed_labels = main_df, fixed_scores = main_df,
                 single_mask_labels = single_mask_df, single_mask_scores = single_mask_df,
                 spread_labels = spread_df, spread_scores = spread_df,
                 within_scores = main_df)

model_summary <- summarise_fits(fits, fit_data, sample_col = "SAMPLE_ID")

cat("\n=== risk term across all fits ===\n")
cat("fixed_* fits are population-averaged: some shrinkage of their coefficient is expected\n")
print(model_summary[, c("fit", "converged", "singular", "n_rows", "n_patients", "outcome_rate",
                        "odds_ratio", "ci_low", "ci_high", "p_wald")],
      row.names = FALSE, digits = 4)

# the file drops the estimate and its standard error, which clonal_coefficients.csv carries
summary_cols <- c("fit", "mixed", "converged", "singular", "n_rows", "n_patients", "n_samples",
                  "n_events", "outcome_rate", "term", "odds_ratio", "ci_low", "ci_high", "p_wald")
write.csv(round_table(model_summary[, summary_cols], p_cols = "p_wald"),
          file = file.path(out_dir, "clonal_model_summary.csv"), row.names = FALSE)

# the coefficients of every fit, one row per fixed effect and one per factor reference level
coefficients <- tidy_fixed_effects(fits, arm = "clonal")
write.csv(coefficients, file = file.path(out_dir, "clonal_coefficients.csv"), row.names = FALSE)

# the random intercepts of the two main fits, which are what the supplementary table reports. not
# called random_effects: that name already holds the formula term. profiling makes this slow
re_table <- tidy_random_effects(fits[c("main_labels", "main_scores")], arm = "clonal")

cat("\n=== random effects of the main fits ===\n")
print(re_table, row.names = FALSE, digits = 4)

write.csv(round_table(re_table), file = file.path(out_dir, "clonal_random_effects.csv"),
          row.names = FALSE)

cat(sprintf("\nWrote %d coefficients over %d fits and %d variance components of the main fits\n",
            nrow(coefficients), length(fits), nrow(re_table)))

####################################################################################################


##### persist the analysis data and the fitted models
####################################################################################################

write.csv(main_df, file = file.path(out_dir, "clonal_analysis_data.csv"), row.names = FALSE)

saveRDS(list(main_df = main_df, fits = fits, scan = scan_df, model_summary = model_summary),
        file = file.path(out_dir, "clonal_fit_objects.rds"))

cat(paste0("\nWrote ", nrow(main_df), " rows to clonal_analysis_data.csv, ",
           length(fits), " fits to clonal_fit_objects.rds (",
           round(file.size(file.path(out_dir, "clonal_fit_objects.rds")) / 1024^2, 1), " MB)\n"))

####################################################################################################

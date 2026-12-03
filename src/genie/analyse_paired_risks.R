# this script correlates the MSK-CHORD risk scores/labels against events gained in GENIE-exclusive
# patient resamples
#
# it does so mainly by logistic regression, where the main predictor (alongside covars) is the risk
# the model assigned that absent event in the earlier primary tumor risk-scored sample (RS),
# the outcome is whether the event is called in the later metastasis confirmatory sample (CS).
#
# first, the script builds the input data table where one row = one event that was ABSENT in a RS,
# paired with one GENIE confirmation sample (CS) from the same patient. patients contribute one
# RS but may contribute several CS, so a patient-event combination can appear in several rows.
#
# it then fits (1) the main models, mixed-effects logistic regressions on metastatic CS only, once
# against the categorical risk labels and once against the continuous score; (2) a per-event loop
# over the same data; (3) a sensitivity section with refits featuring changed modeling choices.
#
# outputs, written to results/misc/genie/:
# paired_analysis_data.csv      the filtered subset the models were fitted on
# paired_per_event_results.csv  one row per event fitted in the per-event loop
# paired_model_summary.csv      one row per fit, with what it says about the risk term
# paired_coefficients.csv       one row per fixed effect per fit, with reference levels
# paired_random_effects.csv     one row per variance component of the two main fits
# paired_fit_objects.rds        fitted models, per-event results and the model summary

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
matched_meta_path <- "data/prepped/genie/matched_samples_metadata.csv"
clinical_path <- "data/chord/data_clinical_sample.txt"

# set the directory holding the compiled GENIE event matrices (written by src/genie/compile_events.R)
genie_events_dir <- "results/misc/genie/events"

# set the relative path of the per-cancer-type risk scores (written by src/process_main_simulations.R)
risk_scores_relpath <- "simulation/base_event_risks.csv"

# set the output directory
out_dir <- "results/misc/genie"

# downstream analysis parameter (NOT applied while the table is built below, only when the analysis
# subset is taken): the minimum lag between the CHORD RS and the GENIE CS, in days.
min_days_since_chord <- 183

# the CS sample type the main models are restricted to 
# a refit without this requirement is kept in the sensitivity section
main_cs_sample_type <- "Metastasis"

# requirements for a minimum genotype similarity between RS and CS, applied together: 
min_shared_events <- 1 # share at least this number of present events and
min_shared_fraction <- 0.25 # the CS has to have present at least that share of events which are present in the RS

# require the CS to carry the same broad cancer type label as the RS
require_matching_cancer_type <- TRUE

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

# risk group label threshold (project-wide convention)
high_risk_threshold <- 2/3

# define valid event class suffixes
valid_event_classes <- c("M", "Amp", "Del", "SV")

####################################################################################################


##### input checks and shared inputs
####################################################################################################

if (!file.exists(matched_meta_path)) stop("Not found: ", matched_meta_path, " - run src/genie/find_samples.R first")
if (!dir.exists(genie_events_dir)) stop("Not found: ", genie_events_dir, " - run src/genie/compile_events.R first")
if (!file.exists(clinical_path)) stop("Not found: ", clinical_path)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# load GENIE pair metadata
matched_meta <- read.csv(matched_meta_path, stringsAsFactors = FALSE)

# build per-CS lookups once, keyed by GENIE SAMPLE_ID
cs_patient_id <- setNames(as.character(matched_meta$PATIENT_ID), matched_meta$SAMPLE_ID)
cs_sample_type <- setNames(as.character(matched_meta$SAMPLE_TYPE), matched_meta$SAMPLE_ID)
cs_days <- setNames(as.numeric(matched_meta$days_since_chord), matched_meta$SAMPLE_ID)
cs_cancer_type <- setNames(as.character(matched_meta$CANCER_TYPE), matched_meta$SAMPLE_ID)

# load per-CHORD-sample clinical metadata (cBioPortal format: 4 commented rows, header on line 5)
clinical <- read.delim(clinical_path, skip = 4)

# build per-RS lookups once, keyed by CHORD SAMPLE_ID 
rs_patient_id <- setNames(as.character(clinical$PATIENT_ID), clinical$SAMPLE_ID)
rs_tmb <- setNames(as.numeric(clinical$TMB_NONSYNONYMOUS), clinical$SAMPLE_ID)
rs_cancer_type <- setNames(as.character(clinical$CANCER_TYPE), clinical$SAMPLE_ID)

####################################################################################################


##### build per-event outcome/predictor table
####################################################################################################

ctype_frames <- list()

for (code in ctype_dir_codes) {

  cat(paste0("Building paired rows for ", code, "...\n"))

  # load events and risk scores for this cancer type; the labels are derived from the scores
  genie_events_path <- file.path(genie_events_dir, paste0(code, "_events.csv"))
  risk_scores_path <- file.path("results", code, risk_scores_relpath)

  if (!file.exists(genie_events_path)) {
    stop("File not found: ", genie_events_path, " - run src/genie/compile_events.R first")
  }
  if (!file.exists(risk_scores_path)) {
    stop("File not found: ", risk_scores_path, " - run src/process_main_simulations.R first")
  }

  genie_events <- read.csv(genie_events_path, check.names = FALSE, row.names = 1)
  risk_scores <- read.csv(risk_scores_path, check.names = FALSE, row.names = 1)
  risk_groups <- derive_risk_groups(risk_scores, high_risk_threshold)

  events <- colnames(risk_groups)

  # sanity check that CHORD and GENIE events are indentical sets with identical order
  if (!identical(colnames(genie_events), events)) {
    stop("Event columns differ between the GENIE event matrix and the risk scores for cancer type: ",
         code, ". Expected identical names in identical order.")
  }

  genie_events <- as.matrix(genie_events)
  risk_scores <- as.matrix(risk_scores)

  # derive the event class from the trailing suffix
  event_class_vec <- sub("^.*\\(([A-Za-z]+)\\)$", "\\1", events)
  if (!all(event_class_vec %in% valid_event_classes)) {
    stop("Unrecognised event class in cancer type ", code, ": ",
         paste(unique(events[!event_class_vec %in% valid_event_classes]), collapse = ", "))
  }
  names(event_class_vec) <- events

  # event baseline frequency: proportion of CHORD samples in which the event is present
  base_freq_vec <- colMeans(as.matrix(risk_groups) == "present")

  # map RS samples to their patients
  rs_ids <- rownames(risk_groups)
  rs_pats <- rs_patient_id[rs_ids]
  if (any(duplicated(rs_pats))) {
    stop("Multiple CHORD samples for the same patient in cancer type: ", code)
  }
  rs_by_patient <- setNames(rs_ids, rs_pats)

  # get candidate CS
  cs_ids <- rownames(genie_events)
  cs_ids <- cs_ids[cs_ids %in% names(cs_patient_id)]

  # keep only CS whose patient is among the risk-scored RS
  cs_pats <- unname(cs_patient_id[cs_ids])
  keep <- cs_pats %in% names(rs_by_patient)
  cs_ids <- cs_ids[keep]
  cs_pats <- cs_pats[keep]

  # report (more filtering will happen before the fits)
  cat(paste0("  ", length(cs_ids), " GENIE confirmation samples pair to ",
             length(unique(cs_pats)), " of ", length(rs_ids), " risk-scored CHORD samples\n"))

  if (length(cs_ids) == 0) next

  # one frame per RS/CS pair, vectorised over that pair's absent events
  pair_frames <- vector("list", length(cs_ids))

  for (i in seq_along(cs_ids)) {

    gid <- cs_ids[i]
    rid <- rs_by_patient[[cs_pats[i]]]

    risk_row <- risk_groups[rid, ]

    # the RS profile: "present" is exactly where the training event matrix holds a 1, so the
    # profile can be read off the labels without loading that matrix again
    rs_present <- risk_row == "present"
    cs_present <- genie_events[gid, ] == 1
    n_shared <- sum(rs_present & cs_present)

    # events that were absent in the RS (have a risk label, not "present") are the ones at stake
    absent_events <- events[risk_row != "present"]
    if (length(absent_events) == 0) next

    pair_frames[[i]] <- data.frame(
      PATIENT_ID = cs_pats[i],
      RS_SAMPLE_ID = rid,
      cancer_type = code,
      tmb = rs_tmb[[rid]],
      GENIE_SAMPLE_ID = gid,
      genie_sample_type = cs_sample_type[[gid]],
      days_since_chord = cs_days[[gid]],
      n_shared_events = n_shared,
      n_present_rs = sum(rs_present),
      n_present_cs = sum(cs_present),
      rs_cancer_type = rs_cancer_type[[rid]],
      cs_cancer_type = cs_cancer_type[[gid]],
      event_id = absent_events,
      event_class = unname(event_class_vec[absent_events]),
      base_freq = unname(base_freq_vec[absent_events]),
      risk_label = unname(risk_row[absent_events]),
      risk_score = unname(risk_scores[rid, absent_events]),
      outcome = unname(as.numeric(genie_events[gid, absent_events] == 1)),
      stringsAsFactors = FALSE
    )
  }

  ctype_frames[[code]] <- do.call(rbind, pair_frames)
}

out_df <- do.call(rbind, ctype_frames)
rownames(out_df) <- NULL

if (is.null(out_df) || nrow(out_df) == 0) stop("No RS/CS pairs found - nothing to analyse")

cat(paste0("\nBuilt ", nrow(out_df), " rows over ", length(unique(out_df$PATIENT_ID)), " patients\n"))

####################################################################################################


##### enforce column types/order and flag complete rows
####################################################################################################

out_df$PATIENT_ID <- as.character(out_df$PATIENT_ID)
out_df$RS_SAMPLE_ID <- as.character(out_df$RS_SAMPLE_ID)
out_df$cancer_type <- factor(out_df$cancer_type, levels = ctype_dir_codes)
out_df$tmb <- as.numeric(out_df$tmb)
out_df$tmb_bin <- cut(out_df$tmb, breaks = tmb_bin_breaks, labels = tmb_bin_labels)
out_df$GENIE_SAMPLE_ID <- as.character(out_df$GENIE_SAMPLE_ID)
out_df$days_since_chord <- as.numeric(out_df$days_since_chord)
out_df$n_shared_events <- as.integer(out_df$n_shared_events)
out_df$n_present_rs <- as.integer(out_df$n_present_rs)
out_df$n_present_cs <- as.integer(out_df$n_present_cs)
out_df$rs_cancer_type <- as.character(out_df$rs_cancer_type)
out_df$cs_cancer_type <- as.character(out_df$cs_cancer_type)
out_df$event_id <- as.character(out_df$event_id)
out_df$event_class <- factor(out_df$event_class, levels = valid_event_classes)
out_df$base_freq <- as.numeric(out_df$base_freq)
out_df$risk_score <- as.numeric(out_df$risk_score)
out_df$outcome <- as.numeric(out_df$outcome)

# relevel and set reference levels
out_df$genie_sample_type <- relevel(factor(out_df$genie_sample_type), ref = "Primary")
out_df$risk_label <- relevel(factor(out_df$risk_label), ref = "normal_risk")

# make event key - concatenation of event identity and the model's cancer type
out_df$event_key <- paste(out_df$cancer_type, out_df$event_id, sep = ":")

col_order <- c("PATIENT_ID", "RS_SAMPLE_ID", "cancer_type", "tmb", "GENIE_SAMPLE_ID",
               "genie_sample_type", "days_since_chord", "n_shared_events", "n_present_rs",
               "tmb_bin", "n_present_cs", "rs_cancer_type", "cs_cancer_type",
               "event_id", "event_key", "event_class",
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


##### assemble analysis subsets
####################################################################################################

# the main subset: complete rows, CS taken sufficiently long after the RS, CS of the sample type the
# main models are about, RS/CS profiles sharing enough present events to be plausibly the same
# disease, and the two carrying the same cancer type. the two sensitivity subsets below relax
# exactly one requirement each, so their refits isolate it. the cancer type requirement is not
# relaxed anywhere: a pair whose type changed is not expected to show the association at all
base_keep <- out_df$valid & out_df$days_since_chord > min_days_since_chord

keep_type <- out_df$genie_sample_type == main_cs_sample_type
keep_shared <- out_df$n_shared_events >= min_shared_events &
                 out_df$n_shared_events >= min_shared_fraction * out_df$n_present_rs
keep_ctype <- if (require_matching_cancer_type) {
                out_df$rs_cancer_type == out_df$cs_cancer_type
              } else {
                rep(TRUE, nrow(out_df))
              }

# different sets of criteria for the different sensitivity refirs
main_df <- out_df[which(base_keep & keep_type & keep_shared & keep_ctype), ]
all_types_df <- out_df[which(base_keep & keep_shared & keep_ctype), ]
any_shared_df <- out_df[which(base_keep & keep_type & keep_ctype), ]

if (nrow(main_df) == 0) {
  stop("Main analysis subset is empty - check min_days_since_chord and main_cs_sample_type")
}

# center/scale continuous predictors so their coefficients are comparable to one another; no other
# transformation. the constants are taken from the main subset and reused for both sensitivity
# subsets, so all fits sit on one common ruler and stay comparable to the main models. that is why
# each subset is scaled with explicit center/scale values rather than on its own.
#
# the risk score is the exception: we center at 0.5 and scale to units of 0.1 (as in the survival analysis)
score_centre <- 0.5
score_scale <- 0.1

days_mean <- mean(main_df$days_since_chord); days_sd <- sd(main_df$days_since_chord)
base_freq_mean <- mean(main_df$base_freq); base_freq_sd <- sd(main_df$base_freq)

subsets <- list(main = main_df, all_types = all_types_df, any_shared = any_shared_df)

for (sub in names(subsets)) {
  d <- subsets[[sub]]
  d$risk_score_c <- as.numeric(scale(d$risk_score, score_centre, score_scale))
  d$days_since_chord_z <- as.numeric(scale(d$days_since_chord, days_mean, days_sd))
  d$base_freq_z <- as.numeric(scale(d$base_freq, base_freq_mean, base_freq_sd))
  subsets[[sub]] <- droplevels(d)
}

main_df <- subsets$main
all_types_df <- subsets$all_types
any_shared_df <- subsets$any_shared

# report what the main models are fitted on
cat("\nMain subset:\n")
cat(sprintf("  %6d patients\n", length(unique(main_df$PATIENT_ID))))
cat(sprintf("  %6d RS/CS pairs\n", nrow(unique(main_df[, c("RS_SAMPLE_ID", "GENIE_SAMPLE_ID")]))))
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


##### main models: mixed-effects logistic regression on metastatic confirmation samples
####################################################################################################

# crossed random intercepts for the event and the patient, treating the effect as a property of the
# patient rather than of the specific RS/CS sample pair. the CS sample type is not a covariate here:
# the main subset holds only one.

# the only non-default fitting choice, and it is needed: lme4's default stops at a point its own gradient check rejects
glmer_ctrl <- glmerControl(optimizer = "bobyqa")

random_effects <- "(1 | event_key) + (1 | PATIENT_ID)"

fixed_effects <- "cancer_type + tmb_bin + days_since_chord_z + base_freq_z + event_class"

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
                       covariates = "tmb_bin + days_since_chord_z",
                       min_high_frac = min_scan_high_frac,
                       min_rarer_out = min_scan_rarer_out,
                       min_patients = min_scan_patients)
event_stats <- scan$event_stats
scan_df <- scan$scan_df

if (!is.null(scan_df)) {
  write.csv(scan_df, file = file.path(out_dir, "paired_per_event_results.csv"), row.names = FALSE)
}

####################################################################################################


##### sensitivity refits (supplementary)
####################################################################################################

# each refit changes exactly one thing about the main models

# without the random effect - this estimates a population-averaged effect, 
# closer to 0 by construction, similar to what a marginal OR would be for the main fits
fixed_labels <- glm(as.formula(paste("outcome ~ risk_label +", fixed_effects)), data = main_df, family = binomial)
fixed_scores <- glm(as.formula(paste("outcome ~ risk_score_c +", fixed_effects)), data = main_df, family = binomial)

# without the CS sample type restriction. this subset holds several sample types, so unlike the main
# models it can and must carry sample type as a covariate
all_types_fixed <- paste(fixed_effects, "+ genie_sample_type")
all_types_labels <- glmer(as.formula(paste("outcome ~ risk_label +", all_types_fixed, "+", random_effects)),
                          data = all_types_df, family = binomial, control = glmer_ctrl)
all_types_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", all_types_fixed, "+", random_effects)),
                          data = all_types_df, family = binomial, control = glmer_ctrl)

# without the shared-event requirement
any_shared_labels <- glmer(as.formula(paste("outcome ~ risk_label +", fixed_effects, "+", random_effects)),
                           data = any_shared_df, family = binomial, control = glmer_ctrl)
any_shared_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", fixed_effects, "+", random_effects)),
                           data = any_shared_df, family = binomial, control = glmer_ctrl)

# the risk score centred within patient, and then scaled to 0.1 units as always
main_df$risk_score_within <- (main_df$risk_score -
                                ave(main_df$risk_score, main_df$PATIENT_ID)) / score_scale
within_scores <- glmer(as.formula(paste("outcome ~ risk_score_within +", fixed_effects, "+", random_effects)),
                       data = main_df, family = binomial, control = glmer_ctrl)

# with the events the per-event loop's high-risk-share guard excludes dropped
spread_df <- droplevels(main_df[main_df$event_key %in% event_stats$event_key[!event_stats$fail_high], ])
spread_labels <- glmer(as.formula(paste("outcome ~ risk_label +", fixed_effects, "+", random_effects)),
                       data = spread_df, family = binomial, control = glmer_ctrl)
spread_scores <- glmer(as.formula(paste("outcome ~ risk_score_c +", fixed_effects, "+", random_effects)),
                       data = spread_df, family = binomial, control = glmer_ctrl)

####################################################################################################


##### summarise every fit into one table
####################################################################################################

# one row per fit: how much data it saw, whether it converged, and what it says about the risk term.
# this replaces printing a summary for each of them

fits <- list(main_labels = main_labels, main_scores = main_scores,
             fixed_labels = fixed_labels, fixed_scores = fixed_scores,
             all_types_labels = all_types_labels, all_types_scores = all_types_scores,
             any_shared_labels = any_shared_labels, any_shared_scores = any_shared_scores,
             spread_labels = spread_labels, spread_scores = spread_scores,
             within_scores = within_scores)

fit_data <- list(main_labels = main_df, main_scores = main_df,
                 fixed_labels = main_df, fixed_scores = main_df,
                 all_types_labels = all_types_df, all_types_scores = all_types_df,
                 any_shared_labels = any_shared_df, any_shared_scores = any_shared_df,
                 spread_labels = spread_df, spread_scores = spread_df,
                 within_scores = main_df)

model_summary <- summarise_fits(fits, fit_data, sample_col = "GENIE_SAMPLE_ID")

cat("\n=== risk term across all fits ===\n")
cat("fixed_* fits are population-averaged: some shrinkage of their coefficient is expected\n")
print(model_summary[, c("fit", "converged", "singular", "n_rows", "n_patients", "outcome_rate",
                        "odds_ratio", "ci_low", "ci_high", "p_wald")],
      row.names = FALSE, digits = 4)

# the file drops the estimate and its standard error, which paired_coefficients.csv carries
summary_cols <- c("fit", "mixed", "converged", "singular", "n_rows", "n_patients", "n_samples",
                  "n_events", "outcome_rate", "term", "odds_ratio", "ci_low", "ci_high", "p_wald")
write.csv(round_table(model_summary[, summary_cols], p_cols = "p_wald"),
          file = file.path(out_dir, "paired_model_summary.csv"), row.names = FALSE)

# the coefficients of every fit, one row per fixed effect and one per factor reference level
coefficients <- tidy_fixed_effects(fits, arm = "paired")
write.csv(coefficients, file = file.path(out_dir, "paired_coefficients.csv"), row.names = FALSE)

# the random intercepts of the two main fits, which are what the supplementary table reports. not
# called random_effects: that name already holds the formula term. profiling makes this slow
re_table <- tidy_random_effects(fits[c("main_labels", "main_scores")], arm = "paired")

cat("\n=== random effects of the main fits ===\n")
print(re_table, row.names = FALSE, digits = 4)

write.csv(round_table(re_table), file = file.path(out_dir, "paired_random_effects.csv"),
          row.names = FALSE)

cat(sprintf("\nWrote %d coefficients over %d fits and %d variance components of the main fits\n",
            nrow(coefficients), length(fits), nrow(re_table)))

####################################################################################################


##### persist the analysis data and the fitted models
####################################################################################################

# the filtered main subset, as the analysis actually saw it. the unfiltered build is not written:
# it is reproduced in ~30 seconds by rerunning the sections above
write.csv(main_df, file = file.path(out_dir, "paired_analysis_data.csv"), row.names = FALSE)

saveRDS(list(main_df = main_df, fits = fits, scan = scan_df, model_summary = model_summary),
        file = file.path(out_dir, "paired_fit_objects.rds"))

cat(paste0("\nWrote ", nrow(main_df), " rows to paired_analysis_data.csv, ",
           length(fits), " fits to paired_fit_objects.rds (",
           round(file.size(file.path(out_dir, "paired_fit_objects.rds")) / 1024^2, 1), " MB)\n"))

####################################################################################################

# this script iterates across CHORD-matched CIViC evidence items, treating them as hypotheses about prognostic/predictive genomic events.
# for each such hypothesis, Cox regressions are fit on CHORD data, with the genomic event's presence status and/or risk score as main covariate of interest while adjusting for others
# the main covariate contributes either as a multilevel discrete covar (present, high/normal risk) or as continuous score after conditioning on absent cases
# the continuous score enters rescaled, so its coefficient is a hazard ratio per 0.1 of risk score after centering at 0.5
# cases are conditioned on the cancer type CIViC specifies; evidence items that name no cancer type are not analysed (see below)
# importantly, for putative predictive genomic events (event-treatment interaction), the treatment of interest contributes as time-dependent covariate
# and an interaction term between the main covariate and treatment is included
#
# outputs, written to results/misc/cox/:
# civic_gating_df.csv     one row per (item x outcome) cell: whether both encodings passed, and per encoding why not
# civic_results_wide.csv  one row per fitted model, with its estimands and diagnostics
# civic_fit_store.rds     the fitted coxph objects, keyed by fit_id (holds per-case data, not shared)

##### set up env
####################################################################################################

# clean env
rm(list=ls())

# load libraries
library(survival)

# source helper functions
source("src/helpers.R")

# load annotated CIViC evidence items that could be mapped onto MSK-CHORD
civic <- read.csv("data/prepped/civic_annotated.csv")

# load original MSK-CHORD metadata
patients <- read.delim("data/chord/data_clinical_patient.txt", skip = 4)
samples <- read.delim("data/chord/data_clinical_sample.txt", skip = 4)

# load original progression data
prog <- read.delim("data/chord/data_timeline_progression.txt")

# load prepared MSK-CHORD treatment data
tr_starts <- read.csv("data/prepped/chord/first_treatment_starts.csv", check.names = FALSE, row.names = 1)
tr_stops <- read.csv("data/prepped/chord/last_treatment_stops.csv", check.names = FALSE, row.names = 1)
tr_pre_seq <- read.csv("data/prepped/chord/pre_seq_treatment_total_days.csv", check.names = FALSE, row.names = 1)
tr_post_seq <- read.csv("data/prepped/chord/post_seq_treatment_total_days.csv", check.names = FALSE, row.names = 1)
tr_meta <- read.csv("data/prepped/chord/sample_treatment_metadata.csv", check.names = FALSE)

# set directory path that contains subdirs for each cancer type / trained MHN, and the output directory
base_dir <- "results"
out_dir <- "results/misc/cox"

# set mapping between MHN cancer type labels (directory names) and MSK-CHORD's CANCER_TYPE labels
cancer_type_map <- list(
  bowel = c("Colorectal Cancer"),
  breast = c("Breast Cancer"),
  lung = c("Non-Small Cell Lung Cancer"),
  pancreas = c("Pancreatic Cancer"),
  prostate = c("Prostate Cancer")
)

# set expected relative filepaths in each subdir: only risk scores are actually needed, 
# the other two files are loaded for convienence should the implementation change
risks_fp <- "simulation/civic_event_risks.csv"
events_fp <- "training/events.csv"
theta_fp <- "training/theta_sym_1se.csv"

# set user parameters
min_cell_events <- 5 # outcome events required per level of the discrete covariate (present, high/normal risk), per treatment state if predictive
min_covariate_level_events <- 5 # outcome events required per level of each categorical adjusting covariate
min_total_epp <- 10 # outcome events per parameter for overall stability
max_acquisition_lag <- 365 # tolerated days between sample acquisition and day 0 (the sequencing report)
do_pfs <- FALSE # whether PFS is fitted besides OS

# we require civic EIDs to have one of the following values in the "Significance" column,
# i.e., imply a effect direction in one of the following ways, otherwise the EID is skipped
directional_significance <- c("Poor Outcome", "Better Outcome",
                              "Sensitivity/Response", "Resistance", "Reduced Sensitivity", "Adverse Response")

# risk group label threshold (project-wide convention)
high_risk_threshold <- 2/3

# rescaling of the continuous risk score: centre and unit of the covariate the score-mode models use
score_centre <- 0.5
score_scale <- 0.1

# warn if a fitted score cohort's risk score varies less than this (fitting will happen, not a criterion)
min_score_sd <- 0.02

# the adjustment set of every model, fixed per cancer type. a fit whose cohort cannot support its set
# fails rather than being adjusted differently, so all models of a cancer type share one formula:
#   prognostic:  Surv(time, event)          ~ risk           + <adjustment set>
#   predictive:  Surv(tstart, tstop, event) ~ risk * treated + <adjustment set>
# sex is left out where it is constant (prostate) or too unbalanced to estimate (breast)
# TMB is binned, into 3 categories where high TMB is sufficiently common (colon, lung), otherwise 2
adjustment_sets <- list(
  bowel = c("age", "n_prior", "stage", "sex", "tmb_3bins"),
  lung = c("age", "n_prior", "stage", "sex", "tmb_3bins"),
  breast = c("age", "n_prior", "stage", "tmb_2bins"),
  pancreas = c("age", "n_prior", "stage", "sex", "tmb_2bins"),
  prostate = c("age", "n_prior", "stage", "tmb_2bins")
)

# levels of the discrete presence/risk encoding, the first being its reference level. as for the
# covariates below, every level is a hard requirement at the gate: the analysis reads the full triplet
event_levels <- c("normal_risk", "high_risk", "present")

# levels of the categorical covariates, the first of each being its reference level
# as for the covar as a whole, support of all individual levels is a hard requirement
covariate_levels <- list(
  sex = c("Female", "Male"),
  stage = c("localized", "regional", "distant"),
  tmb_3bins = c("Low (<2)", "Mid (2-16)", "High (>16)"),
  tmb_2bins = c("Low (<2)", "Mid+High (>=2)")
)

# TMB bin edges in mutations per Mb, following cBioPortal convention
tmb_breaks <- list(
  tmb_3bins = c(-Inf, 2, 16, Inf),
  tmb_2bins = c(-Inf, 2, Inf)
)

####################################################################################################

##### load MHN-related files for cancer type directories, perform some data checks
####################################################################################################

# check dirpath
if (!(is.character(base_dir) && length(base_dir) == 1 && !is.na(base_dir) && nzchar(trimws(base_dir)))) {
  stop("base_dir must be a single, non-empty character string.")
}
if (!dir.exists(base_dir)) {
  stop(sprintf("base_dir does not point to an existing directory: %s", base_dir))
}

# make sure the output directory exists
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# init list for genomic event risks and other mhn data per cancer type
mhn_data <- list()

# iterate over the cancer types to load all necessary files
for (ct_code in names(cancer_type_map)) {

  # set expected paths for the risk scores, the input event csv and the trained theta
  ct_dir <- file.path(base_dir, ct_code)
  risks_path <- file.path(ct_dir, risks_fp)
  events_path <- file.path(ct_dir, events_fp)
  theta_path <- file.path(ct_dir, theta_fp)

  # check that these exist, skip cancer type if not
  if (!file.exists(risks_path) || !file.exists(events_path) || !file.exists(theta_path)) {
    cat(paste0("Necessary files not found for ", ct_dir, ", skipping\n"))
    next
  }

  # load the data
  risks <- read.csv(risks_path, check.names = FALSE, row.names = 1)
  events <- read.csv(events_path, check.names = FALSE, row.names = 1)
  theta <- read.csv(theta_path, check.names = FALSE, row.names = 1)

  # store in list
  mhn_data[[ct_code]] <- list(
    risks = risks,
    events = events,
    theta = theta
  )
}

####################################################################################################


##### define some analysis-specific small helpers
####################################################################################################

# helper to record skipping reason
record_skip <- function(reason) {
  skip_reasons <<- c(skip_reasons, reason)
}

#' Get one genomic event's risk scores and risk group labels from a cancer type's score matrix
#'
#' Only the score is stored; the discrete label is derived from it here.
#'
#' @param risks Risk scores of one cancer type, samples in rows and events in columns.
#' @param event_id Character scalar, the genomic event's column name.
#' @param high_risk_threshold Numeric scalar, the score at or above which the label is high risk.
#'
#' @return A list of `ids`, `score` and `discrete`, or `NULL` if that MHN cannot score the genomic
#'   event.
extract_event_risk <- function(risks, event_id, high_risk_threshold) {
  if (!(event_id %in% colnames(risks))) return(NULL)
  list(
    ids = rownames(risks),
    score = setNames(risks[, event_id], rownames(risks)),
    discrete = derive_risk_groups(risks[, event_id, drop = FALSE], high_risk_threshold)[, 1]
  )
}

####################################################################################################

##### main analysis loop
####################################################################################################

# the outcomes fitted: OS anyway, and PFS too if do_pfs is set
fitted_outcomes <- c("OS", if (do_pfs) "PFS")

# evidence items that name no cancer type, or assert no direction of effect, are dropped here
civic_analysed <-civic[civic$CANCER_TYPE != "all" & civic$significance %in% directional_significance, ]
cat(sprintf("%d evidence items enter the loop: %d prognostic, %d predictive\n",
            nrow(civic_analysed),
            sum(civic_analysed$evidence_type == "Prognostic"),
            sum(civic_analysed$evidence_type == "Predictive")))

# init vars for recording results
skip_reasons <- character(0)
gating_records <- list()
fit_meta <- list()
fit_store <- list()

# iterate over civic hypotheses
pb <- txtProgressBar(min = 0, max = nrow(civic_analysed), style = 3)
for (h in seq_len(nrow(civic_analysed))) {

  # advance the progress bar
  setTxtProgressBar(pb, h)

  # get the hypothesis specifications
  H <- civic_analysed[h, ]

  # resolve the cancer type to its MHN / results subdirectory
  ctype <- H$CANCER_TYPE
  ctype_code <- names(cancer_type_map)[which(cancer_type_map == ctype)]
  if (length(ctype_code) != 1) stop("CANCER_TYPE could not be resolved to exactly one MHN: ", ctype)

  # get associated oncotree codes as specified by the source db mapping
  # as well as the trailing receptor status tag if it exists (used for breast cancer items only)
  subtypes <- parse_subtypes(H$ONCOTREE_CODE)
  otcodes <- intersect(subtypes$oncotree, unique(samples$ONCOTREE_CODE))
  h_receptors <- subtypes$receptors

  # get ID of the genomic event
  event_id <- H$mhn_events

  # get valid risks for the genomic event of interest in the specified cancer type
  event_risk <- extract_event_risk(mhn_data[[ctype_code]]$risks, event_id, high_risk_threshold)

  # if genomic event not available in MHN, record fail and skip civic entry
  if (is.null(event_risk)) {
    record_skip("event_not_in_specified_MHN")
    next
  }

  # get mode of hypothesis: predictive (therapy interaction) or prognostic (general association)
  hypo_prognostic <- H$evidence_type == "Prognostic"

  # if predictive, split agent string and resolve the relationship between multiple agents
  if (!hypo_prognostic) {

    h_agents <- unlist(strsplit(H$AGENT, ","))

    # is it multi-agent?
    if (!is.na(H$AGENT_INTERACTION)) {
      # if so, get relationship logic
      rel_logic <- if (H$AGENT_INTERACTION == "Substitutes") {"OR"} else if (H$AGENT_INTERACTION == "Combination") {"AND"} else {stop("Invalid agent interaction")}
    } else {
      rel_logic <- NULL
    }

  } else {
    h_agents <- NA
    rel_logic <- NULL
  }

  # get eligible patients under the civic-derived specifications
  eligible <- get_eligible_patients(tr_starts, tr_stops, tr_pre_seq, tr_post_seq, tr_meta, patients, samples,
                                    req_agents = h_agents,
                                    sample_type_labels = "Primary",
                                    oncotree_labels = otcodes,
                                    stage_labels = NULL, # no filters for staging although implemented, as these are never explicitly recorded in civic
                                    receptor_status = h_receptors,
                                    is_prognostic = hypo_prognostic,
                                    max_acquisition_lag = max_acquisition_lag,
                                    simulated_samples = event_risk$ids)

  # skip and record fail if no patient is eligible
  if (is.character(eligible)) {
    record_skip("no_eligible_patients")
    next
  }

  # if predictive, get treatment timing (resolved for Substitute/Combination treatment if necessary) for these patients
  treatment_times <- if (!hypo_prognostic) {
    get_treatment_timing(eligible, req_agents = h_agents, req_agents_relationship = rel_logic)
  } else {
    NA
  }

  # for Combination treatments, a patient may have received all agents at some point but never with
  # overlapping exposure windows. the "once treated, always treated" logic we adapted from Valero et al (https://doi.org/10.1038/s41588-020-00752-4)
  # would count them as treated from the first day of the last-started agent, but that would misrepresent
  # the concurrent nature of a Combination, so we treat such cases as never treated and report their
  # number (n_nonconcurrent_untreated) alongside the Cox result
  n_nonconcurrent_untreated <- if (hypo_prognostic) NA_integer_ else attr(treatment_times, "n_nonconcurrent_untreated")

  # get clinical outcomes (OS, PFS) for these patients
  outcomes <- get_outcomes(eligible, prog)

  # assemble dataset
  cohort <- assemble_cohort(eligible = eligible, treatment_times = treatment_times, outcomes = outcomes, risks = event_risk,
                            event_levels = event_levels,
                            covariate_levels = covariate_levels, tmb_breaks = tmb_breaks,
                            score_centre = score_centre, score_scale = score_scale)

  #  assert that every cohort must hold exactly one broad cancer type
  if (length(unique(cohort$cancer_type)) != 1) stop("cohort spans several cancer types for hypothesis ", H$evidence_id)

  # repeat the following for each outcome fitted
  for (oc in fitted_outcomes) {

    # test whether the data, specifically the outcome data, is dense enough to warrant
    # fitting Cox regressions for the CIViC item at hand. We aim for two fits, one
    # with discrete risk levels including cases that have the event present, and one 
    # with continuous risk where event-present cases are excluded. Both cohort versions
    # are tested independently, and a pass to fit is returned only if both versions
    # pass their individual test, so that either both or no fit is done. the exact criteria are, per version:
    # 1. every patient has follow-up time > 0, and there is at least one outcome event
    # 2. discrete only: every level in event_levels has >= min_cell_events outcome events, in both
    #    untreated and treated person-time if predictive
    # 3. score only: the score is not constant, and if predictive there are >= min_cell_events
    #    outcome events in both untreated and treated person-time
    # 4. every level of each categorical covariate in adjustment_sets[[ctype_code]] has
    #    >= min_covariate_level_events outcome events, and no continuous covariate is constant
    # 5. outcome events per model parameter >= min_total_epp
    cell <- gate_cell(cohort, oc, hypo_prognostic, adjustment_sets[[ctype_code]],
                      min_cell_events = min_cell_events,
                      min_covariate_level_events = min_covariate_level_events,
                      min_total_epp = min_total_epp,
                      cell_label = paste(H$evidence_id, oc))

    # record the cell's gating result, one row per (item x outcome)
    gating_records[[length(gating_records) + 1]] <- data.frame(hyp_id = H$evidence_id, cell$record)

    # no fit in either encoding unless both passed
    if (!cell$passed) next

    # if both did pass, run the following for each risk encoding
    for (risk_mode in c("discrete", "score")) {

      # get fit-ready cohort and spec for this encoding, as the gate left them
      fit_cohort <- cell$modes[[risk_mode]]$cohort
      model_spec <- cell$modes[[risk_mode]]$model_spec

      # warn for the (at this point very unlikely) case that the continuous score encoding has a low spread
      cohort_score_sd <- if (risk_mode == "score") sd(fit_cohort$risk_score) else NA_real_
      if (risk_mode == "score" && cohort_score_sd < min_score_sd)
        warning(sprintf("risk score SD %.4f below %.2f in score fit %s__%s__%s",
                        cohort_score_sd, min_score_sd, H$evidence_id, risk_mode, oc))

      # in discrete mode on a predictive civic item, statistically test whether
      # event presence is associated with receiving the treatment and record (no consequence on positive test)
      alloc_check <- if (!hypo_prognostic && risk_mode == "discrete") {
        treatment_event_coocurrence(fit_cohort)
      } else {
        data.frame(treat_prop_in_Mpos = NA_real_, treat_prop_in_Mneg = NA_real_,
                   prop_diff = NA_real_, odds_ratio = NA_real_, fisher_p = NA_real_)
      }
      
      # in discrete mode on a predictive civic item, statistically test whether
      # event presence is associated with being excluded from the Cox cohort due to 
      # having received the treatment in question before the day 0 sequencing report (no consequence on positive test)
      excl_check <- if (!hypo_prognostic && risk_mode == "discrete") {
        prior_treatment_exclusion_event_coocurrence(retained_ids = fit_cohort$PATIENT_ID,
                                                    excluded_ids = eligible$priorT_excluded_ids,
                                                    discrete_risks = event_risk$discrete)
      } else {
        data.frame(excl_n = NA_integer_, incl_n = NA_integer_, excl_Mpos_prop = NA_real_,
                   incl_Mpos_prop = NA_real_, odds_ratio = NA_real_, fisher_p = NA_real_)
      }

      # make a unique ID for this fit
      fit_id <- paste(H$evidence_id, risk_mode, oc, sep = "__")

      # build the fit formula and final df to model on - importantly, for the predictive case, 
      # patient rows are split here into untreated/treated by the counting process method 
      # (see https://cran.r-project.org/web/packages/survival/vignettes/timeline.pdf)
      built <- build_model_data(fit_cohort, model_spec)

      # fit the regression, return primary diagnostics alongside full fit object to be recorded
      fe <- fit_and_extract(built, model_spec, fit_id)

      # attach join keys + per-cell diagnostics to the wide record, then accumulate
      rec <- fe$record
      rec$hyp_id <- H$evidence_id
      rec$evidence_type <- H$evidence_type
      rec$cancer_type <- ctype
      rec$cohort_score_sd <- cohort_score_sd
      rec$risk_mode <- risk_mode
      rec$outcome <- oc
      rec$n_nonconcurrent_untreated <- n_nonconcurrent_untreated
      rec$n_dropped_event_present <- cell$modes[[risk_mode]]$n_dropped_event_present
      rec$n_dropped_na_outcome <- cell$modes[[risk_mode]]$n_dropped_na_outcome
      rec$alloc_or <- alloc_check$odds_ratio
      rec$alloc_fisher_p <- alloc_check$fisher_p
      rec$excl_or <- excl_check$odds_ratio
      rec$excl_fisher_p <- excl_check$fisher_p
      fit_meta[[length(fit_meta) + 1]] <- rec
      fit_store[[fit_id]] <- fe$fit
    }
  }
}
close(pb)

####################################################################################################

##### summarise and persist the necessary data
####################################################################################################

# stack the gating records, one row per (item x outcome) cell
gating_df <- if (length(gating_records)) do.call(rbind, gating_records) else NULL

# flatten the wide per-fit records into the results table
results_wide <- if (length(fit_meta)) do.call(rbind, fit_meta) else NULL

# items skipped before the gate, one line per reason
cat("\n")
for (reason in unique(skip_reasons))
  cat(sprintf("%d items skipped before the gate: %s\n", sum(skip_reasons == reason), reason))

# the rest is reported per outcome fitted, OS first, each in a block of its own: per evidence type the
# items gated and how many of them passed, i.e. were fit in both encodings; the fits those passes
# produced and how many of them did not converge or warned; and the gate's failures, with the evidence
# types as table columns, first which encodings failed in each failed cell, then each encoding's reasons,
# counted over the cells in which that encoding failed. reasons are shown without their "insufficient_"
# prefix to keep the tables within 80 columns
if (!is.null(gating_df)) {
  gated_type <- factor(civic_analysed$evidence_type[match(gating_df$hyp_id, civic_analysed$evidence_id)],
                       levels = c("Prognostic", "Predictive"))
  for (oc in fitted_outcomes) {
    g <- gating_df[gating_df$outcome == oc, ]
    type <- gated_type[gating_df$outcome == oc]
    fitted <- results_wide$outcome == oc
    n_fits <- sum(fitted)
    cat(sprintf("\nOutcome %s\n%s\n", oc, strrep("-", nchar(oc) + 8)))
    for (et in levels(type))
      cat(sprintf("%s: %d items gated, %d of which passed and were fit\n",
                  et, sum(type == et), sum(g$overall_passed[type == et])))
    cat(sprintf("%d items x 2 fits each for discrete/continuous score = %d fits\n", sum(g$overall_passed), n_fits))
    cat(sprintf("of %d, %d did not converge\n", n_fits, sum(!results_wide$converged[fitted])))
    cat(sprintf("of %d, %d were fit with a warning\n", n_fits, sum(results_wide$fit_warning[fitted])))

    d_failed <- !g$discrete_passed
    s_failed <- !g$score_passed
    cat(sprintf("\n%d cells failed the gate: %d in both encodings, %d in the discrete encoding only, %d in the score encoding only\n",
                sum(!g$overall_passed), sum(d_failed & s_failed), sum(d_failed & !s_failed), sum(!d_failed & s_failed)))
    cat(sprintf("\ndiscrete encoding failed in %d cells; first level (present, high or normal risk) short of %d outcome events [in which treatment state]:\n",
                sum(d_failed), min_cell_events))
    print(table(sub("^insufficient_", "", g$discrete_fail_reason[d_failed]), type[d_failed], dnn = NULL))
    cat(sprintf("\nscore encoding failed in %d cells:\n", sum(s_failed)))
    print(table(sub("^insufficient_", "", g$score_fail_reason[s_failed]), type[s_failed], dnn = NULL))
  }
}

# persist full model objects (keyed by fit_id, 1:1 with results_wide$fit_id)
saveRDS(fit_store, file = file.path(out_dir, "civic_fit_store.rds"))

# persist the summary tables so downstream analysis can run without refitting
write.csv(gating_df, file = file.path(out_dir, "civic_gating_df.csv"), row.names = FALSE)
write.csv(results_wide, file = file.path(out_dir, "civic_results_wide.csv"), row.names = FALSE)

####################################################################################################

# case study of one predictive CIViC item, EID 1535: RB1 loss of function predicting resistance to
# palbociclib in breast cancer. its source (Dean et al. 2010, PMID 20473330) is a study of breast
# cancer cell lines
#
# src/cox_analysis.R tests it on every eligible breast cancer patient with palbociclib as the
# treatment. after multiple testing correction, the treatment effect worsens significantly with
# an increasing score. this script looks closer at that interaction
#
# every fit keeps the stored fits' general formula and adjustment covariates:
#
#   Surv(tstart, tstop, event) ~ risk * treated + age + n_prior + stage + tmb_2bins
#
# the original setup, the one src/cox_analysis.R fits the item in, has palbociclib as the treatment,
# all breast cancer patients as the cohort and the item's genomic event, RB1 (M) OR RB1/13q (Del), all
# according to CIViC EID 1535. building on that, this script runs the following additional analyses:
#
#   1  1:1 reproduction of the initial fit
#   2  three refits on OS, each changing one setting of the original setup and keeping the others:
#      any CDK4/6 inhibitor as the treatment, HR+/HER2- patients only as the cohort, and the RB1
#      deletion alone as the genomic event
#   3  the RB1 deletion's risk score x treatment interaction against every other deletion which
#      is included in the breast cancer MHN and testable, by swapping the respective risk scores
#   4  a refit of the original setup on PFS
#
# any CDK4/6 inhibitor counts palbociclib, abemaciclib and ribociclib as substitutes, and HR+/HER2-
# requires HR "Yes" and HER2 "No". the RB1 deletion, like every other deletion, is taken as a genomic
# event of its own and scored on the MHN's base event risks. setups are gated as in the main
# analysis: all refits pass, the deletions that fail are not fitted, and those that pass are fitted
# in the score encoding only. discrete fits are reported per group off and on treatment against
# normal_risk patients off treatment, score fits per 0.1 of score and at the groups' median scores.
# p-values are unadjusted
#
# the script only prints to the console and writes nothing

##### set up env
####################################################################################################

# clean env
rm(list = ls())

# load libraries
library(survival)

# run the setup part of src/cox_analysis.R as is, i.e. everything above its main loop: the inputs,
# the user parameters and the shared helpers, so that every fit here follows its conventions
main_script <- readLines("src/cox_analysis.R")
loop_start <- grep("^##### main analysis loop", main_script)
stopifnot(length(loop_start) == 1)
setup_lines <- main_script[seq_len(loop_start - 1)]
eval(parse(text = setup_lines[!grepl("^rm\\(", setup_lines)]))

# the item as the main loop reads it, and the ONCOTREE codes of the breast cancer subtypes it covers
H <- civic[civic$evidence_id == 1535, ]
otcodes <- intersect(parse_subtypes(H$ONCOTREE_CODE)$oncotree, unique(samples$ONCOTREE_CODE))

# the treatments by their agents, and the cohorts by the receptor status they require
treatments <- list("palbociclib" = "PALBOCICLIB",
                   "any CDK4/6 inhibitor" = c("PALBOCICLIB", "ABEMACICLIB", "RIBOCICLIB"))
cohorts <- list("all breast" = NULL, "HR+/HER2-" = "receptor_status:HER2-_HR+")

# the risk scores of every single event of the MHN, the deletions among them. the item's genomic
# event combines two of them and is scored in the CIViC risk file instead
base_risks <- read.csv(file.path(base_dir, "breast/simulation/base_event_risks.csv"),
                       check.names = FALSE, row.names = 1)
deletions <- grep("\\(Del\\)$", colnames(base_risks), value = TRUE)
rb1_deletion <- "RB1/13q (Del)"

# the original setup, which every other setup changes in one setting
original <- list(treatment = "palbociclib", cohort = "all breast", event = H$mhn_events, outcome = "OS")

####################################################################################################

##### helpers
####################################################################################################

# helper to print a section title
heading <- function(title) cat(sprintf("\n%s\n%s\n", title, strrep("-", nchar(title))))

# helper to name a setup on one line
setup_label <- function(setup)
  sprintf("%s, %s, treated with %s, %s", setup$event, setup$cohort, setup$treatment, setup$outcome)

# helper to build a setup's cohort the way the main loop does and gate it as the main analysis does.
# a setup that passes is fitted in the given encodings, and every fit has to converge cleanly. a
# setup that fails stops the script, unless `may_fail`
fit_setup <- function(setup, encodings = c("discrete", "score"), may_fail = FALSE) {
  agents <- treatments[[setup$treatment]]
  risk <- extract_event_risk(if (setup$event == H$mhn_events) mhn_data$breast$risks else base_risks,
                             setup$event, high_risk_threshold)
  eligible <- get_eligible_patients(tr_starts, tr_stops, tr_pre_seq, tr_post_seq, tr_meta, patients, samples,
                                    req_agents = agents,
                                    oncotree_labels = otcodes,
                                    receptor_status = cohorts[[setup$cohort]],
                                    is_prognostic = FALSE,
                                    max_acquisition_lag = max_acquisition_lag,
                                    simulated_samples = risk$ids)
  treatment_times <- get_treatment_timing(eligible, req_agents = agents,
                                          req_agents_relationship = if (length(agents) > 1) "OR")
  cohort <- assemble_cohort(eligible = eligible, treatment_times = treatment_times,
                            outcomes = get_outcomes(eligible, prog), risks = risk,
                            event_levels = event_levels,
                            covariate_levels = covariate_levels, tmb_breaks = tmb_breaks,
                            score_centre = score_centre, score_scale = score_scale)
  gate <- gate_cell(cohort, setup$outcome, FALSE, adjustment_sets$breast,
                    min_cell_events = min_cell_events,
                    min_covariate_level_events = min_covariate_level_events,
                    min_total_epp = min_total_epp,
                    cell_label = setup_label(setup))
  cell <- list(setup = setup, gate = gate$record,
               fits = list(), records = list(), cohorts = list(), intervals = list())
  if (!gate$passed) {
    if (may_fail) return(cell)
    stop(setup_label(setup), " fails the gate: ", gate$record$overall_fail_reason)
  }

  # split patients into an untreated and a treated interval, as the main script does, and fit
  for (risk_mode in encodings) {
    mode <- gate$modes[[risk_mode]]
    model_data <- build_model_data(mode$cohort, mode$model_spec)
    fitted <- fit_and_extract(model_data, mode$model_spec, paste(setup_label(setup), risk_mode))
    stopifnot(fitted$record$converged, !fitted$record$fit_warning, !fitted$record$has_nonfinite_coef)
    cell$fits[[risk_mode]] <- fitted$fit
    cell$records[[risk_mode]] <- fitted$record
    cell$cohorts[[risk_mode]] <- mode$cohort
    cell$intervals[[risk_mode]] <- model_data$data
  }
  cell
}

# helper to get the hazard ratio, 95% CI and Wald p of a fit's event and treatment terms
hr_table <- function(fit) {
  s <- summary(fit)
  keep <- grepl("^risk|^treated$", rownames(s$coefficients))
  signif(data.frame(HR = s$conf.int[keep, "exp(coef)"], lower = s$conf.int[keep, "lower .95"],
                    upper = s$conf.int[keep, "upper .95"], p = s$coefficients[keep, "Pr(>|z|)"],
                    row.names = rownames(s$coefficients)[keep]), 3)
}

# helper to get the hazard ratio, 95% CI and Wald p of a weighted sum of a fit's coefficients, the
# variance of the sum coming from the fit's covariance matrix
combine <- function(fit, weights) {
  b <- coef(fit)
  stopifnot(names(weights) %in% names(b))
  a <- setNames(numeric(length(b)), names(b))
  a[names(weights)] <- weights
  est <- sum(a * b)
  se <- sqrt(drop(t(a) %*% vcov(fit) %*% a))
  z <- qnorm(0.975)
  data.frame(HR = exp(est), lower = exp(est - z * se), upper = exp(est + z * se),
             p = 2 * pnorm(-abs(est / se)))
}

# the hazard ratio of a fit's reference, which `combine()` has no terms for
reference <- data.frame(HR = 1, lower = NA, upper = NA, p = NA)

# helper to print the size of one fit: its patients, the intervals they are split into, which are
# what a summary's n counts, its outcome events, and the patients contributing treated person-time
report_size <- function(cell, risk_mode) {
  r <- cell$records[[risk_mode]]
  d <- cell$intervals[[risk_mode]]
  cat(sprintf("  %s fit: %d patients in %d intervals, %d events, %d contributing treated person-time\n",
              risk_mode, r$n_patients, nrow(d), r$n_events, sum(d$treated == 1)))
}

# helper to count outcome events by treatment state among the intervals of the patients `in_group`
count_events <- function(cell, risk_mode, in_group) {
  d <- cell$intervals[[risk_mode]]
  event <- d[[paste0(cell$setup$outcome, "_event")]] == 1 & in_group
  c(off = sum(event & d$treated == 0), on = sum(event & d$treated == 1))
}

# helper to print rows of hazard ratios, rounded
print_hrs <- function(rows) {
  out <- do.call(rbind, rows)
  out[c("HR", "lower", "upper", "p")] <- signif(out[c("HR", "lower", "upper", "p")], 3)
  print(out, row.names = FALSE)
}

# helper to print a discrete fit per group: the hazard ratio off treatment (the group's main effect)
# and on treatment (main effect + treated + interaction), both against normal_risk patients off
# treatment, with the outcome events each rests on
report_groups <- function(cell) {
  fit <- cell$fits$discrete
  in_group <- function(group) cell$intervals$discrete$risk == group
  rows <- lapply(event_levels, function(group) {
    off <- reference
    on <- combine(fit, c(treated = 1))
    if (group != "normal_risk") {
      main <- paste0("risk", group)
      off <- combine(fit, setNames(1, main))
      on <- combine(fit, setNames(c(1, 1, 1), c(main, "treated", paste0(main, ":treated"))))
    }
    data.frame(group = group, treatment = c("off", "on"),
               events = count_events(cell, "discrete", in_group(group)), rbind(off, on))
  })
  cat("\n  per group, against normal_risk patients off treatment\n")
  cat("  off: the group's main effect. on: main effect + treated + interaction\n")
  print_hrs(rows)
}

# helper to print a score fit: the score's hazard ratio per 0.1 off treatment (risk) and on
# treatment (risk + risk:treated), then the hazard ratios at the median score of the normal_risk and
# of the high_risk patients, against a patient at the normal_risk median off treatment. with the
# score entering as r = (score - 0.5) / 0.1 and r_ref the normal_risk median's, these are
# (r - r_ref) * risk off treatment and (r - r_ref) * risk + treated + r * risk:treated on treatment
report_score <- function(cell) {
  fit <- cell$fits$score
  slopes <- rbind(combine(fit, c(risk = 1)), combine(fit, c(risk = 1, "risk:treated" = 1)))
  cat("\n  the score's hazard ratio per 0.1, off treatment (risk) and on treatment (risk + risk:treated)\n")
  print(data.frame(treatment = c("off", "on"), signif(slopes, 3)), row.names = FALSE)

  score_cohort <- cell$cohorts$score
  medians <- sapply(c("normal_risk", "high_risk"), function(group)
    median(score_cohort$risk_score[score_cohort$risk_discrete == group]))
  r <- (medians - score_centre) / score_scale
  rows <- lapply(names(r), function(group) {
    off <- if (group == "normal_risk") reference else combine(fit, c(risk = r[[group]] - r[[1]]))
    on <- combine(fit, c(risk = r[[group]] - r[[1]], treated = 1, "risk:treated" = r[[group]]))
    data.frame(group = group, score = round(medians[[group]], 3), treatment = c("off", "on"),
               events = count_events(cell, "score", cell$intervals$score$risk_discrete == group),
               rbind(off, on))
  })
  cat("\n  at the median score of each group, against a patient at the normal_risk median off treatment\n")
  cat("  off: the score's main effect. on: main effect + treated + interaction\n")
  print_hrs(rows)
}

# helper to print a refit: its formula, then per encoding its size and its event and treatment
# terms, then the discrete fit per group and the score fit per 0.1 of score and per group
report_refit <- function(cell, title) {
  heading(sprintf("%s: %s", title, setup_label(cell$setup)))
  cat(deparse1(formula(cell$fits$discrete)), "\n")
  for (risk_mode in c("discrete", "score")) {
    cat("\n"); report_size(cell, risk_mode)
    print(hr_table(cell$fits[[risk_mode]]))
    if (risk_mode == "discrete") report_groups(cell) else report_score(cell)
  }
}

####################################################################################################

##### the stored OS fits, reproduced
####################################################################################################

# the original setup on OS is the stored OS fits' own. the store is read only to check the refits
os_cell <- fit_setup(original)
fit_store <- readRDS(file.path(out_dir, "civic_fit_store.rds"))
for (risk_mode in names(os_cell$fits))
  stopifnot(isTRUE(all.equal(coef(os_cell$fits[[risk_mode]]),
                             coef(fit_store[[paste0("1535__", risk_mode, "__OS")]]))))
rm(fit_store)

# the full summary of each fit, whose n counts intervals, so each is followed by the fit's size
heading(sprintf("The stored OS fits, reproduced: %s", setup_label(original)))
cat(deparse1(formula(os_cell$fits$discrete)), "\n")
cat("  both refits match the stored fits\n")
for (risk_mode in c("discrete", "score")) {
  heading(sprintf("%s fit, full summary", c(discrete = "Discrete", score = "Score")[[risk_mode]]))
  print(summary(os_cell$fits[[risk_mode]]))
  report_size(os_cell, risk_mode)
}

heading("Discrete fit, per group")
report_groups(os_cell)
heading("Score fit, per 0.1 of score and at the median score of each group")
report_score(os_cell)

####################################################################################################

##### refits on OS, one changed setting each
####################################################################################################

changes <- list("treatment" = list(treatment = "any CDK4/6 inhibitor"),
                "cohort" = list(cohort = "HR+/HER2-"),
                "genomic event" = list(event = rb1_deletion))
for (changed in names(changes))
  report_refit(fit_setup(modifyList(original, changes[[changed]])),
               sprintf("Refit with the %s changed", changed))

####################################################################################################

##### every deletion as the genomic event, on OS, in the score encoding
####################################################################################################

deletion_cells <- lapply(setNames(nm = deletions), function(deletion)
  fit_setup(modifyList(original, list(event = deletion)), "score", may_fail = TRUE))
passed <- Filter(function(cell) cell$gate$overall_passed, deletion_cells)
failed <- Filter(function(cell) !cell$gate$overall_passed, deletion_cells)

heading(sprintf("Every deletion as the genomic event: %s, treated with %s, OS, score fit",
                original$cohort, original$treatment))
cat(sprintf("  %d deletions, %d of which pass the feasibility gate and are fitted\n",
            length(deletion_cells), length(passed)))

# the risk score x treatment interaction of each, its coefficient being the log hazard ratio per 0.1
# of score, largest first. * marks the RB1 deletion
interactions <- data.frame(
  event = names(passed),
  ref = ifelse(names(passed) == rb1_deletion, "*", ""),
  coef = sapply(passed, function(cell) coef(cell$fits$score)[["risk:treated"]]),
  p = sapply(passed, function(cell) summary(cell$fits$score)$coefficients["risk:treated", "Pr(>|z|)"]))
interactions <- interactions[order(-interactions$coef), ]
interactions[c("coef", "p")] <- signif(interactions[c("coef", "p")], 3)
cat("\n  risk:treated, largest coefficient first\n")
print(interactions, row.names = FALSE)

# the deletions that were not fitted, with what they failed the gate on
cat("\n  not fitted, having failed the gate\n")
print(data.frame(event = names(failed),
                 failed_on = sapply(failed, function(cell)
                   gsub("insufficient_", "", cell$gate$overall_fail_reason, fixed = TRUE))),
      row.names = FALSE)
cat("\n")

####################################################################################################

##### the original setup on PFS
####################################################################################################

report_refit(fit_setup(modifyList(original, list(outcome = "PFS"))), "Refit on PFS")
cat("\n")

####################################################################################################

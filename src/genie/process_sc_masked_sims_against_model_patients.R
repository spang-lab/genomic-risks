# this script derives risk scores for subclonally-masked GENIE samples (the "focal" patients)
# against the MSK-CHORD model cohort (the "reference" pool), event by event, per cancer type
# 
# the scoring works generally as in the main analysis, with one important difference: in 
# src/process_main_simulations.R, to score an event, we pool all patients negative for that
# event, then consider one "focal" patient at a time from the pool and score them against
# the remaining "reference". On the contrary, here, the "reference" is always the full pool of main 
# analysis patients negative for that event and the "focal" patients from GENIE are scored
# against that reference but never contribute to it. 
#
# this also slightly changes the way the score is calculated - while for the main analysis we
# just have to sort all accumulation times once and then check the ranks per individual patient,
# here we sort only the reference pool accumulation times, without any focal patient,
# then get each focal trajectory's rank in that pool (without adding to the pool)
# then re-group them by patient to arrive at the scores. since the reference pool is fixed
# and focal patients don't contribute to it, focal patients' scores do not sum to K/2 anymore.
# formally, this scoring corresponds to a two-sample Mann-Whitney U statistic with one sample held
# fixed, normalised by the number of trajectory pairs.
#
# output, written per cancer type to results/misc/genie/risks/:
# <type>_sc_masked_event_risks.csv   patients x events, P(focal earlier than reference pool)

##### set up environment
####################################################################################################

# clear env
rm(list = ls())

# load packages
library(data.table)

# source helper functions
source("src/helpers.R")

# set base directory holding the per-cancer-type subdirectories
base_dir <- "results"

# set relative file paths of the reference (model cohort) inputs inside each subdirectory
ref_events_relpath <- "training/events.csv"
ref_sims_relpath <- "simulation/simulations.csv.gz"

# set the directories holding the focal (masked GENIE) inputs
focal_events_dir <- "results/misc/genie/events"
focal_sims_dir <- "results/misc/genie/simulations"

# set the output directory
out_dir <- "results/misc/genie/risks"

####################################################################################################

##### input checks
####################################################################################################

if (!(is.character(base_dir) && length(base_dir) == 1 && !is.na(base_dir) && nzchar(trimws(base_dir)))) {stop("base_dir must be a single, non-empty character string.")}
if (!dir.exists(base_dir)) {stop(sprintf("base_dir does not point to an existing directory: %s", base_dir))}
if (!dir.exists(focal_events_dir)) {stop(sprintf("focal events directory not found: %s - run src/genie/compile_events.R first", focal_events_dir))}
if (!dir.exists(focal_sims_dir)) {stop(sprintf("focal simulations directory not found: %s - run src/genie/sc_masked_simulations.py first", focal_sims_dir))}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

####################################################################################################

##### score each cancer type
####################################################################################################

# list subdirs
subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)

# iterate over subdirs
for (sd in subdirs) {

  # get subdir label
  dir_type <- basename(sd)

  # build the reference (model cohort) paths
  ref_events_path <- file.path(sd, ref_events_relpath)
  ref_sims_path <- file.path(sd, ref_sims_relpath)

  # build the focal (masked GENIE) paths
  focal_events_path <- file.path(focal_events_dir, paste0(dir_type, "_events_sc_masked.csv"))
  focal_sims_path <- file.path(focal_sims_dir, paste0(dir_type, "_sc_masked_sims.csv.gz"))

  # skip subdirs that are not a cancer type of the main analysis. checked before anything is
  # reported, so that results/misc and any other non-cancer-type subdir passes silently
  if (!file.exists(ref_events_path) || !file.exists(ref_sims_path)) next

  # report status
  cat(paste0("Scoring sc-masked GENIE samples against the model cohort for subdir ", dir_type, "...\n"))

  # a cancer type with a reference but no focal inputs is a possible gap:
  if (!file.exists(focal_events_path) || !file.exists(focal_sims_path)) {
    cat(paste0("Focal (sc-masked GENIE) states/simulations not found, skipping\n"))
    next
  }

  # load observed states for both cohorts
  ref_events <- read.csv(ref_events_path, check.names = FALSE, row.names = 1)
  focal_events <- read.csv(focal_events_path, check.names = FALSE, row.names = 1)
  ref_events <- ref_events[, !colnames(ref_events) %in% "training_include", drop = FALSE]
  focal_events <- focal_events[, !colnames(focal_events) %in% "training_include", drop = FALSE]

  # load both sets of simulations 
  ref_loaded <- load_sims(ref_sims_path, ref_events)
  ref_sims <- ref_loaded$sims
  ref_meta <- ref_loaded$sim_meta
  rm(ref_loaded); invisible(gc(verbose = FALSE))

  focal_loaded <- load_sims(focal_sims_path, focal_events)
  focal_sims <- focal_loaded$sims
  focal_meta <- focal_loaded$sim_meta
  rm(focal_loaded); invisible(gc(verbose = FALSE))

  # both cohorts must be on the same event set in the same order
  # load_sims() has already verified sims against states for each cohort, so this is the one verification still needed:
  if (!identical(names(ref_sims), names(focal_sims))) {
    stop(sprintf("[%s] reference and focal simulations do not carry the same events in the same order", dir_type))
  }

  # the score divides by each patient's trajectory count, so verify up front that every focal patient contributed the same number
  n_per_focal <- table(focal_meta$state_id)
  if (length(unique(as.integer(n_per_focal))) != 1L) {
    stop(sprintf(
      paste0("Focal patients contribute different numbers of trajectories in '%s' (between %d and %d).\n",
             "  The scoring assumes one equally sized set of trajectories per patient."),
      dir_type, min(n_per_focal), max(n_per_focal)
    ))
  }

  # get the number of trajectories per patient directly from the above guard
  ns <- as.numeric(n_per_focal[[1]])

  # the focal patients are the ones being scored; the events are the model's own base events
  patient_ids <- rownames(focal_events)
  ref_ids <- rownames(ref_events)
  query_events <- colnames(focal_events)

  # initialise the output frame
  event_risks <- data.frame(matrix(nrow = length(patient_ids), ncol = length(query_events)))
  rownames(event_risks) <- patient_ids; colnames(event_risks) <- query_events

  # iterate over events
  for (qm in query_events) {

    # parse the - possibly composite - event and list its constituent atomic events
    parsed_event <- parse_conditional(qm)
    atoms <- collect_atoms(parsed_event)

    # skip the event unless all constituents were simulated in both cohorts
    if (!all(atoms %in% names(ref_sims)) || !all(atoms %in% names(focal_sims))) {
      warning(paste0("At least one constituent event not found in simulations of ", dir_type, ": ", qm, ". Skipping."))
      event_risks <- event_risks[, names(event_risks) != qm, drop = FALSE]
      next
    }

    # get the reference pool: model-cohort patients negative for this event at observation
    ref_mats <- as.numeric(eval_event_condition(parsed_event, ref_sims))

    # presence at observation: a positive patient carries accumulation time 0 in every one of its
    # trajectories, so their maximum is 0, while a negative patient has not a single 0
    ref_max <- tapply(ref_mats, ref_meta$state_id, FUN = max)
    neg_ref_ids <- ref_ids[which(ref_max[ref_ids] != 0)]
    K_ref <- length(neg_ref_ids)

    # require at least 2 reference-negative patients, as in the main analysis
    if (K_ref < 2L) {
      warning(paste0("fewer than 2 reference-negative patients for event: ", qm, " in ", dir_type, ". Skipping."))
      event_risks <- event_risks[, names(event_risks) != qm, drop = FALSE]
      next
    }

    # pool their trajectories and sort once to make the constant reference pool
    ref_sorted <- sort(ref_mats[ref_meta$state_id %in% neg_ref_ids])
    N_ref <- as.numeric(length(ref_sorted))

    # get accumulation times per trajectory for all focal patients
    focal_mats <- as.numeric(eval_event_condition(parsed_event, focal_sims))

    # get focal patients negative at observation (the ones that actually get scored)
    focal_max <- tapply(focal_mats, focal_meta$state_id, FUN = max)
    neg_focal_ids <- patient_ids[which(focal_max[patient_ids] != 0)]

    # score every focal trajectory against the fixed reference pool:
    # contribution = (#ref > t) + 0.5 * (#ref == t), from two binary searches into the sorted pool:

    # first we count for each focal trajectory the number of reference trajectories with shorter/equal acc times (patient losses and draws)
    n_le <- findInterval(focal_mats, ref_sorted)

    # then we count for each focal trajectory the number of reference trajectories with strictly shorter acc times (patient losses)
    n_lt <- findInterval(focal_mats, ref_sorted, left.open = TRUE)

    # now we subtract losses and draws from total number of reference trajectories to get wins
    n_win <- N_ref - n_le

    # we subtract losses from losses and draws to get number of draws
    n_draw <- n_le - n_lt

    # we add 0.5 for each draw to the wins
    contrib <- n_win + 0.5 * n_draw

    # now sum over trajectories for each patients (total wins for all trajectories)
    sum_contrib <- tapply(contrib, focal_meta$state_id, FUN = sum)

    # get per-patient scores by dividing wins by total number of comparisons. every patient
    # contributes ns trajectories, verified once by the guard above, so the per-patient comparison
    # count is the constant ns (focal patient trajectory count) * N_ref (reference pool trajectory count)
    scores <- sum_contrib / (ns * N_ref)

    # extend to all focal patients, leaving those positive at observation as NA
    all_frac_values <- setNames(rep(NA_real_, length(patient_ids)), patient_ids)
    all_frac_values[neg_focal_ids] <- scores[neg_focal_ids]
    event_risks[, qm] <- all_frac_values

  }

  # release the simulations before moving on to the next, possibly larger, cancer type
  rm(ref_sims, focal_sims, ref_meta, focal_meta); invisible(gc(verbose = FALSE))

  # write to files, without the events dropped during scoring
  write.csv(event_risks,
            file.path(out_dir, paste0(dir_type, "_sc_masked_event_risks.csv")),
            row.names = TRUE, quote = FALSE)

  cat(paste0("Success: scored ", ncol(event_risks), " events for ", nrow(event_risks), " masked GENIE patients ",
             "against ", length(ref_ids), " model-cohort patients.\n"))

}

####################################################################################################

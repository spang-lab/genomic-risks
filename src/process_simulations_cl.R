# this script scores the simulations of a single bootstrap replicate and writes the resulting
# patient x event risk score matrix
#
# every event of the model is scored, exactly as src/process_main_simulations.R does for the base
# events of the main analysis.
#
# it is a thin command line wrapper: the scoring itself lives in src/helpers.R, which is also used
# by src/process_main_simulations.R, so the two cannot drift apart. it is not intended to be called by
# hand but started by src/bootstrap_simulate.py, which simulates a replicate, hands the simulations
# over as a feather file and deletes them afterwards
#
# usage (from the repository root, as the source() path below is relative):
#   Rscript src/process_simulations_cl.R <sims.feather> <events.csv> <out.csv> <dir_type>

##### set up environment
####################################################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
})

# fail loudly if helper script is missing
if (!file.exists("src/helpers.R")) {
  stop("src/helpers.R not found - are you running from the repo root?")
}

# source it
source("src/helpers.R")

# check args
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop(paste0("expected 4 arguments (sims, events, out, dir_type), got ", length(args)))
}

# get them
sims_path <- args[[1]]
events_path <- args[[2]]
out_path <- args[[3]]
dir_type <- args[[4]]

# check paths
if (!file.exists(sims_path)) stop(sprintf("simulation file does not exist: %s", sims_path))
if (!file.exists(events_path)) stop(sprintf("events file does not exist: %s", events_path))

####################################################################################################

##### load, score and write
####################################################################################################

# get states, drop metadata col
events <- read.csv(events_path, check.names = FALSE, row.names = 1)
events <- events[, !colnames(events) %in% "training_include", drop = FALSE]
patient_ids <- rownames(events)

# load the corresponding simulations
loaded <- load_sims(sims_path, events, format = "feather")
sims <- loaded$sims
sim_meta <- loaded$sim_meta
rm(loaded)
invisible(gc(verbose = FALSE))

# score every event of the model. events.csv, the replicate's theta and the simulated columns all
# carry the same events in the same order - bootstrap_simulate.py hard-errors if they ever diverge
# and load_sims() checks it again - so this is the model's own event set
query_events <- colnames(events)

event_risks <- score_event_risks(sims = sims,
                                sim_meta = sim_meta,
                                patient_ids = patient_ids,
                                query_events = query_events,
                                dir_label = dir_type)

# write resulting patient x event matrix
write.csv(event_risks, out_path, row.names = TRUE, quote = FALSE)

# report
cat(sprintf("scored %d events for %d patients, wrote %s\n",
            ncol(event_risks), nrow(event_risks), out_path))

####################################################################################################

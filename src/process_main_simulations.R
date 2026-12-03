# this script processes the forward simulations of all cancer types into patient-specific risk
# scores, comparing the event accumulation times of patient x with all other patients observed
# without the event (the "negative set"). the score is P(patient earlier than negative set):
# fraction of (comparison patient trajectory, focal patient trajectory) pairs where the focal
# patient's event accumulation time is shorter. values near 1 indicate earlier acquisition (high risk);
# values near 0 indicate later acquisition (low risk). patients already positive for a event at
# observation have no accumulation time for it and are scored NA
#
# two sets of events are scored per cancer type, in separate runs over the same simulations:
# the atomic events the cancer type's oMHN was trained on, and the CIViC events that apply to it.
#
# outputs, written per cancer type to its simulation/ subdirectory, both matrices of
# patients x events holding P(patient earlier than negative set):
# 1. base_event_risks.csv  for the atomic events
# 2. civic_event_risks.csv for the CIViC events

##### set up environment
####################################################################################################

rm(list = ls())

# load packages
library(data.table)

# source helper functions
source("src/helpers.R")

# read parsed CIViC evidence items
civic <- read.csv("data/prepped/civic_annotated.csv")

# set base directory in which to look for the applicable subdirectory
base_dir <- "results"

# set relative file paths expected inside each subdirectory
events_relpath <- "training/events.csv"
sims_relpath <- "simulation/simulations.csv.gz"

# set relative output directory and filenames written inside each subdirectory
out_reldir <- "simulation"
base_out_filename <- "base_event_risks.csv"
civic_out_filename <- "civic_event_risks.csv"

# define cancer type mapping
cancer_type_map <- list(bowel = c("Colorectal Cancer", "all"),
                        breast = c("Breast Cancer", "all"),
                        lung = c("Non-Small Cell Lung Cancer", "all"),
                        pancreas = c("Pancreatic Cancer", "all"),
                        prostate = c("Prostate Cancer", "all"))

####################################################################################################

##### load files, do input checks, prep data
####################################################################################################

# check input paths
if (!(is.character(base_dir) && length(base_dir) == 1 && !is.na(base_dir) && nzchar(trimws(base_dir)))) {stop("base_dir must be a single, non-empty character string.")}
if (!dir.exists(base_dir)) {stop(sprintf("base_dir does not point to an existing directory: %s", base_dir))}

# list subdirs
subdirs <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)

# iterate over subdirs
for (sd in subdirs) {

  # get subdir label
  dir_type <- basename(sd)

  # report status
  cat(paste0("Processing simulations for subdir ", dir_type, "...\n"))

  # make paths for event df and raw simulations
  events_path <- file.path(sd, events_relpath)
  sims_path <- file.path(sd, sims_relpath)

  # skip subdir if not both were found
  if (!file.exists(events_path) || !file.exists(sims_path)) {
    cat(paste0("Necessary files not found, skipping\n"))
    next
  }

  # load events df
  events <- read.csv(events_path, check.names = FALSE, row.names = 1)
  events <- events[, !colnames(events) %in% "training_include", drop = FALSE]

  # load raw simulations, split into numeric and metadata
  loaded <- load_sims(sims_path, events)
  sims <- loaded$sims
  sim_meta <- loaded$sim_meta
  rm(loaded)

  # get row/colnames
  patient_ids <- rownames(events)
  base_events <- colnames(events)

  # get which events to score for civic: those applying to the subdir's cancer type
  query_types <- cancer_type_map[[dir_type]]
  civic_events <- sort(unique(civic[which(civic$CANCER_TYPE %in% query_types), "mhn_events"]))

  # score all atomic base events
  base_risks <- score_event_risks(sims = sims,
                                  sim_meta = sim_meta,
                                  patient_ids = patient_ids,
                                  query_events = base_events,
                                  dir_label = paste0(dir_type, ", base events"))

  # score all (composite) events relevant for civic
  civic_risks <- score_event_risks(sims = sims,
                                   sim_meta = sim_meta,
                                   patient_ids = patient_ids,
                                   query_events = civic_events,
                                   dir_label = paste0(dir_type, ", CIViC events"))

  # write to files without events dropped during scoring (e.g. those absent from this cancer type's oMHN)
  write.csv(base_risks, file.path(sd, out_reldir, base_out_filename), row.names = TRUE, quote = FALSE)
  write.csv(civic_risks, file.path(sd, out_reldir, civic_out_filename), row.names = TRUE, quote = FALSE)

  cat(paste0("Success.\n"))

}

####################################################################################################

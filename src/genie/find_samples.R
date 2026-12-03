# this script identifies samples in AACR GENIE data suitable for downstream analysis
# with the following criteria: 

# 1. samples from MSK-CHORD patients that are not themselves released with MSK-CHORD. the patient
# must be represented in MSK-CHORD with a single primary tumor sample, and that sample must also 
# be released with AACR GENIE (to retrieve a reference age). these samples apply to the analysis 
# where risk scores derived for original MSK-CHORD primary tumor samples are compared to actual 
# event gains in later-reported, AACR-GENIE-exclusive resamples from the same patient. 
# 2. samples from patients treated at MSK but not included in the MSK-CHORD release with any sample.
# must be primary tumor samples of one of the 5 coarse cancer types included in MSK-CHORD, analysed
# on MSK-IMPACT341 panel or subsequent versions. if multiple such samples exist for a patient,
# we additionally require all samples to have a valid reported age that does not tie so that only
# the sample with the youngest patient age at report can be chosen as representative. 

# the script writes to file one metadata table for each of the two identified subsets

##### set up env
####################################################################################################

# clear wd
rm(list=ls())

# load CHORD patient and sample metadata
patients <- read.delim("data/chord/data_clinical_patient.txt", skip = 4)
rownames(patients) <- patients$PATIENT_ID
samples <- read.delim("data/chord/data_clinical_sample.txt", skip = 4)
rownames(samples) <- samples$SAMPLE_ID

# load surgery/sampling timelines
surgeries <- read.delim("data/chord/data_timeline_specimen_surgery.txt", sep = "\t", fileEncoding = "ISO-8859-1")

# load diagnosis timelines
diagnosis <- read.delim("data/chord/data_timeline_diagnosis.txt", sep = "\t", fileEncoding = "ISO-8859-1")

# load GENIE patient and sample metadata
patients_genie <- read.delim("data/genie/data_clinical_patient.txt", skip = 4)
samples_genie <- read.delim("data/genie/data_clinical_sample.txt", skip = 4)

#' Recode GENIE's AGE_AT_SEQ_REPORT_DAYS to integer days
#'
#' GENIE reports the age as text, because ages outside 18-89 are censored (">32485", "<6570") and
#' unavailable ones are flagged ("Unknown", "withheld"). None of these can be placed on a day scale,
#' so every non-integer entry is recoded to `NA` explicitly, with a message. Such samples are
#' excluded from any age comparison downstream.
#'
#' @param x Vector of ages as reported.
#'
#' @return Integer vector of ages in days.
recode_age_days <- function(x) {
  x <- trimws(as.character(x))
  censored <- !is.na(x) & !grepl("^[0-9]+$", x)
  if (any(censored)) {
    message("recoding ", sum(censored), "/", length(x),
            " censored or unavailable AGE_AT_SEQ_REPORT_DAYS values to NA: ",
            paste(sort(unique(x[censored])), collapse = ", "))
  }
  x[censored] <- NA_character_
  as.integer(x)
}

####################################################################################################


##### find non-CHORD samples whose patients are represented in CHORD by a single PT
####################################################################################################

# remove GENIE prefix
patients_genie$PATIENT_ID <- sub("^GENIE-MSK-", "", patients_genie$PATIENT_ID)
samples_genie$PATIENT_ID <- sub("^GENIE-MSK-", "", samples_genie$PATIENT_ID)
samples_genie$SAMPLE_ID <- sub("^GENIE-MSK-", "", samples_genie$SAMPLE_ID)

# get CHORD patients represented by a single primary tumour sample
single_sample_ids <- names(which(table(samples$PATIENT_ID) == 1))
single_primary_ids <- single_sample_ids[samples$SAMPLE_TYPE[match(single_sample_ids, samples$PATIENT_ID)] == "Primary"]
patients <- patients[patients$PATIENT_ID %in% single_primary_ids, ]
samples <- samples[samples$PATIENT_ID %in% single_primary_ids, ]

# get pat/sample metadata from these patients in GENIE
patients_genie <- patients_genie[patients_genie$PATIENT_ID %in% patients$PATIENT_ID, ]
samples_genie <- samples_genie[samples_genie$PATIENT_ID %in% patients$PATIENT_ID, ]

# find which patients aren't recorded in GENIE
pats_missing_from_genie <- setdiff(patients$PATIENT_ID, patients_genie$PATIENT_ID) # 3/15788

# split genie samples into those shared with CHORD and those exclusive to GENIE
samples_genie_shared <- samples_genie[samples_genie$SAMPLE_ID %in% samples$SAMPLE_ID, ]
samples_genie_exclusive <- samples_genie[!samples_genie$SAMPLE_ID %in% samples$SAMPLE_ID, ]

# drop patients whose CHORD sample is not in GENIE (can't retrieve a reference age for them)
patients_with_shared <- samples$PATIENT_ID[samples$SAMPLE_ID %in% samples_genie_shared$SAMPLE_ID]
patients_without_shared <- setdiff(samples$PATIENT_ID, patients_with_shared)
patients <- patients[patients$PATIENT_ID %in% patients_with_shared, ]
samples <- samples[samples$PATIENT_ID %in% patients_with_shared, ]
samples_genie_shared <- samples_genie_shared[samples_genie_shared$PATIENT_ID %in% patients_with_shared, ]
samples_genie_exclusive <- samples_genie_exclusive[samples_genie_exclusive$PATIENT_ID %in% patients_with_shared, ]

# check GENIE-exclusive sample type distribution
sort(table(samples_genie_exclusive$SAMPLE_TYPE))

# compute years between CHORD sequencing and GENIE-exclusive sequencing
samples_genie_shared$AGE_AT_SEQ_REPORT_DAYS <- recode_age_days(samples_genie_shared$AGE_AT_SEQ_REPORT_DAYS)
samples_genie_exclusive$AGE_AT_SEQ_REPORT_DAYS <- recode_age_days(samples_genie_exclusive$AGE_AT_SEQ_REPORT_DAYS)
samples_genie_exclusive$days_since_chord <- NA_real_
samples_genie_exclusive$CHORD_CANCER_TYPE <- NA_character_
for (i in seq_len(nrow(samples_genie_exclusive))) {
  excl <- samples_genie_exclusive[i, ]
  chord_sample_id <- samples$SAMPLE_ID[samples$PATIENT_ID == excl$PATIENT_ID]
  age_s <- samples_genie_shared$AGE_AT_SEQ_REPORT_DAYS[samples_genie_shared$SAMPLE_ID == chord_sample_id]
  age_e <- excl$AGE_AT_SEQ_REPORT_DAYS

  samples_genie_exclusive$CHORD_CANCER_TYPE[i] <- samples$CANCER_TYPE[samples$SAMPLE_ID == chord_sample_id]

  if (!is.na(age_e) && !is.na(age_s)) {
    samples_genie_exclusive$days_since_chord[i] <- age_e - age_s
  }
}

# check assay ID distribution
sort(table(samples_genie_exclusive$SEQ_ASSAY_ID))

# exclude samples not assayed with standard IMPACT
samples_genie_exclusive <- samples_genie_exclusive[which(grepl("MSK-IMPACT", samples_genie_exclusive$SEQ_ASSAY_ID)), ]
samples_genie_exclusive <- samples_genie_exclusive[which(!grepl("HEME", samples_genie_exclusive$SEQ_ASSAY_ID)), ]

# check GENIE-exclusive sample type distribution
sort(table(samples_genie_exclusive$SAMPLE_TYPE))

# sort by patient ID
samples_genie_exclusive <- samples_genie_exclusive[order(samples_genie_exclusive$PATIENT_ID), ]

# write df of sutiable samples with metadata and time lag annotation to file
write.csv(samples_genie_exclusive, file = "data/prepped/genie/matched_samples_metadata.csv", row.names = FALSE)

####################################################################################################


##### find GENIE-exclusive MSK cases with PTs and matching cancer types
####################################################################################################

# define the relevant cancer types
rel_types <- sort(unique(samples$CANCER_TYPE))

# reload full CHORD/GENIE tables (the section 1 versions are filtered subsets)
patients_full <- read.delim("data/chord/data_clinical_patient.txt", skip = 4)
patients_genie_full <- read.delim("data/genie/data_clinical_patient.txt", skip = 4)
samples_genie_full <- read.delim("data/genie/data_clinical_sample.txt", skip = 4)
patients_genie_full$PATIENT_ID <- sub("^GENIE-MSK-", "", patients_genie_full$PATIENT_ID)
samples_genie_full$PATIENT_ID <- sub("^GENIE-MSK-", "", samples_genie_full$PATIENT_ID)
samples_genie_full$SAMPLE_ID <- sub("^GENIE-MSK-", "", samples_genie_full$SAMPLE_ID)

# drop GENIE patients that appear in CHORD
n_before <- nrow(patients_genie_full)
patients_unmatched <- patients_genie_full[!patients_genie_full$PATIENT_ID %in% patients_full$PATIENT_ID, ]
cat("Filtered out", n_before - nrow(patients_unmatched), "GENIE patients also present in CHORD\n")

# restrict to MSK
patients_unmatched <- patients_unmatched[patients_unmatched$CENTER == "MSK", ]

# get their samples
samples_unmatched <- samples_genie_full[samples_genie_full$PATIENT_ID %in% patients_unmatched$PATIENT_ID, ]

# restrict to MSK-IMPACT (excluding HEME), relevant cancer types, and primary tumours
samples_unmatched <- samples_unmatched[grepl("MSK-IMPACT", samples_unmatched$SEQ_ASSAY_ID), ]
samples_unmatched <- samples_unmatched[!grepl("HEME", samples_unmatched$SEQ_ASSAY_ID), ]
samples_unmatched <- samples_unmatched[samples_unmatched$CANCER_TYPE %in% rel_types, ]
samples_unmatched <- samples_unmatched[samples_unmatched$SAMPLE_TYPE == "Primary", ]

# coerce age for comparison
samples_unmatched$AGE_AT_SEQ_REPORT_DAYS <- recode_age_days(samples_unmatched$AGE_AT_SEQ_REPORT_DAYS)

# per patient: if >1 sample, take the youngest by AGE_AT_SEQ_REPORT_DAYS as the representative,
# but only where that sample is unequivocal. a patient is dropped entirely if any of its ages is
# NA (censored/unavailable, see recode_age_days) or if several samples tie on the youngest age,
# because in either case the representative cannot be identified
samples_unmatched <- do.call(rbind, lapply(
  split(samples_unmatched, samples_unmatched$PATIENT_ID),
  function(df) {
    if (nrow(df) == 1) return(df)
    ages <- df$AGE_AT_SEQ_REPORT_DAYS
    if (any(is.na(ages))) return(df[0, ])
    if (sum(ages == min(ages)) > 1) return(df[0, ])
    df[which.min(ages), ]
  }
))

# sort by patient ID
samples_unmatched <- samples_unmatched[order(samples_unmatched$PATIENT_ID), ]

# write df of unmatched samples with metadata to file
write.csv(samples_unmatched, file = "data/prepped/genie/unmatched_samples_metadata.csv", row.names = FALSE)

####################################################################################################
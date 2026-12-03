# this script takes the original treatment annotations from MSK-CHORD and reformats them
# into matrices of patient x agent (first/last dates, total pre-/post-day-0 days, first start strictly after day 0)
# also a per-sample treatment metadata table is created

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load parsing helpers
source("src/helpers.R")

# load patient and sample metadata
patients <- read.delim("data/chord/data_clinical_patient.txt", comment.char = "#")
samples <- read.delim("data/chord/data_clinical_sample.txt", comment.char = "#")

# load treatment timelines
treatments <- read.delim("data/chord/data_timeline_treatment.txt", sep = "\t", fileEncoding = "ISO-8859-1")

# validate type and interval coherence in treatment data
stopifnot(
  "treatments$START_DATE must be numeric" = is.numeric(treatments$START_DATE),
  "treatments$STOP_DATE must be numeric" = is.numeric(treatments$STOP_DATE),
  "treatments contains rows with STOP_DATE < START_DATE (or NA in either column)" =
    all(treatments$STOP_DATE >= treatments$START_DATE)
)

# load surgery/sampling timelines
surgeries <- read.delim("data/chord/data_timeline_specimen_surgery.txt", sep = "\t", fileEncoding = "ISO-8859-1")

# load diagnosis timelines
diagnosis <- read.delim("data/chord/data_timeline_diagnosis.txt", sep = "\t", fileEncoding = "ISO-8859-1")

####################################################################################################


##### make matrices of patient x agent (start/stop dates and pre-/post-day-0 day totals)
####################################################################################################

# de-combine some treatment labels
treatments <- expand_combination_treatment(treatments, "CEDAZURIDINE-DECITABINE")
treatments <- expand_combination_treatment(treatments, "CYTARABINE LIPOSOMAL-DAUNORUBICIN LIPOSOMAL")
treatments <- expand_combination_treatment(treatments, "DARATUMUMAB-HYALURONIDASE")
treatments <- expand_combination_treatment(treatments, "HYALURONIDASE-RITUXIMAB")
treatments <- expand_combination_treatment(treatments, "HYALURONIDASE-TRASTUZUMAB")
treatments <- expand_combination_treatment(treatments, "HYALURONIDASE/PERTUZUMAB/TRASTUZUMAB", sep = "/")
treatments <- expand_combination_treatment(treatments, "LETROZOLE-RIBOCICLIB")

# recode some treatment labels - these are mostly formulation or topical variants
treatments$AGENT[which(treatments$AGENT %in% c("ABT-888 (VELIPARIB)"))] <- "VELIPARIB" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("ADO-TRASTUZUMAB EMTANSINE"))] <- "TRASTUZUMAB EMTANSINE" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("AFLIBERCEPT OPHTHALMIC"))] <- "AFLIBERCEPT"
treatments$AGENT[which(treatments$AGENT %in% c("BEXAROTENE TOPICAL"))] <- "BEXAROTENE"
treatments$AGENT[which(treatments$AGENT %in% c("CYTARABINE LIPOSOMAL"))] <- "CYTARABINE" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("DAUNORUBICIN LIPOSOMAL"))] <- "DAUNORUBICIN" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("DOXORUBICIN LIPOSOMAL"))] <- "DOXORUBICIN" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("ETOPOSIDE PHOSPHATE"))] <- "ETOPOSIDE" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("FAM-TRASTUZUMAB DERUXTECAN"))] <- "TRASTUZUMAB DERUXTECAN" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("FLUOROURACIL TOPICAL"))] <- "FLUOROURACIL" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("IRINOTECAN LIPOSOMAL"))] <- "IRINOTECAN" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("MITOMYCIN OPHTHALMIC"))] <- "MITOMYCIN" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("PACLITAXEL PROTEIN-BOUND"))] <- "PACLITAXEL" # as used in CIViC
treatments$AGENT[which(treatments$AGENT %in% c("RADIUM RA-223 CHLORIDE", "RADIUM RA-223 DICHLORIDE"))] <- "RADIUM-223"
treatments$AGENT[which(treatments$AGENT %in% c("SIROLIMUS TOPICAL"))] <- "SIROLIMUS" # as used in CIViC

# re-get all unique agents after recoding
agents <- sort(unique(treatments$AGENT))

# get per-patient availability of any treatment annos
all_patient_ids <- patients$PATIENT_ID
treatment_patient_ids <- sort(unique(treatments$PATIENT_ID))
patient_missing_treatment_ids <- setdiff(all_patient_ids, treatment_patient_ids) # 3475/24950 do not have a single treatment annotation

# split treatment timelines into a list, one element per patient
tt_list <- split(treatments, treatments$PATIENT_ID)

# make matrix of patients x agents with earliest start dates if ever given
starts_list <- lapply(tt_list, function(df) {
v <- rep(NA_integer_, length(agents)); names(v) <- agents
m <- tapply(df$START_DATE, df$AGENT, min)
v[names(m)] <- m
v
})
treatment_starts <- do.call(rbind, starts_list)

# make matrix of patients x agents with latest stop dates if ever given (don't need it currently but may change)
stops_list <- lapply(tt_list, function(df) {
v <- rep(NA_integer_, length(agents)); names(v) <- agents
m <- tapply(df$STOP_DATE, df$AGENT, max)
v[names(m)] <- m
v
})
treatment_stops <- do.call(rbind, stops_list)

# make matrix of patients x agents with the earliest start date strictly after day 0 (test return), per agent
post_starts_list <- lapply(tt_list, function(df) {
v <- rep(NA_integer_, length(agents)); names(v) <- agents
df_post <- df[df$START_DATE > 0, ]
if (nrow(df_post) > 0) {
m <- tapply(df_post$START_DATE, df_post$AGENT, min)
v[names(m)] <- m
}
v
})
first_post_seq_treatment_starts <- do.call(rbind, post_starts_list)

# make matrices of patients x agents with total days before/after day 0 (MSK-IMPACT)
prepost_list <- lapply(tt_list, function(df) {
pre_days <- ifelse(df$STOP_DATE < 0,
                   df$STOP_DATE - df$START_DATE + 1L,
                   ifelse(df$START_DATE < 0 & df$STOP_DATE >= 0, -df$START_DATE, 0L))
post_days <- ifelse(df$START_DATE > 0,
                    df$STOP_DATE - df$START_DATE + 1L,
                    ifelse(df$START_DATE <= 0 & df$STOP_DATE > 0, df$STOP_DATE, 0L))
pre_sum <- tapply(pre_days, df$AGENT, sum)
post_sum <- tapply(post_days, df$AGENT, sum)
pre <- rep(0L, length(agents)); names(pre) <- agents
post <- rep(0L, length(agents)); names(post) <- agents
pre[names(pre_sum)] <- pre_sum
post[names(post_sum)] <- post_sum
list(pre = pre, post = post)
})
treatment_total_pre <- do.call(rbind, lapply(prepost_list, `[[`, "pre"))
treatment_total_post <- do.call(rbind, lapply(prepost_list, `[[`, "post"))

# write to files
write.csv(treatment_starts, file = "data/prepped/chord/first_treatment_starts.csv")
write.csv(treatment_stops, file = "data/prepped/chord/last_treatment_stops.csv")
write.csv(first_post_seq_treatment_starts, file = "data/prepped/chord/first_post_seq_treatment_starts.csv")
write.csv(treatment_total_pre, file = "data/prepped/chord/pre_seq_treatment_total_days.csv")
write.csv(treatment_total_post, file = "data/prepped/chord/post_seq_treatment_total_days.csv")

####################################################################################################


##### get sample-wise treatment metadata
####################################################################################################

# are all samples listed in surgery data?
if (!all(samples$SAMPLE_ID %in% surgeries$SAMPLE_ID)) {stop("samples missing from surgery data")}

# initialise metadata df
st_meta <- data.frame(matrix(nrow = 0, ncol = 10))
colnames(st_meta) <- c("PATIENT_ID", "SAMPLE_ID", "sample_type", "single_sample", "diagnosis_date", "acquisition_date", "sequencing_date", "pretreated", "unique_agent_sequence", "treatment_valid")

# iterate over all samples
all_sample_ids <- sort(unique(samples$SAMPLE_ID))
for (s in all_sample_ids) {

    # get sample entry
    s_entry <- samples[which(samples$SAMPLE_ID == s), ]

    # get patient ID
    s_p_id <- s_entry$PATIENT_ID

    # get patient entry
    p_entry <- patients[which(patients$PATIENT_ID == s_p_id), ]

    # get pretreated info
    pretreated <- ifelse(p_entry$PRIOR_MED_TO_MSK == "Prior medications to MSK", TRUE, ifelse(p_entry$PRIOR_MED_TO_MSK == "No prior medications", FALSE, NA))

    # get sample entry in surgery/sampling timelines
    surgery_entry <- surgeries[which(surgeries$SAMPLE_ID == s), ]

    # get all samples of patient
    all_ps_entries <- samples[which(samples$PATIENT_ID == s_p_id), ]

    # get from their treatment history the sequence of unique administered agents, in temporal order of first occurrence
    p_treat_seq <- NA
    if (s_p_id %in% names(tt_list)) {
        p_treatment <- tt_list[[s_p_id]]
        p_treatment <- p_treatment[order(p_treatment$START_DATE), ]
        p_treat_seq <- paste0(p_treatment$AGENT[!duplicated(p_treatment$AGENT)], collapse = ",")
    }

    # get patient entry in diagnosis timelines
    d_date <- NA
    if (nrow(all_ps_entries) == 1) {
        diagnosis_entry <- diagnosis[which(diagnosis$PATIENT_ID == s_p_id), ]
        if (nrow(diagnosis_entry) == 1) {
            d_date <- diagnosis_entry$START_DATE
        }
    }


    # record
    st_meta <- rbind(st_meta, 
                     data.frame(PATIENT_ID = s_p_id,
                                SAMPLE_ID = s,
                                sample_type = s_entry$SAMPLE_TYPE,
                                single_sample = ifelse(nrow(all_ps_entries) == 1, TRUE, FALSE),
                                diagnosis_date = d_date,
                                acquisition_date = surgery_entry$START_DATE,
                                sequencing_date = surgery_entry$SEQ_DATE,
                                pretreated = pretreated,
                                unique_agent_sequence = p_treat_seq,
                                treatment_valid = s_p_id %in% rownames(treatment_total_post)))

}

# write to file
write.csv(st_meta, file = "data/prepped/chord/sample_treatment_metadata.csv", row.names = FALSE)

# check distribution of sequencing lag per cancer type
if (FALSE) {
    for (ct in unique(samples$CANCER_TYPE)) {
        sub_samples <- samples[which(samples$SAMPLE_TYPE == "Primary"), ]
        sub_samples <- sub_samples[which(sub_samples$CANCER_TYPE == ct), ]
        sub_samples_meta <- st_meta[which(st_meta$SAMPLE_ID %in% sub_samples$SAMPLE_ID), ]
        cat(paste0(ct, ": ", "\n"))
        print(summary(-sub_samples_meta$acquisition_date))
    }
}

####################################################################################################


##### report how many patients had no treatment recorded before their first primary sample
####################################################################################################

primary_meta <- st_meta[which(st_meta$sample_type == "Primary"), ]
first_primary_acquisition <- tapply(primary_meta$acquisition_date, primary_meta$PATIENT_ID, min)
first_treatment_start <- tapply(treatments$START_DATE, treatments$PATIENT_ID, min)[names(first_primary_acquisition)]
untreated_at_primary <- is.na(first_treatment_start) | first_treatment_start >= first_primary_acquisition
cat(sprintf("%.2f%% of patients with a primary tumour sample in MSK-CHORD (%s of %s) had no systemic therapy recorded at MSK before their first primary tumour sample was taken.\n",
            100 * mean(untreated_at_primary), format(sum(untreated_at_primary), big.mark = ","),
            format(length(untreated_at_primary), big.mark = ",")))

####################################################################################################
# this script compiles events across samples of a cancer type to produce MHN input
# it compiles mutation events, CNA events and in specific cancer types some specific fusion events
# MHN is limited in the number of events it can handle, particularly critical is the maximum number of active events per sample
# so we need to balance a breadth of events with training feasibility
# in general, we prefer highly frequent events, but we also want to include as many CIViC-related events as possible
# 
# the general approach is:
# - for mutation events, use the intersect of the most common events and all mutation events that are relevant in CIVIC for that cancer type that reach a minimal count
# - for CNA events, use one per chromosome (to avoid interactions driven by genomic proximity), selecting the most common event per chr but preferring CIViC-related events if they reach a minimal count. Sometimes, the least common events need to be dropped to ensure feasibility
# - for fusion events, add them manually if appropriate for cancer type context
# - remove all samples exceeding a preset number of active events (for the sake of feasibility)
# 
# good values for the parameters mentioned above are cancer-type specific and not easily automatically found as they depend on domain-specific background knowledge and runtime tradeoffs
# so this script is intended to be executed interactively to find appropriate parameter combinations
# all possible choices can be made in the "set parameters" section after environment setup
# after choices have been made, run the script, inspect console output, repeat and fine-tune until satisfaction

##### set up environment
################################################################################

# clear wd 
rm(list = ls())

# load original sample metadata
samples <- read.delim("data/chord/data_clinical_sample.txt", comment.char = "#")

# load mutations by genes
muts <- read.csv("data/prepped/chord/muts_by_genes.csv", check.names = FALSE, row.names = 1)

# load amps and dels by genes
amps <- read.csv("data/prepped/chord/amps_by_genes.csv", check.names = FALSE, row.names = 1)
dels <- read.csv("data/prepped/chord/dels_by_genes.csv", check.names = FALSE, row.names = 1)

# load svs
svs <- read.csv("data/prepped/chord/sv_events.csv", check.names = FALSE, row.names = 1)

# load breakpoint annotations
bp_annos <- read.csv("data/prepped/chord/cna_breakpoint_annotations.csv")

# load CIViC annotations
civic <- read.csv("data/prepped/civic_annotated.csv")

################################################################################

##### set parameters
################################################################################

## PATIENT/SAMPLE PARAMS

# choose desired CANCER_TYPE string(s)
cancer_type <- "Non-Small Cell Lung Cancer"

# choose desired SAMPLE_TYPE string(s)
sample_type <- "Primary"

# set name of output folder
out_dir <- "lung"

## EVENT PARAMS

# set top x mutation events to include by frequency (additional to mutation events included by CIViC relevance)
top_x_muts <- 25L

# set number of CNA events to include by frequency (additional to mutation events included by CIViC relevance)
# we choose maximally one per chr, so inclusion by frequency is naturally capped at 20 - number of events included by relevance
top_x_cnas <- 23L

# set minimal count across valid samples required for any event to be included
event_mincount <- 20L

# set minimal count across valid samples required for CIViC-related events to be included (overrides any-event mincount)
rel_event_mincount <- 20L

# set string(s) of sv_fusion events to include (overrides all other inclusion/exclusion criteria)
chosen_svs <- c("v::ALK (SV)")

# set maximal count of active events; all samples exceeding that count on the compiled event matrix will be removed
max_active <- 24L

# set relevant events to deselect manually
ds_events <- c("NTRK1/1q (Amp)", # deselecting all parts of the composite event NTRK1/1q (Amp) OR NTRK3/15q (Amp) OR NTRK2/9q (Amp) because they block much more common CNAs and their interaction is with Entrectinib which is uncommon in lung cancer
               "NTRK2/9q (Amp)",
               "NTRK3/15q (Amp)",
               "CCND3/6p (Amp)", # deselecting all parts the composite event CCND1/11q (Amp) OR CCND2/12p (Amp) OR CCND3/6p (Amp) because they block much more common CNAs and their interaction is with Palbociclib which is very uncommon in lung cancer
               "MET/7q (Amp)", # multiple relevant CNAs on chr7: decided to deselect MET/7q (Amp) in favour of EGFR/7p (Amp) because the former is much rarer
               "ETV1/7p (Amp)", # deselect some others on chr7 for the same reason
               "EZH2/7q (Amp)",
               "SMO/7q (Amp)",
               "NTRK2/9q (Amp)", # multiple relevant CNAs on chr9: decided to deselect NTRK2/9q (Amp) in favour of CDKN2A/9p (Del) because the former is much rarer
               "CCND1/11q (Amp)",
               "CCND2/12p (Amp)", 
               "ERBB2/17q (Amp)", # multiple relevant CNAs on chr17: decided to deselect ERBB2/17q (Amp) in favour of TP53/17p (Del) because the former is rarer
               "SMARCA4/19p (Del)", # multiple relevant CNAs on chr19: decided to deselect SMARCA4/19p (Del) in favour of STK11/19p (Del) because the former is rarer
               "MSH2/2p (Del)", # deselecting this rare Del in favor of more common ALK Amp
               "FGFR3/4p (Amp)", # multiple relevant CNAs on chr4: deselecting two rare amps in favor of a less rare deletion
               "PDGFRA/4q (Amp)",
               "FGFR4/5q (Amp)", # deselecting this in favor of a more common amp
               "FGFR1/8p (Amp)", # deselecting this in favor of more common MYC amp
               "FGFR2/10q (Amp)", # deselecting 2 on chr2 in favor of more common PTEN Del
               "RET/10q (Amp)",
               "MDM2/12q (Amp)", # on chr12: deselecting MDM2 because it is not lung-specific and ERBB3 amp because it is rarer than KRAS amp
               "ERBB3/12q (Amp)",
               "YES1/18p (Amp)", # deselecting this for the much more common SMAD4 Del
               "CIC/19q (Del)", # deselecting this for the more common STK11 Del
               "SMARCB1/22q (Del)" # deselecting this for the more common CRKL Amp
               ) 
################################################################################

##### user parameter input checks
################################################################################

if (!(is.character(cancer_type) && length(cancer_type) >= 1 && all(cancer_type %in% civic$CANCER_TYPE))) stop(sprintf("Invalid cancer_type value(s): %s", paste(setdiff(unique(cancer_type), unique(civic$CANCER_TYPE)), collapse = ", ")))
if (!(is.character(sample_type) && length(sample_type) %in% c(1, 2) && length(unique(sample_type)) == length(sample_type) && all(sample_type %in% c("Primary", "Metastasis")))) stop("sample_type must be 'Primary', 'Metastasis', or c('Primary','Metastasis')")
if (!(is.character(out_dir) && length(out_dir) == 1)) stop("out_dir must be a single string") ; if (!dir.exists(file.path("results", out_dir))) dir.create(file.path("results", out_dir), recursive = TRUE, showWarnings = FALSE)
if (!(is.null(chosen_svs) || (is.character(chosen_svs) && length(chosen_svs) >= 1 && all(chosen_svs %in% colnames(svs))))) stop(sprintf("chosen_svs must be NULL or a character vector matching colnames(svs); invalid: %s", paste(setdiff(unique(if (is.null(chosen_svs)) character(0) else chosen_svs), colnames(svs)), collapse = ", ")))
if (!(is.null(ds_events) || (is.character(ds_events) && length(ds_events) >= 1))) stop("ds_events must be NULL or one/more strings")
if (!(is.numeric(event_mincount) && length(event_mincount) == 1 && is.finite(event_mincount) && event_mincount > 0 && event_mincount == as.integer(event_mincount))) stop("event_mincount must be an integer > 0") ; if (!(is.numeric(rel_event_mincount) && length(rel_event_mincount) == 1 && is.finite(rel_event_mincount) && rel_event_mincount > 0 && rel_event_mincount == as.integer(rel_event_mincount))) stop("rel_event_mincount must be an integer > 0") ; if (rel_event_mincount > event_mincount) warning("rel_event_mincount expected to be <= event_mincount")
if (!(is.numeric(top_x_muts) && length(top_x_muts) == 1 && is.finite(top_x_muts) && top_x_muts > 0 && top_x_muts == as.integer(top_x_muts))) stop("top_x_muts must be an integer > 0")
if (!(is.numeric(top_x_cnas) && length(top_x_cnas) == 1 && is.finite(top_x_cnas) && top_x_cnas > 0 && top_x_cnas == as.integer(top_x_cnas))) stop("top_x_cnas must be an integer > 0")
if (!(is.numeric(max_active) && length(max_active) == 1 && is.finite(max_active) && max_active > 0 && max_active == as.integer(max_active))) stop("max_active must be an integer > 0")

################################################################################

##### create directory structure if doesn't exist yet
################################################################################

if (!dir.exists(paste0("results/", out_dir))) {dir.create(paste0("results/", out_dir))}
if (!dir.exists(paste0("results/", out_dir, "/training"))) {dir.create(paste0("results/", out_dir, "/training"))}
if (!dir.exists(paste0("results/", out_dir, "/simulation"))) {dir.create(paste0("results/", out_dir, "/simulation"))}
if (!dir.exists(paste0("results/", out_dir, "/downstream"))) {dir.create(paste0("results/", out_dir, "/downstream"))}

################################################################################

##### make event names
################################################################################

# for mutations, add "(M)" after gene symbol
colnames(muts) <- paste0(colnames(muts), " (M)")

# for amps/dels, add chromosome, region and "(Amp)"/"(Del)" after gene symbol
for (a_idx in 1:ncol(amps)) {
    gene <- colnames(amps)[a_idx]
    chr <- unique(bp_annos[which(bp_annos$gene == gene), "chr"])
    arm <- unique(bp_annos[which(bp_annos$gene == gene), "region"])
    colnames(amps)[a_idx] <- paste0(gene, "/", chr, arm, " (Amp)")
}
for (d_idx in 1:ncol(dels)) {
    gene <- colnames(dels)[d_idx]
    chr <- unique(bp_annos[which(bp_annos$gene == gene), "chr"])
    arm <- unique(bp_annos[which(bp_annos$gene == gene), "region"])
    colnames(dels)[d_idx] <- paste0(gene, "/", chr, arm, " (Del)")
}

################################################################################

##### find suitable samples
################################################################################

# include only samples with mutation and CNA calls available
calls_available <- intersect(rownames(muts), intersect(rownames(amps), rownames(dels)))
valid_samples <- samples[which(samples$SAMPLE_ID %in% calls_available), ]

# include only samples of cancer type
valid_samples <- valid_samples[which(valid_samples$CANCER_TYPE %in% cancer_type), ]

# include only primary tumor samples
valid_samples <- valid_samples[which(valid_samples$SAMPLE_TYPE %in% sample_type), ]

# make sure no 2 samples are from the same patient
# NOTE: this guarantees a 1:1 sample-patient correspondence WITHIN this cancer type but not across them - a patient with primaries of two of the five types can enter multiple cancer type models
if (any(duplicated(valid_samples$PATIENT_ID))) {stop("multiple samples per patient")}
valid_sample_ids <- sort(valid_samples$SAMPLE_ID)

# report
cat(paste0(length(valid_sample_ids), " samples passed patient/sample filters \n"))

################################################################################


##### compile mutation events
################################################################################

# subset event dfs for valid samples
valid_muts <- muts[valid_sample_ids, ]
valid_amps <- amps[valid_sample_ids, ]
valid_dels <- dels[valid_sample_ids, ]
valid_svs <- svs[valid_sample_ids, ]

# sanity checks
if (!identical(rownames(valid_muts), rownames(valid_amps))) {stop("sample mismatch after filtering")}
if (!identical(rownames(valid_dels), rownames(valid_amps))) {stop("sample mismatch after filtering")}
if (!identical(rownames(valid_dels), rownames(valid_svs))) {stop("sample mismatch after filtering")}

# get constituent events of civic molecular profiles from associations with the cancer type in question, they are "relevant events" in the sense that we want to prioritise their inclusion into the oMHN
civic_type <- civic[which(civic$CANCER_TYPE %in% c(cancer_type, "all")), ]
rel_events <- civic_type$mhn_events
rel_events <- gsub("{", "", rel_events, fixed = TRUE); rel_events <- gsub("}", "", rel_events, fixed = TRUE)
rel_events <- unique(unlist(strsplit(rel_events, " AND ")))
rel_events <- unique(unlist(strsplit(rel_events, " OR ")))
if (!is.null(ds_events)) {
    if (!all(ds_events %in% rel_events)) {stop("some event(s) to deselect from relevant events not found in relevant events")}
    rel_events <- setdiff(rel_events, ds_events)
}
rel_mut_events <- sort(unique(rel_events[grepl("(M)", rel_events, fixed = TRUE)]))
rel_cna_events <- sort(unique(rel_events[grepl("(Amp)|(Del)", rel_events)]))

# divide muts into relevant/non-relevant
rme_cols <- valid_muts[, character(0), drop = FALSE]
if (length(rel_mut_events) > 0) {
    rme_cols <- valid_muts[, rel_mut_events, drop = FALSE]
    valid_muts <- valid_muts[, setdiff(colnames(valid_muts), rel_mut_events), drop = FALSE]
}

# filter relevant muts for min count
rme_cols <- rme_cols[, which(colSums(rme_cols) >= rel_event_mincount), drop = FALSE]

# report
cat(paste0("Found ", length(rel_mut_events), " relevant mutation events, kept ", ncol(rme_cols), " after filtering for minimum count\n"))

# sanity checks
if (!is.integer(top_x_muts) | top_x_muts <= 0) {stop("top_x_muts must be an integer >= 1")}
if (top_x_muts > ncol(valid_muts)) {stop("top_x_muts must be <= ", ncol(valid_muts))}

# find top frequent muts
valid_muts <- valid_muts[, order(colSums(valid_muts), decreasing = TRUE), drop = FALSE]
chosen_muts <- valid_muts[, 1:top_x_muts, drop = FALSE]

# filter them by overall minimum count
chosen_muts <- chosen_muts[, which(colSums(chosen_muts) >= event_mincount), drop = FALSE]

# report
cat(paste0("Kept top ", ncol(chosen_muts), " frequent mutation events after filtering for minimum count\n"))

# compile with relevant events
if (ncol(rme_cols) > 0) {
    chosen_muts <- cbind(chosen_muts, rme_cols)
}

# report
cat(paste0("Compiled a total of ", ncol(chosen_muts), " mutation events\n"))

################################################################################

##### compile CNA events
################################################################################

# init vectors for chosen events
chosen_amps <- c()
chosen_dels <- c()
chosen_by_rel <- c()
chosen_by_freq <- c()

# iterate over chrs
for (chr in c(1:22, "X")) {

    # get all events on chromosome
    valid_patterns <- paste0("/", chr, c("p", "q", "centromer"))
    chr_amps <- valid_amps[, which(grepl(paste0(valid_patterns, collapse = "|"), colnames(valid_amps))), drop = FALSE]
    chr_dels <- valid_dels[, which(grepl(paste0(valid_patterns, collapse = "|"), colnames(valid_dels))), drop = FALSE]
    chr_cnas <- cbind(chr_amps, chr_dels)

    # find which are relevant
    re_chr_cnas <- rel_cna_events[which(rel_cna_events %in% colnames(chr_cnas))]
    rel_chr_cna_cols <- chr_cnas[, re_chr_cnas, drop = FALSE]

    # if there are any, get them
    if (length(re_chr_cnas) > 0) {
        # check mincount, remove if below
        if (any(colSums(rel_chr_cna_cols) < rel_event_mincount)) {
            rel_chr_cna_cols <- rel_chr_cna_cols[, which(colSums(rel_chr_cna_cols) >= rel_event_mincount), drop = FALSE]
            dropped <- setdiff(re_chr_cnas, colnames(rel_chr_cna_cols))
            cat(paste0("Removed the following relevant event(s) due do count < rel_event_mincount: ", paste0(dropped, collapse = ","), "\n"))
        }
    }

    # check if there are any, 1 or more
    if (ncol(rel_chr_cna_cols) > 1) {
        # if more than 1: error out and prompt user for manual selection
        stop(paste0("Found the following multiple relevant CNAs on the same chromosome, fix by manually deselecting at least all except one:\n", paste0(paste0(re_chr_cnas, collapse = ", "), "\n")))
    } else if (ncol(rel_chr_cna_cols) == 1) {
        # if exactly 1, add event to chosen events
        ev_to_choose <- colnames(rel_chr_cna_cols)
        if (grepl(" (Amp)", ev_to_choose, fixed = TRUE)) {
            chosen_amps <- c(chosen_amps, ev_to_choose)
            chosen_by_rel <- c(chosen_by_rel, ev_to_choose)
        } else {chosen_dels <- c(chosen_dels, ev_to_choose); chosen_by_rel <- c(chosen_by_rel, ev_to_choose)}
    } else {
        # if none, choose based on frequency
        if (!any(colSums(chr_cnas) >= event_mincount)) {
            cat(paste0("Dropping CNA event on chr", chr, " because no event count >= mincount\n"))
            next
        }
        chr_cnas <- chr_cnas[, order(colSums(chr_cnas), decreasing = TRUE), drop = F]
        ev_to_choose <- colnames(chr_cnas)[1]
        if (grepl(" (Amp)", ev_to_choose, fixed = TRUE)) {
            chosen_amps <- c(chosen_amps, ev_to_choose)
            chosen_by_freq <- c(chosen_by_freq, ev_to_choose)
        } else {chosen_dels <- c(chosen_dels, ev_to_choose); chosen_by_freq <- c(chosen_by_freq, ev_to_choose)}
    }
}

# compile them
all_chosen_cnas <- cbind(valid_amps[, chosen_amps, drop = FALSE], valid_dels[, chosen_dels, drop = FALSE])

# get the ones chosen by freq
all_chosen_by_freq <- all_chosen_cnas[, which(colnames(all_chosen_cnas) %in% chosen_by_freq), drop = FALSE]
all_chosen_by_freq <- all_chosen_by_freq[, order(colSums(all_chosen_by_freq), decreasing = TRUE), drop = FALSE]

# apply frequency cutoff
top_x_cnas <- min(ncol(all_chosen_by_freq), top_x_cnas)
all_chosen_by_freq <- all_chosen_by_freq[, 1:top_x_cnas, drop = FALSE]

# compile again
all_chosen_cna_ids <- c(colnames(all_chosen_by_freq), chosen_by_rel)
all_chosen_cnas <- all_chosen_cnas[, which(colnames(all_chosen_cnas) %in% all_chosen_cna_ids), drop = FALSE]
all_chosen_cnas <- all_chosen_cnas[, order(colSums(all_chosen_cnas), decreasing = TRUE), drop = FALSE]

# report
rel_cna_ids <- chosen_by_rel
freq_cna_ids <- colnames(all_chosen_by_freq)
all_cna_ids <- colnames(all_chosen_cnas)
cat(paste0("Chose ", length(rel_cna_ids), " CNA events by relevance (", sum(grepl(" (Amp)", rel_cna_ids, fixed = TRUE)), " Amps, ", sum(grepl(" (Del)", rel_cna_ids, fixed = TRUE)), " Dels), ",
           length(freq_cna_ids), " by frequency (", sum(grepl(" (Amp)", freq_cna_ids, fixed = TRUE)), " Amps, ", sum(grepl(" (Del)", freq_cna_ids, fixed = TRUE)), " Dels), ",
           length(all_cna_ids), " total (", sum(grepl(" (Amp)", all_cna_ids, fixed = TRUE)), " Amps, ", sum(grepl(" (Del)", all_cna_ids, fixed = TRUE)), " Dels)\n"))

################################################################################

##### compile all events
################################################################################

# sanity check
if (!identical(rownames(chosen_muts), rownames(all_chosen_cnas))) {stop("sample mismatch after event compilation")}
if (!identical(rownames(all_chosen_cnas), rownames(valid_svs))) {stop("sample mismatch after event compilation")}

# compile mutations and CNAs
all_events <- cbind(chosen_muts, all_chosen_cnas)

# add sv events if desired
if (!is.null(chosen_svs)) {
    chosen_sv_cols <- valid_svs[, chosen_svs, drop = FALSE]
    all_events <- cbind(all_events, chosen_sv_cols)
}

# report
cat(paste0("Included ", length(chosen_svs), " SV events\n"))
cat(paste0("Compiled a total of ", ncol(all_events), " events\n"))

# get which samples to remove due to exceeding rowsum
to_flag_idx <- which(rowSums(all_events) > max_active)

# sort
all_events <- all_events[, order(colSums(all_events), decreasing = TRUE)]

# report
cat(paste0("Flagging ", length(to_flag_idx), " of ", nrow(all_events), " (", round((length(to_flag_idx)/nrow(all_events))*100, 2), "%) samples due to exceeding maximum active events\n"))

# flag
all_events[, "training_include"] <- TRUE
if (length(to_flag_idx) > 0) {
    all_events[to_flag_idx, "training_include"] <- FALSE
}

# report 
cat(paste0("Max. active distribution with flagged cases: \n"))
print(table(rowSums(all_events[, setdiff(colnames(all_events), "training_include")])))
cat(paste0("Max. active distribution without flagged cases: \n"))
print(table(rowSums(all_events[which(all_events$training_include), setdiff(colnames(all_events), "training_include")])))

# write to file
write.csv(all_events, paste0("results/", out_dir, "/training/events.csv"), row.names = T, quote = F)

cat(paste0("Wrote to file, done.\n"))

################################################################################
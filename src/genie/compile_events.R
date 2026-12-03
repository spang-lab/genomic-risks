# this script does 2 central things: 
# 1. for all selected GENIE samples (both matched re-samples and unmatched 
# primary tumors), compile the event set used in the main analysis for the respective
# cancer type (for matched re-samples the MSK-CHORD primary cancer type, 
# for unmatched primary tumors their own cancer type) and write as cancer-type-
# specific binary event df to file
# 2. for the unmatched primary tumors that had their original, complete genomic
# profile processed in step 1, now derive likely clonal-only genomic profiles
# by analysing the VAF and copy number state of the profiles' mutations, and
# write the resulting genomic profiles to file. 

##### set up environment
################################################################################

# clear env
rm(list = ls())

# load libraries
library(GenomicRanges)

# load matched + unmatched samples metadata
samples_matched <- read.csv("data/prepped/genie/matched_samples_metadata.csv")
samples_unmatched <- read.csv("data/prepped/genie/unmatched_samples_metadata.csv")

# alias CANCER_TYPE -> CHORD_CANCER_TYPE for unmatched so cancer-type subsetting works on uniform colname
samples_unmatched$CHORD_CANCER_TYPE <- samples_unmatched$CANCER_TYPE

# combined sample table for the main section
samples <- rbind(
    data.frame(SAMPLE_ID = samples_matched$SAMPLE_ID, CHORD_CANCER_TYPE = samples_matched$CHORD_CANCER_TYPE),
    data.frame(SAMPLE_ID = samples_unmatched$SAMPLE_ID, CHORD_CANCER_TYPE = samples_unmatched$CHORD_CANCER_TYPE)
)

# load genomic data
muts <- read.csv("data/prepped/genie/muts_by_genes.csv", check.names = FALSE, row.names = 1)
amps <- read.csv("data/prepped/genie/amps_by_genes.csv", check.names = FALSE, row.names = 1)
dels <- read.csv("data/prepped/genie/dels_by_genes.csv", check.names = FALSE, row.names = 1)
svs <- read.csv("data/prepped/genie/sv_events.csv", check.names = FALSE, row.names = 1)

# load breakpoint annotations
bp_annos <- read.csv("data/prepped/genie/cna_breakpoint_annotations.csv")

# load original long-format mutation file (for the sc-truncated section below), subset to unmatched samples,
# and apply the same HGNC normalization used during binary-matrix prep so colnames match Hugo_Symbol
gene_map <- read.csv("data/prepped/chord/gene_mapping.csv")
old_hgnc <- setdiff(gene_map$hg19_mapped_symbol, gene_map$current_hgnc_symbol)
old_hgnc_idx <- match(old_hgnc, gene_map$hg19_mapped_symbol)
muts_long_unmatched <- read.delim("data/genie/data_mutations_extended.txt")

# apply the same non-functional variant filter used in src/genie/prep_mutations.R
noncoding_classes <- c("Silent", "5'UTR", "3'UTR", "5'Flank", "3'Flank", "Intron", "IGR", "RNA")
muts_long_unmatched <- muts_long_unmatched[!(muts_long_unmatched$Variant_Classification %in% noncoding_classes), ]
muts_long_unmatched$Tumor_Sample_Barcode <- sub("^GENIE-MSK-", "", muts_long_unmatched$Tumor_Sample_Barcode)
muts_long_unmatched <- muts_long_unmatched[muts_long_unmatched$Tumor_Sample_Barcode %in% samples_unmatched$SAMPLE_ID, ]
for (oh in seq_along(old_hgnc)) {
    idx_to_replace <- which(muts_long_unmatched$Hugo_Symbol == old_hgnc[oh])
    if (length(idx_to_replace) > 0) {
        muts_long_unmatched$Hugo_Symbol[idx_to_replace] <- gene_map$current_hgnc_symbol[old_hgnc_idx[oh]]
    }
}

# compute per-row VAF and sanity-check no NAs
muts_long_unmatched$vaf <- muts_long_unmatched$t_alt_count / (muts_long_unmatched$t_alt_count + muts_long_unmatched$t_ref_count)
if (any(is.na(muts_long_unmatched$vaf))) {
    stop("NA in muts_long_unmatched$vaf — t_alt_count + t_ref_count likely zero or missing somewhere")
}

# load annotated CN segments
seg <- read.csv("data/prepped/genie/labeled_seg.csv")

# sanity-check chromosome labels
expected_chroms <- c(as.character(1:22), "X")
mut_chr <- unique(as.character(muts_long_unmatched$Chromosome))
seg_chr <- unique(as.character(seg$chrom))
if (!all(mut_chr %in% expected_chroms)) {
    stop("muts_long_unmatched$Chromosome contains unexpected values: ", paste(setdiff(mut_chr, expected_chroms), collapse = ", "))
}
if (!all(seg_chr %in% expected_chroms)) {
    stop("seg$chrom contains unexpected values: ", paste(setdiff(seg_chr, expected_chroms), collapse = ", "))
}

# restrict to samples with CN data available, build GRanges for mutations and CN segments
cn_samples <- samples_unmatched$SAMPLE_ID[samples_unmatched$CN_DATA_AVAILABLE]
mut_in_cn <- which(muts_long_unmatched$Tumor_Sample_Barcode %in% cn_samples)
seg_in_cn <- which(seg$ID %in% cn_samples)
mut_gr <- GRanges(
    seqnames = muts_long_unmatched$Chromosome[mut_in_cn],
    ranges = IRanges(start = muts_long_unmatched$Start_Position[mut_in_cn],
                     end = muts_long_unmatched$Start_Position[mut_in_cn]),
    sample_id = muts_long_unmatched$Tumor_Sample_Barcode[mut_in_cn]
)
cn_gr <- GRanges(
    seqnames = seg$chrom[seg_in_cn],
    ranges = IRanges(start = seg$loc.start[seg_in_cn], end = seg$loc.end[seg_in_cn]),
    sample_id = seg$ID[seg_in_cn],
    label = as.integer(seg$label[seg_in_cn])
)

# annotate cn_state per mutation; 1 overlap -> seg label, 0 overlaps -> warn + default 0, >1 -> hard error
muts_long_unmatched$cn_state <- NA_integer_
n_cn_muts_total <- 0L   # mutations in CN-covered samples
n_cn_muts_assumed <- 0L   # of those, ones with no overlapping segment, assumed CN-neutral
n_cn_samples_hit <- 0L   # samples contributing at least one such mutation
for (s in cn_samples) {
    mut_gr_s <- mut_gr[mcols(mut_gr)$sample_id == s]
    cn_gr_s <- cn_gr[mcols(cn_gr)$sample_id == s]

    # verify metadata sample_id matches the iteration sample
    stopifnot(all(mcols(mut_gr_s)$sample_id == s))
    stopifnot(all(mcols(cn_gr_s)$sample_id == s))

    if (length(mut_gr_s) == 0L) next

    hits <- findOverlaps(mut_gr_s, cn_gr_s, ignore.strand = TRUE, type = "any")
    qh <- queryHits(hits)
    sh <- subjectHits(hits)
    counts <- tabulate(qh, nbins = length(mut_gr_s))

    if (any(counts > 1L)) stop(paste0("sample ", s, ": mutation overlapping multiple CN intervals"))

    state_vec <- rep(NA_integer_, length(mut_gr_s))
    matched <- which(counts == 1L)
    state_vec[matched] <- mcols(cn_gr_s)$label[sh[match(matched, qh)]]

    # mutations with no overlapping CN segment are assumed to sit in a CN-neutral region
    n_cn_muts_total <- n_cn_muts_total + length(mut_gr_s)
    unmatched_pos <- which(counts == 0L)
    if (length(unmatched_pos) > 0L) {
        n_cn_muts_assumed <- n_cn_muts_assumed + length(unmatched_pos)
        n_cn_samples_hit <- n_cn_samples_hit + 1L
        state_vec[unmatched_pos] <- 0L
    }

    muts_long_unmatched$cn_state[muts_long_unmatched$Tumor_Sample_Barcode == s] <- state_vec
}

# report how much CN state was assumed rather than observed
cat(sprintf("assumed CN-neutral state for %d of %d mutations (%.2f%%) with no overlapping CN segment, across %d of %d samples\n",
            n_cn_muts_assumed, n_cn_muts_total,
            if (n_cn_muts_total > 0) 100 * n_cn_muts_assumed / n_cn_muts_total else 0,
            n_cn_samples_hit, length(cn_samples)))

################################################################################

##### set parameters for identification and masking of likely subclonal muts
################################################################################

# output locations
genie_results_dir <- "results/misc/genie"
events_out_dir <- file.path(genie_results_dir, "events")
dir.create(events_out_dir, recursive = TRUE, showWarnings = FALSE)

# the proportion of reference/anchor VAF below which muts may be considered subclonal
sc_anchor_vaf_prop <- 0.5 

# whether muts may only be considered subclonal if they are in a CN-neutral region
cna_filter <- TRUE

################################################################################

##### make event names
################################################################################

colnames(muts) <- paste0(colnames(muts), " (M)")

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

##### define cancer type map
################################################################################

cancer_type_map <- list(
    bowel = "Colorectal Cancer",
    breast = "Breast Cancer",
    lung = "Non-Small Cell Lung Cancer",
    pancreas = "Pancreatic Cancer",
    prostate = "Prostate Cancer"
)

################################################################################

##### 1. compile, for each MSK-CHORD cancer types, the respective event set
##### used in the main analysis for all selected GENIE samples
################################################################################

# iterate over cancer types
for (ctype in names(cancer_type_map)) {

    cat(paste0("\n--- Processing: ", ctype, " ---\n"))

    # subset samples for this cancer type
    ctype_samples <- samples[which(samples$CHORD_CANCER_TYPE %in% cancer_type_map[[ctype]]), ]

    # mark impact data availability
    ctype_samples$impact_data_available <-
        ctype_samples$SAMPLE_ID %in% rownames(muts) &
        ctype_samples$SAMPLE_ID %in% rownames(amps) &
        ctype_samples$SAMPLE_ID %in% rownames(dels) &
        ctype_samples$SAMPLE_ID %in% rownames(svs)

    cat(paste0(sum(ctype_samples$impact_data_available), " of ", nrow(ctype_samples),
               " samples have impact data available\n"))

    # restrict to samples with data
    valid_ids <- sort(ctype_samples$SAMPLE_ID[ctype_samples$impact_data_available])

    # subset all genomic dfs to valid samples in the same order
    valid_muts <- muts[valid_ids, ]
    valid_amps <- amps[valid_ids, ]
    valid_dels <- dels[valid_ids, ]
    valid_svs <- svs[valid_ids, ]

    # sanity check on rowname/sample sets
    stopifnot(identical(rownames(valid_muts), valid_ids))
    stopifnot(identical(rownames(valid_amps), valid_ids))
    stopifnot(identical(rownames(valid_dels), valid_ids))
    stopifnot(identical(rownames(valid_svs), valid_ids))

    # load reference event set for the cancer type in question, drop training_include
    ref_events <- read.csv(
        paste0("results/", ctype, "/training/events.csv"),
        check.names = FALSE, row.names = 1
    )
    ref_events <- ref_events[, setdiff(colnames(ref_events), "training_include"), drop = FALSE]

    # build new event matrix by looking up each reference column in the appropriate genomic df
    # this code will (righfully) error if any event used in the MSK-CHORD reference set is unavailable in GENIE data
    new_cols <- lapply(colnames(ref_events), function(col) {
        if (grepl("(M)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_muts)) stop(paste0("Column not found in muts: '", col, "'"))
            valid_muts[, col, drop = FALSE]
        } else if (grepl("(Amp)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_amps)) stop(paste0("Column not found in amps: '", col, "'"))
            valid_amps[, col, drop = FALSE]
        } else if (grepl("(Del)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_dels)) stop(paste0("Column not found in dels: '", col, "'"))
            valid_dels[, col, drop = FALSE]
        } else if (grepl("(SV)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_svs)) stop(paste0("Column not found in svs: '", col, "'"))
            valid_svs[, col, drop = FALSE]
        } else {
            stop(paste0("Column '", col, "' has no recognized suffix — expected (M), (Amp), (Del), or (SV)"))
        }
    })
    new_events <- do.call(cbind, new_cols)

    # sanity check colnames are identical to reference
    if (!identical(colnames(new_events), colnames(ref_events))) {
        stop(paste0("[", ctype, "] colname mismatch between compiled and reference events"))
    }

    # write output
    out_path <- file.path(events_out_dir, paste0(ctype, "_events.csv"))
    write.csv(new_events, out_path, row.names = TRUE, quote = FALSE)
    cat(paste0("Wrote ", nrow(new_events), " samples x ", ncol(new_events), " events to ", out_path, "\n"))
}

################################################################################

##### 2. compile sc-masked events per cancer type for unmatched samples
################################################################################

# initialise masking log for entire cohort
sc_masking_log <- data.frame(
    SAMPLE_ID = character(0),
    cancer_type = character(0),
    masking_status = character(0),
    anchor_gene = character(0),
    anchor_vaf = numeric(0),
    n_total = integer(0),
    n_included = integer(0),
    n_likely_subclonal = integer(0),
    n_masked = integer(0),
    masked = character(0),
    stringsAsFactors = FALSE
)

# iterate over cancer types
for (ctype in names(cancer_type_map)) {

    cat(paste0("\n--- Processing (sc-truncated): ", ctype, " ---\n"))

    # subset unmatched samples for this cancer type
    ctype_samples <- samples_unmatched[which(samples_unmatched$CHORD_CANCER_TYPE %in% cancer_type_map[[ctype]]), ]

    # mark impact data availability
    ctype_samples$impact_data_available <-
        ctype_samples$SAMPLE_ID %in% rownames(muts) &
        ctype_samples$SAMPLE_ID %in% rownames(amps) &
        ctype_samples$SAMPLE_ID %in% rownames(dels) &
        ctype_samples$SAMPLE_ID %in% rownames(svs)

    cat(paste0(sum(ctype_samples$impact_data_available), " of ", nrow(ctype_samples),
               " samples have impact data available\n"))

    # restrict to samples with data
    valid_ids <- sort(ctype_samples$SAMPLE_ID[ctype_samples$impact_data_available])

    # subset all genomic dfs to valid samples in the same order
    valid_muts <- muts[valid_ids, ]
    valid_amps <- amps[valid_ids, ]
    valid_dels <- dels[valid_ids, ]
    valid_svs <- svs[valid_ids, ]

    # sanity check consistent ordering
    stopifnot(identical(rownames(valid_muts), valid_ids))
    stopifnot(identical(rownames(valid_amps), valid_ids))
    stopifnot(identical(rownames(valid_dels), valid_ids))
    stopifnot(identical(rownames(valid_svs), valid_ids))

    # load reference event set and drop training_include
    ref_events <- read.csv(
        paste0("results/", ctype, "/training/events.csv"),
        check.names = FALSE, row.names = 1
    )
    ref_events <- ref_events[, setdiff(colnames(ref_events), "training_include"), drop = FALSE]

    # get the genes considered as mutation events in the reference set
    ref_mut_genes <- sub(" \\(M\\)$", "", grep(" \\(M\\)$", colnames(ref_events), value = TRUE))

    # get gene names of present mutation binary df
    gene_names <- sub(" \\(M\\)$", "", colnames(valid_muts))

    # init per-cancer-type tracking df; one row per valid sample, populated in the loop below
    ctype_log <- data.frame(
        SAMPLE_ID = rownames(valid_muts),
        cancer_type = ctype,
        masking_status = NA_character_,
        anchor_gene = NA_character_,
        anchor_vaf = NA_real_,
        n_total = NA_integer_,
        n_included = NA_integer_,
        n_likely_subclonal = NA_integer_,
        n_masked = NA_integer_,
        masked = NA_character_,
        stringsAsFactors = FALSE
    )

    # per sample: trace each binary mutation flag back to long-format, run sanity checks,
    # identify an anchor and likely-subclonal mutations, then mask matching binary entries
    for (s in rownames(valid_muts)) {

        # get allocated row of log df
        log_i <- which(ctype_log$SAMPLE_ID == s)

        # get for the currect sample all mutated and wild type genes
        row_vec <- unlist(valid_muts[s, ])
        genes_ones <- gene_names[row_vec == 1L]
        genes_zeros <- gene_names[row_vec == 0L]

        # get samples' rows from the long-format mutation file
        mut_s <- muts_long_unmatched[muts_long_unmatched$Tumor_Sample_Barcode == s, ]

        # sanity check - no NAs in copy number state annotation for sample's mutations 
        if (any(is.na(mut_s$cn_state))) {
            stop(paste0("[sc-trunc] sample ", s, ": NA in cn_state — CN annotation missing for some mutations"))
        }

        # sanity checks - do binarised data match original MAF df?
        mutated_genes <- unique(mut_s$Hugo_Symbol)
        missing_in_long <- setdiff(genes_ones, mutated_genes)
        if (length(missing_in_long) > 0) {
            stop(paste0("[sc-trunc] sample ", s, ": gene(s) flagged 1 in binary muts missing in long-format file: ",
                        paste(missing_in_long, collapse = ", ")))
        }
        unexpected_in_long <- intersect(genes_zeros, mutated_genes)
        if (length(unexpected_in_long) > 0) {
            stop(paste0("[sc-trunc] sample ", s, ": gene(s) flagged 0 in binary muts present in long-format file: ",
                        paste(unexpected_in_long, collapse = ", ")))
        }

        # get total long-format mutation count for this sample
        ctype_log$n_total[log_i] <- nrow(mut_s)

        # get reference/anchor VAF: highest VAF among cn_state == 0 rows
        cn0_rows <- which(mut_s$cn_state == 0L)
        if (length(cn0_rows) == 0) {
            ctype_log$masking_status[log_i] <- "no anchor mutation found"
            next
        }

        # record
        anchor_idx <- cn0_rows[which.max(mut_s$vaf[cn0_rows])]
        ctype_log$anchor_gene[log_i] <- mut_s$Hugo_Symbol[anchor_idx]
        ctype_log$anchor_vaf[log_i] <- mut_s$vaf[anchor_idx]
        anchor_vaf_val <- mut_s$vaf[anchor_idx]

        # restrict to mutations whose gene actually shows up as an (M) event in ref_events
        mut_s_inc <- mut_s[mut_s$Hugo_Symbol %in% ref_mut_genes, ]
        ctype_log$n_included[log_i] <- nrow(mut_s_inc)
        if (nrow(mut_s_inc) == 0) {
            ctype_log$masking_status[log_i] <- "not enough mutations for masking"
            next
        }

        # optionally restrict further to CN-neutral entries
        if (cna_filter) {
            mut_s_inc <- mut_s_inc[mut_s_inc$cn_state == 0L, ]
            if (nrow(mut_s_inc) == 0) {
                ctype_log$masking_status[log_i] <- "not enough mutations for masking after CNA filter"
                next
            }
        }

        # cap maskable count at half the remaining (rounded down)
        max_n_removed <- floor(nrow(mut_s_inc) / 2)
        if (max_n_removed == 0) {
            ctype_log$masking_status[log_i] <- "not enough mutations for masking"
            next
        }

        # sort ascending by VAF; the lowest max_n_removed candidates are subclonal-eligible
        mut_s_inc <- mut_s_inc[order(mut_s_inc$vaf), ]

        # calc VAF threshold relative to anchor VAF, mark VAFs below thresh as candidates for masking
        threshold <- sc_anchor_vaf_prop * anchor_vaf_val
        mut_s_inc$sc_masking <- FALSE
        cand <- seq_len(max_n_removed)
        mut_s_inc$sc_masking[cand] <- mut_s_inc$vaf[cand] <= threshold

        if (!any(mut_s_inc$sc_masking)) {
            ctype_log$masking_status[log_i] <- "mutations available, but none below VAF threshold"
            next
        }

        # count candidates for record (count per mutation, not per gene)
        ctype_log$n_likely_subclonal[log_i] <- sum(mut_s_inc$sc_masking)

        # iterate maskable rows: flip valid_muts once per gene (skip duplicates),
        # but record every entry in the masked string
        maskable <- mut_s_inc[mut_s_inc$sc_masking, ]
        flipped_genes <- character(0)
        masked_entries <- character(0)
        for (mi in seq_len(nrow(maskable))) {
            g <- maskable$Hugo_Symbol[mi]
            v <- maskable$vaf[mi]
            col_name <- paste0(g, " (M)")
            if (!(g %in% flipped_genes)) {
                if (valid_muts[s, col_name] != 1L) {
                    stop(paste0("[sc-trunc] sample ", s, ", gene ", g,
                                ": valid_muts entry expected to be 1 but is ", valid_muts[s, col_name]))
                }
                valid_muts[s, col_name] <- 0L
                flipped_genes <- c(flipped_genes, g)
            }
            masked_entries <- c(masked_entries, paste0(g, ":", sprintf("%.3f", v)))
        }

        # record
        ctype_log$n_masked[log_i] <- length(flipped_genes)
        ctype_log$masked[log_i] <- paste(masked_entries, collapse = "; ")
        ctype_log$masking_status[log_i] <- "masking successful"
    }

    # accumulate this cancer-type's log
    sc_masking_log <- rbind(sc_masking_log, ctype_log)

    # build new event matrix, USING THE MASKED DATA, 
    # by looking up each reference column in the appropriate genomic df
    new_cols <- lapply(colnames(ref_events), function(col) {
        if (grepl("(M)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_muts)) stop(paste0("Column not found in muts: '", col, "'"))
            valid_muts[, col, drop = FALSE]
        } else if (grepl("(Amp)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_amps)) stop(paste0("Column not found in amps: '", col, "'"))
            valid_amps[, col, drop = FALSE]
        } else if (grepl("(Del)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_dels)) stop(paste0("Column not found in dels: '", col, "'"))
            valid_dels[, col, drop = FALSE]
        } else if (grepl("(SV)", col, fixed = TRUE)) {
            if (!col %in% colnames(valid_svs)) stop(paste0("Column not found in svs: '", col, "'"))
            valid_svs[, col, drop = FALSE]
        } else {
            stop(paste0("Column '", col, "' has no recognized suffix — expected (M), (Amp), (Del), or (SV)"))
        }
    })
    new_events <- do.call(cbind, new_cols)

    # sanity check colnames are identical to reference
    if (!identical(colnames(new_events), colnames(ref_events))) {
        stop(paste0("[", ctype, "] colname mismatch between compiled and reference events"))
    }

    # write output
    out_path <- file.path(events_out_dir, paste0(ctype, "_events_sc_masked.csv"))
    write.csv(new_events, out_path, row.names = TRUE, quote = FALSE)
    cat(paste0("Wrote ", nrow(new_events), " samples x ", ncol(new_events), " events to ", out_path, "\n"))
}

# persist masking log
if (any(duplicated(sc_masking_log$SAMPLE_ID))) {
    stop("sc_masking_log contains duplicate SAMPLE_ID entries: ",
         paste(unique(sc_masking_log$SAMPLE_ID[duplicated(sc_masking_log$SAMPLE_ID)]), collapse = ", "))
}
write.csv(sc_masking_log, file.path(genie_results_dir, "sc_masking_log.csv"), row.names = FALSE, quote = TRUE)

################################################################################

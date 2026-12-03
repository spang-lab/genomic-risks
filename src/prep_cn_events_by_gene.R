# this script calls CNA events by gene across all MSK-CHORD samples that have the necessary data available
# to that end, first we retrieve genomic coordinates for genes assayed on MSK-IMPACT341 and later
# then, all unique segment breakpoints are enumerated and annotated with genes and chromosomal regions (p/q/centromer)
# then, binary matrices of samples x breakpoints for both amplifications and deletions are created, where entries are 1 if bp altered in sample and 0 otherwise
# then, binary matrices of samples x genes for both amps and dels are created, where entries are 1 if samples fulfill necessary conditions in breakpoint matrices and 0 otherwise
# saved to file are the samples x gene matrices alongside a breakpoint annotation/metadata table and a table of MSK-IMPACT341 genes annotated with hg19 coordinates and old-new HGNC symbol mapping

##### set up environment
################################################################################

# clear wd 
rm(list = ls())

# load packages
library(GenomicRanges)
library(biomaRt)

# source helpers
source("src/helpers.R")

# load patient and sample metadata
patients <- read.delim("data/chord/data_clinical_patient.txt", comment.char = "#")
samples <- read.delim("data/chord/data_clinical_sample.txt", comment.char = "#")

# load .seg file previously annotated with LabelSeg
seg <- read.csv("data/prepped/chord/labeled_seg.csv")

# load UCSC genome browser's cytoband table
chr_bands <- read.delim("data/misc/cytoBand.txt", header = FALSE)
colnames(chr_bands) <- c("chrom", "chromStart", "chromEnd", "name", "gieStain")

# load list of genes assayed on MSK-IMPACT341 panel (and therefore assayed for all MSK-CHORD samples)
panel_lines <- readLines("data/misc/data_gene_panel_impact341.txt", warn = FALSE)
gene_list_line <- grep("^gene_list:", panel_lines, value = TRUE)
core_genes <- sub("^gene_list:\\s*", "", gene_list_line)
core_genes <- sort(unlist(strsplit(core_genes, "\t", fixed = TRUE)))

################################################################################

##### retrieve genomic coordinates for MSK-IMPACT genes
################################################################################

# set reference database
mart <- useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl", GRCh=37)

# set data to be retrieved
attrs <- c("ensembl_gene_id","hgnc_symbol","chromosome_name","start_position","end_position")

# find hits for HGNCs
gene_map <- getBM(attributes=attrs, filters="hgnc_symbol", values=core_genes, mart=mart)

# remove hits from noncanonical chromosomes
gene_map <- gene_map[gene_map$chromosome_name %in% c(as.character(1:22), "X") &
           !is.na(gene_map$start_position) & !is.na(gene_map$end_position), ]

# the gene list provided by cBioPortal uses current HGNC symbols but since we want to retrieve hg19 coordinates, 
# the target db sometimes uses "outdated" symbols from our perspective and can't retrieve coords for these cases
# so we need to identify those cases, get their previously used HGNC symbols and check again with these

# init cols to record input/mapped symbol, initially successful cases have the same value for both
gene_map$current_hgnc_symbol <- gene_map$hgnc_symbol
gene_map$hg19_mapped_symbol <- gene_map$hgnc_symbol

# find retrieval failures
found <- unique(gene_map$hgnc_symbol)
missing <- setdiff(core_genes, found)

# iterate over them to re-attempt retrieval with previous symbols
for (m in missing) {
    # retrieve previous symbols
    ps <- hgnc_prev_symbols(m)
    # re-retrieve with all previous symbols
    missing_map <- getBM(attributes=attrs, filters="hgnc_symbol", values=ps, mart=mart)
    # remove hits from noncanonical chromosomes
    missing_map <- missing_map[missing_map$chromosome_name %in% c(as.character(1:22), "X") &
            !is.na(missing_map$start_position) & !is.na(missing_map$end_position), ]
    # check if unambiguous result returned, add to existing record if so
    if (nrow(missing_map) == 1) {
        missing_map$current_hgnc_symbol <- m
        missing_map$hg19_mapped_symbol <- missing_map$hgnc_symbol
        gene_map <- rbind(gene_map, missing_map)
    } else {
        stop(paste0("attempted retrieval by previous HGNC symbol for ", m, ", ambiguous result retrieved"))
    }
}

# reorder rows by current hgnc symbol
gene_map <- gene_map[order(gene_map$current_hgnc_symbol), ]

# reformat df
gene_map <- gene_map[, c("ensembl_gene_id", "current_hgnc_symbol", "hg19_mapped_symbol", "chromosome_name", "start_position", "end_position")]

# sanity checks
if (length(core_genes) != nrow(gene_map)) {stop("Not a valid 1:1 map from IMPACT genes to ENSEMBL")}
if (!all(core_genes %in% gene_map$current_hgnc_symbol)) {stop("Not all IMPACT genes were mapped to ENSEMBL")}
if (any(is.na(gene_map))) {stop("Some invalid info retrieved for IMPACT genes")}

# write to file
write.csv(gene_map, file = "data/prepped/chord/gene_mapping.csv", row.names = FALSE)

################################################################################

##### create df of unique breakpoints with annotations
################################################################################

# get all MSK-CHORD sample IDs
all_samples <- sort(unique(samples$SAMPLE_ID))

# check which at least row in the .seg data
samples_in_seg <- all_samples %in% seg$ID
cat(paste0(length(all_samples), " samples available\n",
           length(which(samples_in_seg)), " (", round(length(which(samples_in_seg))/length(all_samples), 4)*100, "%) of which have labelseg-adjusted CN data available", "\n"))

# subset data for valid samples
valid_samples <- sort(all_samples[which(all_samples %in% seg$ID)])
seg <- seg[which(seg$ID %in% valid_samples), ]

# get all unique breakpoints by concatenating chromosome and every BP start/end
unique_breakpoints <- sort(unique(c(paste0(seg$chrom, ":", seg$loc.start), paste0(seg$chrom, ":", seg$loc.end))))

# order them correctly
unique_breakpoints <- unique_breakpoints[order(match(sub(":.*","", unique_breakpoints), c(as.character(1:22), "X")), as.integer(sub(".*:","", unique_breakpoints)))]

# initialise annotation df
ub_annotations <- data.frame(chr = sub(":.*","", unique_breakpoints), pos = as.integer(sub(".*:","", unique_breakpoints)), stringsAsFactors = FALSE)
ub_annotations$bp_id <- paste0("chr", ub_annotations$chr, "-", ave(ub_annotations$chr, ub_annotations$chr, FUN = seq_along))

# sanity checking chromosome identifiers between ensembl and IMPACT
if (!identical(sort(unique(gene_map$chromosome_name)), sort(unique(ub_annotations$chr)))) {stop("Non-identical sets of chromosome IDs between ENSEMBL and CHORD")}

# make GR object with all breakpoints
ub_gr <- GRanges(seqnames = ub_annotations$chr, ranges = IRanges(ub_annotations$pos, ub_annotations$pos), bp_id = ub_annotations$bp_id)

# make GR object for gene extents
genes_gr <- GRanges(seqnames = gene_map$chromosome_name, ranges = IRanges(gene_map$start_position, gene_map$end_position), gene = gene_map$current_hgnc_symbol)

# find overlaps
hits <- findOverlaps(ub_gr, genes_gr, ignore.strand=TRUE, type = "any")

# reformat to one annotation per breakpoint, add to annotation df
bp_map <- rep(NA_character_, length(ub_gr))
ov <- split(mcols(genes_gr)$gene[subjectHits(hits)], queryHits(hits))
bp_map[as.integer(names(ov))] <- vapply(ov, \(g) paste(unique(g), collapse=";"), character(1))
ub_annotations$gene <- bp_map

# manual fix for STAG2/SH2D1A map - they get both mapped to bps chrX-361 to chrX-365 but in UCSC GB these are only covered by SH2D1A and STAG2 ends just before them
ub_annotations$gene[which(ub_annotations$gene == "STAG2;SH2D1A")] <- "SH2D1A"

# sanity checks
if (!all(core_genes %in% ub_annotations$gene)) {stop("breakpoint annotation not successful for all genes")}
if (any(grepl(";", ub_annotations$gene, fixed = TRUE), na.rm = TRUE)) {stop("multi-gene breakpoint label(s) remain after manual fix")}

# make GR object for chromosomal region extents
chr_bands$chrom <- gsub("chr", "", chr_bands$chrom)
regions_gr <- GRanges(seqnames = chr_bands$chrom, ranges = IRanges(chr_bands$chromStart + 1, chr_bands$chromEnd), name = chr_bands$name, stain = chr_bands$gieStain)

# find overlaps
hits <- findOverlaps(ub_gr, regions_gr, ignore.strand=TRUE, type = "any")

# the annotation below assumes each breakpoint maps to exactly one region (in queryHits order), so verify the 1:1 map holds
if (!all(tabulate(queryHits(hits), nbins = length(ub_gr)) == 1L)) {stop("breakpoint to region map is not 1:1")}

# reformat to one annotation per breakpoint, add to annotation df
bp_map_regions <- ifelse(mcols(regions_gr)$stain[subjectHits(hits)] %in% c("acen", "gvar"), "centromer", gsub("[^p-q]+", "", mcols(regions_gr)$name[subjectHits(hits)]))
ub_annotations$region <- bp_map_regions

# sanity checks
if (any(is.na(ub_annotations$region))) {stop("breakpoint annotation not valid for all regions")}
if (!all(ub_annotations$region %in% c("p", "q", "centromer"))) {stop("breakpoint annotation not successful for all regions")}

################################################################################


##### create matrix of samples x breakpoints for both amps and dels
################################################################################

# initialise matrices, one for amps, one for dels
ub_amps <- matrix(nrow = length(valid_samples), ncol = nrow(ub_annotations), data = NA_integer_)
rownames(ub_amps) <- valid_samples; colnames(ub_amps) <- ub_annotations$bp_id
ub_dels <- ub_amps

# make GR object for seg data
seg$label <- as.integer(seg$label)
seg_gr <- GRanges(seqnames = seg$chrom, ranges = IRanges(start = seg$loc.start, end = seg$loc.end), sample = seg$ID, label = seg$label)

# loop over samples
pb <- txtProgressBar(min = 0, max = length(valid_samples), initial = 0, style = 3)
for (s in valid_samples) {

  # get sample-specific seg data
  seg_s <- seg_gr[seg_gr$sample == s]
  # if (length(seg_s) == 0L) {stop("expected at least 1 row for sample in seg data")}

  # find overlaps between breakpoints and seg data
  hits <- findOverlaps(ub_gr, seg_s, ignore.strand = TRUE)
  qh <- queryHits(hits)
  sh <- subjectHits(hits)

  # sanity check that all breakpoints matched uniquely to seg entries
  counts <- tabulate(qh, nbins = length(ub_gr))
  # if (any(counts > 1L)) {stop("expected either 1 or 0 segment hit for each breakpoint, found more")}

  # get breakpoints with exactly one hit
  one_idx <- which(counts == 1L)

  # map breakpoint index to seg interval index (0 for breakpoint not mapped to any interval)
  subject_by_query <- integer(length(ub_gr))
  subject_by_query[one_idx] <- sh[match(one_idx, qh)]

  # get for all matches the breakpoint ID and CN status label
  bp_ids <- ub_gr$bp_id[one_idx]
  labels <- mcols(seg_s)$label[subject_by_query[one_idx]]

  # get matrix indices to map to
  r <- match(s, rownames(ub_amps))
  c <- match(bp_ids, colnames(ub_amps))

  # for each match, if matched a deletion, record in matrix, repeat for amps
  ub_dels[r, c] <- as.integer(labels %in% c(-2L, -1L))
  ub_amps[r, c] <- as.integer(labels %in% c(1L, 2L))

  # update progress bar
  setTxtProgressBar(pb, which(valid_samples == s))

}
close(pb)

# add as sums per breakpoint to annotation df
amp_counts <- colSums(ub_amps == 1L, na.rm = TRUE)
del_counts <- colSums(ub_dels == 1L, na.rm = TRUE)
ub_annotations$n_amps <- unname(amp_counts[match(ub_annotations$bp_id, names(amp_counts))])
ub_annotations$n_dels <- unname(del_counts[match(ub_annotations$bp_id, names(del_counts))])

# write annotation df to file
write.csv(ub_annotations, "data/prepped/chord/cna_breakpoint_annotations.csv", quote = F, row.names = FALSE)

################################################################################


##### create matrix of samples x genes for both amps and dels
################################################################################

# initialise matrices, one for amps, one for dels
core_genes_sorted <- unique(ub_annotations$gene[which(!is.na(ub_annotations$gene))])
gene_amps <- matrix(nrow = length(valid_samples), ncol = length(core_genes_sorted), data = NA_integer_)
rownames(gene_amps) <- valid_samples; colnames(gene_amps) <- core_genes_sorted
gene_dels <- gene_amps

# get mapping of breakpoint IDs to matrix column indices
bp_indices <- setNames(seq_along(colnames(ub_amps)), colnames(ub_amps))

# get mapping of gene IDs to all contained matrix column indices
gene_to_cols <- split(ub_annotations$bp_id, ub_annotations$gene)
gene_to_cols <- gene_to_cols[!is.na(names(gene_to_cols))]
gene_to_cols <- lapply(gene_to_cols, function(ids) unname(bp_indices[ids]))
gene_to_cols <- lapply(gene_to_cols, function(idx) idx[!is.na(idx)])

# the following code makes amplification calls on a gene basis if ALL mapped breakpoints are amplified in a given sample and
# makes deletion calls on a gene bases if ANY mapped breakpoints are deleted in a given sample

# note that in very rare cases, not all ever-observed breakpoints of a given gene
# map to a interval of a sample's seg data. this presumably happens because newer
# IMPACT versions added probes not contained in older versions. another source
# for this phenomenon might be the segmentation algorithm. in 100 random samples,
# I saw the phenomenon of ANY within-gene breakpoint being unmappable
# for 140/44000 (0.3%) of sample x gene combinations, and 
# ALL within-gene breakpoints being unmappable for 1/44000 of sample x gene combinations.
# to avoid dropping samples entirely for this reason, the following code handles these cases as follows:
# for amps, if a gene is only partly unmappable and if all mappable bps are positive, assume
# that the unmappable bps are also amplified, thus making the positive call
# for dels, if a gene is only partly unmappable and if any mappable bps are positive,
# that doesn't matter because the criterion for deletion is only at least one mappable probe anyway
# if the gene is completely unmappable, assume that it is neither amplified nor deleted and make negative calls accordingly

# loop over genes
for (g in core_genes_sorted) {

  # get the contained columns
  cols <- gene_to_cols[[g]]

  # get amplification data of all gene breakpoints 
  A <- ub_amps[, cols, drop = FALSE]

  # in amp data, check for each sample if all breakpoints are NA
  na_all <- rowSums(!is.na(A)) == 0L

  # in amp data, check for each sample if ALL breakpoints that are non-NA are amplified (and that there is at least one non-NA breakpoint)
  all1 <- rowSums(A == 1L, na.rm = TRUE) == rowSums(!is.na(A)) & !na_all

  # for amps of g, prep vector showing binary status per sample or NA if any breakpoints couldn't be mapped
  outA <- integer(length(valid_samples)); outA[] <- 0L
  outA[all1] <- 1L
  outA[na_all] <- 0L

  # write vector to matrix
  gene_amps[, g] <- outA

  # get deletion data of all gene breakpoints 
  D <- ub_dels[, cols, drop = FALSE]

  # in del data, check for each sample if ANY breakpoints are non-NA and deleted
  any1 <- rowSums(D == 1L, na.rm = TRUE) > 0L

  # in del data, check for each sample if all breakpoints are NA
  allna <- rowSums(!is.na(D)) == 0L

  # for dels of g, prep vector showing binary status per sample or NA if all breakpoints couldn't be mapped
  outD <- integer(length(valid_samples)); outD[] <- 0L
  outD[any1] <- 1L
  outD[allna] <- 0L

  # write vector to matrix
  gene_dels[, g] <- outD

}

# write to files
write.csv(gene_amps, "data/prepped/chord/amps_by_genes.csv", row.names = T, quote = F)
write.csv(gene_dels, "data/prepped/chord/dels_by_genes.csv", row.names = T, quote = F)

################################################################################
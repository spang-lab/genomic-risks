# this script calls CNA events by gene across the AACR GENIE samples identified by src/genie/find_samples.R
# that have the necessary data available. it mirrors src/prep_cn_events_by_gene.R, which does the same for
# MSK-CHORD, with no methodological differences
# the IMPACT341 gene-to-hg19-coordinate mapping is not re-derived here; we reuse the one written by the
# MSK-CHORD run so both datasets are called against an identical gene set
# all unique segment breakpoints are enumerated and annotated with genes and chromosomal regions (p/q/centromer)
# then, binary matrices of samples x breakpoints for both amplifications and deletions are created, where entries are 1 if bp altered in sample and 0 otherwise
# then, binary matrices of samples x genes for both amps and dels are created, where entries are 1 if samples fulfill necessary conditions in breakpoint matrices and 0 otherwise
# saved to file are the samples x gene matrices alongside a breakpoint annotation/metadata table

##### set up environment
################################################################################

# clear wd 
rm(list = ls())

# load packages
library(GenomicRanges)

# load matched + unmatched sample metadata
samples_matched <- read.csv("data/prepped/genie/matched_samples_metadata.csv")
samples_unmatched <- read.csv("data/prepped/genie/unmatched_samples_metadata.csv")
samples <- data.frame(SAMPLE_ID = union(samples_matched$SAMPLE_ID, samples_unmatched$SAMPLE_ID))

# load .seg file previously annotated with LabelSeg
seg <- read.csv("data/prepped/genie/labeled_seg.csv")

# load UCSC genome browser's cytoband table
chr_bands <- read.delim("data/misc/cytoBand.txt", header = FALSE)
colnames(chr_bands) <- c("chrom", "chromStart", "chromEnd", "name", "gieStain")

# load the gene mapping df established while preprocessing CHORD
chord_gene_mapping <- read.csv("data/prepped/chord/gene_mapping.csv")

################################################################################

##### create df of unique breakpoints with annotations
################################################################################

# get all GENIE sample IDs identified for the analysis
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
if (!identical(sort(unique(chord_gene_mapping$chromosome_name)), sort(unique(ub_annotations$chr)))) {stop("Non-identical sets of chromosome IDs between ENSEMBL and GENIE")}

# make GR object with all breakpoints
ub_gr <- GRanges(seqnames = ub_annotations$chr, ranges = IRanges(ub_annotations$pos, ub_annotations$pos), bp_id = ub_annotations$bp_id)

# make GR object for gene extents
genes_gr <- GRanges(seqnames = chord_gene_mapping$chromosome_name, ranges = IRanges(chord_gene_mapping$start_position, chord_gene_mapping$end_position), gene = chord_gene_mapping$current_hgnc_symbol)

# find overlaps
hits <- findOverlaps(ub_gr, genes_gr, ignore.strand=TRUE, type = "any")

# reformat to one annotation per breakpoint, add to annotation df
bp_map <- rep(NA_character_, length(ub_gr))
ov <- split(mcols(genes_gr)$gene[subjectHits(hits)], queryHits(hits))
bp_map[as.integer(names(ov))] <- vapply(ov, \(g) paste(unique(g), collapse=";"), character(1))
ub_annotations$gene <- bp_map

# manual fix for STAG2/SH2D1A map
ub_annotations$gene[which(ub_annotations$gene == "STAG2;SH2D1A")] <- "SH2D1A"

# sanity checks
if (!all(chord_gene_mapping$current_hgnc_symbol %in% ub_annotations$gene)) {stop("breakpoint annotation not successful for all genes")}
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
write.csv(ub_annotations, "data/prepped/genie/cna_breakpoint_annotations.csv", quote = F, row.names = FALSE)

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
write.csv(gene_amps, "data/prepped/genie/amps_by_genes.csv", row.names = T, quote = F)
write.csv(gene_dels, "data/prepped/genie/dels_by_genes.csv", row.names = T, quote = F)

################################################################################
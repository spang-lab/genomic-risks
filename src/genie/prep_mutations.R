# this script creates a binary matrix of samples x genes across the AACR GENIE samples identified by
# src/genie/find_samples.R (both the CHORD-matched and the unmatched subset),
# where the entries == 1 if sample has any (at least 1) mutation in gene and 0 otherwise
# before that happens we make sure the HGNC symbols of the original mutation file are up to date

##### set up environment
################################################################################

# clear wd 
rm(list = ls())

# load matched + unmatched sample metadata
samples_matched <- read.csv("data/prepped/genie/matched_samples_metadata.csv")
samples_unmatched <- read.csv("data/prepped/genie/unmatched_samples_metadata.csv")
samples <- data.frame(SAMPLE_ID = union(samples_matched$SAMPLE_ID, samples_unmatched$SAMPLE_ID))

# load original mutation file
muts <- read.delim("data/genie/data_mutations_extended.txt")

# drop non-functional variant classes so only coding/functional mutations are called as events.
# note that Variant_Classification == "Silent" mutations are relatively common
# in MSK-GENIE (~10% of all variants) but very rare in CHORD (<0.1%), which probably
# means that Silent mutations (minus some exceptions) were purposefully masked for the 
# MSK-CHORD release. This filter restores parity between the 2 datasets in that respect
noncoding_classes <- c("Silent", "5'UTR", "3'UTR", "5'Flank", "3'Flank", "Intron", "IGR", "RNA")
muts <- muts[!(muts$Variant_Classification %in% noncoding_classes), ]

# remove GENIE-MSK prefix from sample names, as in find_samples.R
muts$Tumor_Sample_Barcode <- sub("^GENIE-MSK-", "", muts$Tumor_Sample_Barcode)

# load gene mapping
gene_map <- read.csv("data/prepped/chord/gene_mapping.csv")

# get all genes from MSK-IMPACT341 (and therefore contained on newer versions) by their current HGNC symbol
current_hgnc <- gene_map$current_hgnc_symbol

# get outdated HGNC symbols
old_hgnc <- setdiff(gene_map$hg19_mapped_symbol, gene_map$current_hgnc_symbol)
old_hgnc_idx <- match(old_hgnc, gene_map$hg19_mapped_symbol)

# replace outdated symbols in relevant mutation data columns
for (oh in seq_along(old_hgnc)) {
  idx_to_replace <- which(muts$Hugo_Symbol == old_hgnc[oh])
  if (length(idx_to_replace) > 0) {
    cat(paste0("replacing HGNC symbol ", old_hgnc[oh], " with ", gene_map$current_hgnc_symbol[old_hgnc_idx[oh]], "\n"))
    muts$Hugo_Symbol[idx_to_replace] <- gene_map$current_hgnc_symbol[old_hgnc_idx[oh]]
  }
}

################################################################################

##### reformat data into binary matrices for all samples
################################################################################

# subset data for genes on original MSK-IMPACT341
muts_341 <- muts[which(muts$Hugo_Symbol %in% current_hgnc), ]

# subset data for the GENIE samples identified for the analysis
muts_341 <- muts_341[which(muts_341$Tumor_Sample_Barcode %in% samples$SAMPLE_ID), ]

# set factor levels to all samples so that we don't miss samples without any mutation
muts_341$Tumor_Sample_Barcode <- factor(muts_341$Tumor_Sample_Barcode, levels = samples$SAMPLE_ID)

# no RECQL4 mutation is listed for any MSK sample, although it is included in the panel definition.
# the gene is notoriously GC-rich and hard to sequence (see https://omim.org/entry/603780)
# however, MSK-CHORD data does report RECQL4 muts using the same panels
# i'm considering this a technical artifact and that RECQL4 mutations were likely 
# manually removed from AACR GENIE MSK data, on purpose. As long as we're not using 
# and RECQL4-based event definition in the main analysis (confirmed), this is inconsequential 
expected_missing <- "RECQL4"
if(!all(setdiff(current_hgnc, expected_missing) %in% muts_341$Hugo_Symbol)) {stop("not for all gene IDs was a MAF entry found")}

# set factor levels to all IMPACT341 genes so that genes without any mutation still get a zero
# column, keeping the matrix shape identical to the MSK-CHORD one
muts_341$Hugo_Symbol <- factor(muts_341$Hugo_Symbol, levels = sort(current_hgnc))

# create contingency table that counts matches
muts_binary <- xtabs(~ Tumor_Sample_Barcode + Hugo_Symbol, data = muts_341)

# convert to 1/0
muts_binary <- 1L * (muts_binary > 0)      

# sort cols by freq
muts_binary <- muts_binary[, order(colSums(muts_binary), decreasing = T)]

# sort rows
muts_binary <- muts_binary[sort(rownames(muts_binary)), ]

# write to file
write.csv(muts_binary, "data/prepped/genie/muts_by_genes.csv", row.names = T, quote = F)

################################################################################
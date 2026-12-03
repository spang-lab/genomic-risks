# this script creates a binary matrix of samples x genes across MSK-CHORD,
# where the entries == 1 if sample has any (at least 1) mutation in gene and 0 otherwise
# before that happens we update the HGNC symbols of the original mutation file - it seems they use some old symbols from hg19

##### set up environment
################################################################################

# clear wd 
rm(list = ls())

# load sample metadata
samples <- read.delim("data/chord/data_clinical_sample.txt", comment.char = "#")

# load original mutation file
muts <- read.delim("data/chord/data_mutations.txt")

# drop non-functional variant classes so only coding/functional mutations are called as events
noncoding_classes <- c("Silent", "5'UTR", "3'UTR", "5'Flank", "3'Flank", "Intron", "IGR", "RNA")
muts <- muts[!(muts$Variant_Classification %in% noncoding_classes), ]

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

# subset data for the MSK-CHORD samples
muts_341 <- muts_341[which(muts_341$Tumor_Sample_Barcode %in% samples$SAMPLE_ID), ]

# set factor levels to all samples so that we don't miss samples without any mutation
muts_341$Tumor_Sample_Barcode <- factor(muts_341$Tumor_Sample_Barcode, levels = samples$SAMPLE_ID)

# sanity check if all genes have at least 1 entry
if(!all(current_hgnc %in% muts_341$Hugo_Symbol)) {stop("not for all gene IDs was a MAF entry found")}

# create contingency table that counts matches
muts_binary <- xtabs(~ Tumor_Sample_Barcode + Hugo_Symbol, data = muts_341)

# convert to 1/0
muts_binary <- 1L * (muts_binary > 0)      

# sort cols by freq
muts_binary <- muts_binary[, order(colSums(muts_binary), decreasing = T)]

# sort rows
muts_binary <- muts_binary[sort(rownames(muts_binary)), ]

# write to file
write.csv(muts_binary, "data/prepped/chord/muts_by_genes.csv", row.names = T, quote = F)

################################################################################
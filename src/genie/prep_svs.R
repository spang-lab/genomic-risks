# this script calls two specific SV/fusion events across patients:
# 1. TMPRSS2-ERG fusion (relevant in prostate cancer, calling if SV file Site1 == TMPRSS2 & Site2 == ERG or vice versa)
# 2. ALK fusions (relevant in lung cancer, calling if any of the 2 sites in SV file == ALK)
# according to cases_sv.txt, all samples were assayed for SVs, so that we can assign 0s for all samples negative for above conditions

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load matched + unmatched sample metadata
samples_matched <- read.csv("data/prepped/genie/matched_samples_metadata.csv")
samples_unmatched <- read.csv("data/prepped/genie/unmatched_samples_metadata.csv")
samples <- data.frame(SAMPLE_ID = union(samples_matched$SAMPLE_ID, samples_unmatched$SAMPLE_ID))
rownames(samples) <- samples$SAMPLE_ID

# load original SV/fusion data
sv <- read.delim("data/genie/data_sv.txt")

# remove GENIE-MSK prefix from sample names, as in find_samples.R
sv$Sample_Id <- sub("^GENIE-MSK-", "", sv$Sample_Id)

# load gene mapping (needed to update some HGNC symbols)
gene_map <- read.csv("data/prepped/chord/gene_mapping.csv")

# get outdated HGNC symbols
old_hgnc <- setdiff(gene_map$hg19_mapped_symbol, gene_map$current_hgnc_symbol)
old_hgnc_idx <- match(old_hgnc, gene_map$hg19_mapped_symbol)

# replace outdated symbols in relevant sv data columns
for (oh in seq_along(old_hgnc)) {
  idx_to_replace <- which(sv$Site1_Hugo_Symbol == old_hgnc[oh])
  if (length(idx_to_replace) > 0) {
    # cat(paste0("replacing HGNC symbol ", old_hgnc[oh], " with ", gene_map$current_hgnc_symbol[old_hgnc_idx[oh]], "\n"))
    sv$Site1_Hugo_Symbol[idx_to_replace] <- gene_map$current_hgnc_symbol[old_hgnc_idx[oh]]
  }
  idx_to_replace <- which(sv$Site2_Hugo_Symbol == old_hgnc[oh])
  if (length(idx_to_replace) > 0) {
    # cat(paste0("replacing HGNC symbol ", old_hgnc[oh], " with ", gene_map$current_hgnc_symbol[old_hgnc_idx[oh]], "\n"))
    sv$Site2_Hugo_Symbol[idx_to_replace] <- gene_map$current_hgnc_symbol[old_hgnc_idx[oh]]
  }
}

####################################################################################################

##### call events
####################################################################################################

# prep samples x events matrix
sv_events <- data.frame(matrix(ncol = 2, nrow = nrow(samples), data = 0))
colnames(sv_events) <- c("v::ALK (SV)", "TMPRSS2::ERG (SV)")
rownames(sv_events) <- sort(samples$SAMPLE_ID)

# subset sv data for the GENIE samples identified for the analysis
sv <- sv[which(sv$Sample_Id %in% samples$SAMPLE_ID), ]

# check ALK fusion condition and set positive samples to 1
alk_fusions <- sv[(sv$Site1_Hugo_Symbol == "ALK") | (sv$Site2_Hugo_Symbol == "ALK"), ]
sv_events[unique(alk_fusions$Sample_Id), "v::ALK (SV)"] <- 1

# check TMPRSS2-ERG fusion condition and set positive samples to 1
te_fusions <- sv[
  (sv$Site1_Hugo_Symbol == "TMPRSS2" & sv$Site2_Hugo_Symbol == "ERG") |
  (sv$Site1_Hugo_Symbol == "ERG" & sv$Site2_Hugo_Symbol == "TMPRSS2"),
]
sv_events[unique(te_fusions$Sample_Id), "TMPRSS2::ERG (SV)"] <- 1

# reorder based on frequency
sv_events <- sv_events[, order(colSums(sv_events), decreasing = TRUE)]

# write to file
write.csv(sv_events, file = "data/prepped/genie/sv_events.csv")

####################################################################################################
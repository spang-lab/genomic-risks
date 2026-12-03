
## this script runs labelSeg (Zhao & Baudis 2024, https://doi.org/10.1093/bib/bbad541)
## on the segmented CN data of GENIE samples matched and unmatched to MSK-CHORD patients

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load labelSeg
library(labelSeg)

# load GENIE data
genie_seg <- read.delim("data/genie/data_cna_hg19.seg")

# remove GENIE-MSK prefix from sample names, as in find_samples.R
genie_seg$ID <- sub("^GENIE-MSK-", "", genie_seg$ID)

# load matched + unmatched samples metadata
samples_matched <- read.csv("data/prepped/genie/matched_samples_metadata.csv")
samples_unmatched <- read.csv("data/prepped/genie/unmatched_samples_metadata.csv")
all_sample_ids <- union(samples_matched$SAMPLE_ID, samples_unmatched$SAMPLE_ID)

# subset seg file for these samples
genie_seg <- genie_seg[which(genie_seg$ID %in% all_sample_ids), ]

####################################################################################################


##### execute labelseg
####################################################################################################

# run labelSeg with default params with hg19/GRCh37 as reference genome
labeled.seg <- labelseg(data=genie_seg, genome="hg19")

# sanity checks on the output
if (nrow(labeled.seg) != nrow(genie_seg)) stop("labelseg output missing rows")
if (length(unique(labeled.seg$ID)) != length(unique(genie_seg$ID))) stop("labelSeg output missing sample IDs")

# annotate if CN data available
samples_matched$CN_DATA_AVAILABLE <- ifelse(samples_matched$SAMPLE_ID %in% labeled.seg$ID, TRUE, FALSE)
samples_unmatched$CN_DATA_AVAILABLE <- ifelse(samples_unmatched$SAMPLE_ID %in% labeled.seg$ID, TRUE, FALSE)

# write to file
write.csv(labeled.seg, "data/prepped/genie/labeled_seg.csv", quote = F, row.names = F)
write.csv(samples_matched, "data/prepped/genie/matched_samples_metadata.csv", row.names = FALSE)
write.csv(samples_unmatched, "data/prepped/genie/unmatched_samples_metadata.csv", row.names = FALSE)

####################################################################################################
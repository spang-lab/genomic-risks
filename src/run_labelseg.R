
## this script runs labelSeg (Zhao & Baudis 2024, https://doi.org/10.1093/bib/bbad541)
## on MSK-CHORD's segmented CN data

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load labelSeg
library(labelSeg)

# load chord data
chord_seg <- read.delim("data/chord/data_cna_hg19.seg")

####################################################################################################


##### execute labelseg
####################################################################################################

# run labelSeg with default params with hg19/GRCh37 as reference genome
labeled.seg <- labelseg(data=chord_seg, genome="hg19")

# sanity checks on the output
if (nrow(labeled.seg) != nrow(chord_seg)) stop("labelseg output missing rows")
if (length(unique(labeled.seg$ID)) != length(unique(chord_seg$ID))) stop("labelSeg output missing sample IDs")

# write to file
write.csv(labeled.seg, "data/prepped/chord/labeled_seg.csv", quote = F, row.names = F)

####################################################################################################
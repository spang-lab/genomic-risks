# this script takes the original evidence data from CIViC and parses them
# so that molecular features and therapies can be mapped to MSK-CHORD
# it also establishes (through manual curation) a mapping between CIViC disease codes, MSK-CHORD's CANCER_TYPE labels and ONCOTREE codes

##### set up environment
####################################################################################################

# clear wd
rm(list = ls())

# load parsing helpers
source("src/helpers.R")

# load original CIViC data
civic <- read.delim("data/misc/01-Jul-2026-AcceptedAndSubmittedClinicalEvidenceSummaries.tsv")

# load list of genes assayed on MSK-IMPACT341 panel (and therefore assayed for all MSK-CHORD samples)
panel_lines <- readLines("data/misc/data_gene_panel_impact341.txt", warn = FALSE)
gene_list_line <- grep("^gene_list:", panel_lines, value = TRUE)
valid_genes <- sub("^gene_list:\\s*", "", gene_list_line)
valid_genes <- sort(unlist(strsplit(valid_genes, "\t", fixed = TRUE)))

# load sample metadata
samples <- read.delim("data/chord/data_clinical_sample.txt", comment.char = "#")

# load prepared MSK-CHORD treatment data
post_seq_treatment <- read.csv("data/prepped/chord/post_seq_treatment_total_days.csv", check.names = FALSE, row.names = 1)

# load CNA breakpoint annotations (needed to make MHN event IDs)
bp_annos <- read.csv("data/prepped/chord/cna_breakpoint_annotations.csv")

####################################################################################################


##### establish a mapping between CIViC disease labels, CHORD's CANCER_TYPEs (defines corresponding MHN) and CHORD's ONCOTREE codes (defines "eligible" patient subsets)
####################################################################################################

# RULES:
# - if a civic label can be unambiguously matched 1:1 to a CHORD CANCER_TYPE (e.g., "Lung Non-small Cell Carcinoma" == "Non-Small Cell Lung Cancer"), the civic label will be mapped to (i.e., association will be evaluated on) all patients with ONCOTREE codes that were mapped to the CANCER_TYPE by MSK
# - if a civic label is more narrow than a CHORD CANCER_TYPE (e.g., "Lung Adenocarcinoma" is a subtype of "Non-Small Cell Lung Cancer"), the civic label will be mapped to (i.e., association will be evaluated on) those patients that, to the best of my knowledge, have the best-matching ONCOTREE code or a child node thereof
# - if a civic label comprises in principle all cancer types in CHORD (e.g., "Solid Tumor"), we map here to each of the 5 cancer types, but this mapping won't get used later because we require hypotheses to be cancer-type-specific before considering them for Cox fitting
# - if a civic label includes and is more general than a CHORD CANCER_TYPE but does not map to others (e.g., "Lung Cancer" == "Non-Small Cell Lung Cancer" + other lung cancers), association will be evaluated on all patients with ONCOTREE codes that were mapped to the included CANCER_TYPE by MSK
# - for breast cancer only: if civic label specifies receptor status (e.g, "Her2-receptor Positive Breast Cancer"), the status will be recorded at the end of the oncotree_codes string as " (HER2[+/-/?]_HR[+/-/?])" and used to subset patients accordingly. Other rules apply normally for rest of label
# - for prostate cancer only: if civic label specifies castration resistance, I chose to evaluate the label without it as MSK-CHORD does not allow stratifying for that
disease_mapping <- as.data.frame(matrix(byrow = TRUE, ncol = 3, dimnames = list(NULL, c("civic_label", "chord_label", "oncotree_codes")), data = c(
  "Lung Non-small Cell Carcinoma",            "Non-Small Cell Lung Cancer", "from_chord_label",
  "Colorectal Cancer",                        "Colorectal Cancer",          "from_chord_label",
  "Cancer",                                   "all",                        "all",
  "Breast Cancer",                            "Breast Cancer",              "from_chord_label",
  "",                                         "all",                        "all",
  "Lung Adenocarcinoma",                      "Non-Small Cell Lung Cancer", "LUAD",
  "Her2-receptor Positive Breast Cancer",     "Breast Cancer",              "from_chord_label (HER2+_HR?)",
  "Prostate Cancer",                          "Prostate Cancer",            "from_chord_label",
  "Pancreatic Cancer",                        "Pancreatic Cancer",          "from_chord_label",
  "Solid Tumor",                              "all",                        "all",
  "Lung Cancer",                              "Non-Small Cell Lung Cancer", "from_chord_label",
  "Pancreatic Adenocarcinoma",                "Pancreatic Cancer",          "PAAD",
  "Castration-resistant Prostate Carcinoma",  "Prostate Cancer",            "from_chord_label",
  "Pancreatic Ductal Adenocarcinoma",         "Pancreatic Cancer",          "PAAD",
  "Estrogen-receptor Positive Breast Cancer", "Breast Cancer",              "from_chord_label (HER2?_HR+)",
  "Lung Squamous Cell Carcinoma",             "Non-Small Cell Lung Cancer", "LUSC",
  "Colorectal Adenocarcinoma",                "Colorectal Cancer",          "COADREAD,COAD,READ",
  "Colon Cancer",                             "Colorectal Cancer",          "from_chord_label",
  "Triple-receptor Negative Breast Cancer",   "Breast Cancer",              "from_chord_label (HER2-_HR-)",
  "Her2-receptor Negative Breast Cancer",     "Breast Cancer",              "from_chord_label (HER2-_HR?)",
  "Colon Adenocarcinoma",                     "Colorectal Cancer",          "COAD",
  "Breast Secretory Carcinoma",               "Breast Cancer",              "JSCB",
  "Rectum Cancer",                            "Colorectal Cancer",          "READ",
  "Pancreatic Carcinoma",                     "Pancreatic Cancer",          "from_chord_label",
  "Lung Carcinoma",                           "Non-Small Cell Lung Cancer", "from_chord_label",
  "Prostate Adenocarcinoma",                  "Prostate Cancer",            "PRAD",
  "Prostate Carcinoma",                       "Prostate Cancer",            "from_chord_label",
  "Pancreatic Ductal Carcinoma",              "Pancreatic Cancer",          "PAAD",
  "Breast Carcinoma",                         "Breast Cancer",              "from_chord_label",
  "Pancreatic Endocrine Carcinoma",           "Pancreatic Cancer",          "PANET",
  "Colon Carcinoma",                          "Colorectal Cancer",          "from_chord_label",
  "Breast Adenocarcinoma",                    "Breast Cancer",              "BRCA",
  "Adenosquamous Lung Carcinoma",             "Non-Small Cell Lung Cancer", "LUAS",
  "Solid Tumors, Advanced",                   "all",                        "all",
  "Carcinoma",                                "all",                        "all",
  "Estrogen-receptor Negative Breast Cancer", "Breast Cancer",              "from_chord_label (HER2?_HR-)"
)))

# for cases where all ONCOTREE codes of a CANCER_TYPE are applicable, find these and annotate explicitly
for (dm in 1:nrow(disease_mapping)) {
  oc <- disease_mapping[dm, "oncotree_codes"]
  if (grepl("from_chord_label", oc)) {
    oc_split <- strsplit(oc, " ")[[1]]
    ct <- disease_mapping[dm, "chord_label"]
    ct_idx <- which(samples$CANCER_TYPE == ct)
    if (length(ct_idx) >= 1) {
      actual_ocs <- paste0(sort(unique(samples$ONCOTREE_CODE[ct_idx])), collapse = ",")
      if (length(oc_split) == 2) {
        actual_ocs <- paste0(actual_ocs, " ", oc_split[2])
        disease_mapping[dm, "oncotree_codes"] <- actual_ocs
      } else if (length(oc_split) == 1) {
        disease_mapping[dm, "oncotree_codes"] <- actual_ocs
      } else {stop("oncotree_codes format not as expected")}
    } else {stop(paste0("CANCER_TYPE ", ct, " not listed in sample metadata"))}
  }
}

# write to file
write.csv(disease_mapping, file = "data/prepped/disease_mapping.csv", row.names = FALSE)

####################################################################################################

##### annotate CIViC entries (if possible) with corresponding (potential) MHN events, MSK-CHORD cancer type and treatment labels
####################################################################################################

# ===== a note on HGNC symbol usage: =====
# MSK-CHORD uses some outdated HGNC symbols (probably because they use hg19 as reference genome) e.g., in their mutation/CNA files (in the original downloadable files, on the web cBioPortal actually shows the current symbols)
# There are about 10 of these which have other current symbols. 
# I manually checked CIViC and found that they seem to be using current symbols, I could not find any entry for outdated ones
# For example, https://civicdb.org/evidence/7440/summary "correctly" uses PRKN which MSK-CHORD originally calls PARK2 (see https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/HGNC:8607)
# Since we bring CHORD data on current symbols when prepping mutation/CNA data, we do not have to make any adjustments within this script

# define mappable CIViC variant concepts and their MSK counterparts (all CIViC variant concepts that are assayed and testable with MSK-IMPACT)
# this mapping is done according to https://civic.readthedocs.io/en/latest/model/variants/name.html, with the following modifications:
# - In CIViC, Under/Overexpression are strictly defined as expression change without knowledge of the causative genomic variant, but in the sense of a testable hypothesis we map them here to deletions/amplifications respectively
# - "Gain" is not a term officially recognised by CIViC but it does appear in the db, so analogous to "Loss" amounting to either deletion or (inactivating) mutation we map it here to either amplification or (activating) mutation
# - "Gain/Loss-of-function" is strictly defined as a sequence variants that enhance/diminish protein function. Formally that would mean checking SNV variants for pathogenicity and checking CNAs for their impact on expression levels but we define them here simply as mutated or amplified/deleted
variant_map <- data.frame(civic_variant = c("Mutation", "Fusion", "Deletion", "Underexpression", "Loss", "Loss-of-function", "Amplification", "Overexpression", "Gain", "Gain-of-function"),
                          msk_variant = c("(M)", "(SV)", "(Del)", "(Del)", "(M) OR (Del)", "(M) OR (Del)", "(Amp)", "(Amp)", "(M) OR (Amp)", "(M) OR (Amp)"))

# manually set sv/fusion products valid for parsing (meaning they were called in MSK-CHORD data)
valid_sv <- c("v::ALK", "TMPRSS2::ERG")

# get all treatment labels available in CHORD data
valid_treatments <- colnames(post_seq_treatment)
vt_lowercase <- tolower(valid_treatments)

# initialise new cols to be annotated
civic$mhn_events <- NA_character_
civic$civic_variants <- NA_character_
civic$mp_parse_status <- NA_character_
civic$CANCER_TYPE <- NA_character_
civic$ONCOTREE_CODE <- NA_character_
civic$AGENT <- NA_character_
civic$AGENT_INTERACTION <- NA_character_

# iterate over civic evidence elements
for (i in seq_len(nrow(civic))) {

  # skip entries that describe associations specifically for germline variants
  if (civic$variant_origin[i] %in% c("Rare Germline", "Common Germline")) {
    civic$mp_parse_status[i] <- "germline variant, skipping"
    next
  }

  # skip associations that aren't prognostic or predictive
  if (!civic$evidence_type[i] %in% c("Prognostic", "Predictive")) {
    civic$mp_parse_status[i] <- "non-prognostic/predictive evidence type, skipping"
    next
  }

  # try to parse molecular profile
  mp_parsing <- parse_civic_molecular_profile(mp_string = civic$molecular_profile[i], valid_genes = valid_genes, valid_variants = variant_map, bp_annos = bp_annos, valid_sv = valid_sv)

  # record result. civic_variants comes back only on a successful parse, and keeps which CIViC
  # concept each event stands for - several of them are proxies rather than literal translations
  civic$mhn_events[i] <- mp_parsing$result
  civic$mp_parse_status[i] <- mp_parsing$status
  if (!is.null(mp_parsing$civic_variants)) civic$civic_variants[i] <- mp_parsing$civic_variants

  # now try to parse disease label - must be transferrable to MSK-CHORD cancer type labels according to disease_mapping
  dl <- civic$disease[i]
  if (dl %in% disease_mapping$civic_label) {
    d_idx <- which(disease_mapping$civic_label == dl)
    civic$CANCER_TYPE[i] <- disease_mapping$chord_label[d_idx]
    civic$ONCOTREE_CODE[i] <- disease_mapping$oncotree_codes[d_idx]
  }

  # now try to parse treatment labels - must match (according to prep_chord_treatment.R and without respect to case) treatment labels in MSK-CHORD data
  # if multiple treatments only partially match CHORD labels:
  #   - if they have a "Combination" relationship, we consider the whole treatment unmatchable to MSK-CHORD
  #   - if they have a "Substitutes" relationship, we remove unmatchable labels as option but keep the overall treatment
  # skipping entries with other relationship types
  if (civic$therapies[i] != "") {
    tls <- trimws(tolower(strsplit(civic$therapies[i], ",")[[1]]))
    if (length(tls) == 1) {
      if (tls %in% vt_lowercase) {
        t_idx <- which(vt_lowercase == tls)
        civic$AGENT[i] <- valid_treatments[t_idx]
      } 
    } else if (length(tls) > 1) {
      if (civic$therapy_interaction_type[i] %in% c("Combination", "Substitutes")) {
        t_idx <- match(tls, vt_lowercase)
        if (any(is.na(t_idx))) {
          if (civic$therapy_interaction_type[i] == "Substitutes") {
            t_idx <- t_idx[which(!is.na(t_idx))]
            if (length(t_idx) > 1) {
              civic$AGENT[i] <- paste0(sort(valid_treatments[t_idx]), collapse = ",")
              civic$AGENT_INTERACTION[i] <- "Substitutes"
            } else if (length(t_idx) == 1) {
                civic$AGENT[i] <- valid_treatments[t_idx]
                civic$AGENT_INTERACTION[i] <- NA_character_
            } else {
                civic$AGENT[i] <- NA_character_
                civic$AGENT_INTERACTION[i] <- NA_character_      
            }
          } else {
              civic$AGENT[i] <- NA_character_
              civic$AGENT_INTERACTION[i] <- NA_character_
          }
        } else {
            if (length(t_idx) > 1) {
              civic$AGENT[i] <- paste0(sort(valid_treatments[t_idx]), collapse = ",")
              civic$AGENT_INTERACTION[i] <- civic$therapy_interaction_type[i]
            } else if (length(t_idx) == 1) {
                civic$AGENT[i] <- valid_treatments[t_idx]
                civic$AGENT_INTERACTION[i] <-NA_character_
            } else {
                civic$AGENT[i] <- NA_character_
                civic$AGENT_INTERACTION[i] <- NA_character_      
            }
        }
      } else {
        # warning("skipped unexpected therapy interaction type in CIViC")
      }
    }
  } 
}

# filter for evidence items where MP parsing was successful ...
civic_mapped <- civic[which(civic$mp_parse_status == "success"), ]

# ... and for entries that could be mapped to a CHORD CANCER_TYPE
civic_mapped <- civic_mapped[which(!is.na(civic_mapped$CANCER_TYPE)), ]

# ... and for entries that are either prognostic (no treatment interaction) or predictive with a mappable treatment
civic_mapped <- civic_mapped[which(!is.na(civic_mapped$AGENT) | (civic_mapped$therapies == "" & civic_mapped$evidence_type == "Prognostic")), ]

# add col in which relevant items are concatenated to make unique "context" labels
civic_mapped$context_label <- paste0(civic_mapped$ONCOTREE_CODE, "_with_", civic_mapped$mhn_events, "_on_", civic_mapped$AGENT, "_by_", civic_mapped$AGENT_INTERACTION)

# flag entries that are duplicates in the sense that the MSK-CHORD mapping defines the exact same patient subset on the same treatment and the same mhn events
civic_mapped$context_label_dup <- duplicated(civic_mapped$context_label)

# remove those duplicate entries - NOTE THAT THESE DUPLICATES ARE NO DUPLICATES IN CIVIC, THEY HAVE MULTIPLE ENTRIES THERE USUALLY BECAUSE MULTIPLE PAPERS DESCRIBE THE SAME ASSOCIATION
civic_mapped <- civic_mapped[which(!civic_mapped$context_label_dup), ]

# subset for relevant columns
civic_mapped <- civic_mapped[, c("CANCER_TYPE", "ONCOTREE_CODE", "mhn_events", "civic_variants", "AGENT", "AGENT_INTERACTION", "evidence_id", "evidence_type", "evidence_direction", "significance", "citation_id")]

# write to file
write.csv(civic_mapped, file = "data/prepped/civic_annotated.csv", row.names = FALSE)

####################################################################################################
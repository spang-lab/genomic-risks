# this script turns the Cox fits produced by src/cox_analysis.R into the numbers and figures the
# manuscript reports. it refits nothing: it reads that script's outputs and summarises/plots them.
#
# this script reports OS results only.
#
# layout: numbers are computed in the analysis and peripheral results sections, while the sections
# after them only print, write and draw:
#
#   set up env          paths, libraries, inputs
#   conventions         user params and lookup, no logic
#   helpers             analysis, formatting, drawing primitives
#   analysis            one row per item fitted and the two figures' tables: prognostic and
#                       predictive, each ordered by cancer type and EID
#   peripheral results  summarising supplementary results not shown in figures
#   console report      printing supplementary results to the console
#   persisting          writing the derived columns back onto the results table
#   figures             one table figure per evidence type

##### set up env
####################################################################################################

# clean env
rm(list = ls())

# load libraries and the repo's shared helpers, for parse_subtypes()
library(survival)
source("src/helpers.R")

# read what src/cox_analysis.R wrote, and write the figures back beside it
in_dir <- "results/misc/cox"
out_dir <- in_dir
results_all <- read.csv(file.path(in_dir, "civic_results_wide.csv"))
gating <- read.csv(file.path(in_dir, "civic_gating_df.csv"))
fit_store <- readRDS(file.path(in_dir, "civic_fit_store.rds"))

# only consider OS results
results <- results_all[results_all$outcome == "OS", ]
gating <- gating[gating$outcome == "OS", ]

# load CIVIC evidence items, once annotated, once original
civic <- read.csv("data/prepped/civic_annotated.csv")
civic_source <- read.delim("data/misc/01-Jul-2026-AcceptedAndSubmittedClinicalEvidenceSummaries.tsv")
civic$evidence_status <- civic_source$evidence_status[match(civic$evidence_id,
                                                            civic_source$evidence_id)]
stopifnot(!anyNA(civic$evidence_status))

# the MSK-CHORD sample table, to say which subtypes of a cancer type an item was tested on
samples <- read.delim("data/chord/data_clinical_sample.txt", skip = 4)

####################################################################################################

##### conventions
####################################################################################################

# mapping CIViC's effect direction terms to implied HR up/down:
# prognostic items can be Poor/Better outcome - main effect HR up/down respectively
# predictive itemns can be Sensitivity/Response or Resistance - implying not a main 
# effect direction independent on treatment but an interaction effect with treatment.
# directions are set here, shown in the figures' Dir. column and written to the results table.
# all six directional terms are mapped because all six enter the loop, but Reduced Sensitivity and
# Adverse Response carry one item each and neither survives the feasibility gate, so in practice
# only the first four are ever read
expected_direction <- c("Poor Outcome" = "up",
                        "Better Outcome" = "down",
                        "Sensitivity/Response" = "down",
                        "Resistance" = "up",
                        "Reduced Sensitivity" = "up",
                        "Adverse Response" = "up")

# figures print every hazard ratio whose adjusted p is below alpha in bold
alpha <- 0.05

# the supplementary results summaries are diagnostics, not hypotheses, 
# so they are read on unadjusted p-values
peripheral_alpha <- 0.05

# the peripheral direction check only counts items whose event presence hazard ratio is at least
# this far from 1 on the log scale, i.e. outside 0.905-1.105: an effect closer to 1 has no direction
# worth comparing
direction_min_log_hr <- 0.1

# the three estimands every figure carries, in the order their columns appear. `present` is the one
# that tests the item's own claim; the other two ask whether MHN's notion of event risk carries
# the same signal in the same patients. `term` is the coefficient each is read off, before the
# ":treated" that a predictive fit appends
estimands <- data.frame(
  key = c("present", "high_risk", "score"),
  encoding = c("discrete", "discrete", "score"),
  term = c("riskpresent", "riskhigh_risk", "risk"))

# broad cancer type color and name mapping
type_colours <- c(bowel = "#E69F00", breast = "#56B4E9", lung = "#009E73",
                  pancreas = "#CC79A7", prostate = "#D55E00")
type_display <- c(bowel = "Colorectal", breast = "Breast", lung = "Lung",
                  pancreas = "Pancreas", prostate = "Prostate")
civic_to_internal <- c("Colorectal Cancer" = "bowel", "Breast Cancer" = "breast",
                       "Non-Small Cell Lung Cancer" = "lung", "Pancreatic Cancer" = "pancreas",
                       "Prostate Cancer" = "prostate")

# manual rename of one MHN event for figure purposes - UCSC GB is ambiguous to which arm/region this locus belongs to
event_relabel <- c("CCNE1/19centromer (Amp)" = "CCNE1/19q (Amp)")

# set number of characters that treatment agents are abbreviated to if necessary
agent_prefix <- 4

# a footnote is anchored to one cell: an evidence item (the row) and a column name from the figure's
# layout (the column). notes are numbered per figure in reading order, and two cells carrying the
# same text share one number. add a line to `manual_notes` to footnote anything the tables cannot
# derive; subtype restrictions and over-long agent lists generate their own notes in
# prepare_figure_data().

# one footnote: its item, the column of its cell and its text
note <- function(hyp_id, column, text) {
  stopifnot(is.numeric(hyp_id), length(column) == 1, nzchar(text))
  data.frame(hyp_id = as.integer(hyp_id), column = column, text = text)
}

# nothing needs a hand-written note at the moment; add lines here when something does, e.g.
#   manual_notes <- rbind(manual_notes, note(1234, "event", "..."))
manual_notes <- data.frame(hyp_id = integer(0), column = character(0), text = character(0))

# define footnote texts for CIViC variant concepts whose MSK event is only a proxy for 
# what the item actually asserts.this follows the defined mapping in src/civic_parsing.R
proxy_note <- c(
  "Overexpression" = "CIViC stated overexpression, we tested amplification as proxy",
  "Underexpression" = "CIViC stated underexpression, we tested deletion as proxy",
  "Gain" = "CIViC stated gain, we tested amplification or mutation as proxy",
  "Gain-of-function" = "CIViC stated gain-of-function, we tested amplification or mutation as proxy",
  "Loss" = "CIViC stated loss, we tested deletion or mutation as proxy",
  "Loss-of-function" = "CIViC stated loss-of-function, we tested deletion or mutation as proxy")
direct_variants <- c("Mutation", "Fusion", "Amplification", "Deletion")

# one manual relabel for an entry's agent list to display less characters. A footnote notes
# which agents were actually defined by CIViC
agent_relabel <- c("6441" = "Immunotherapy")

# define footnote texts for evidence items without acceptance status and where item concluded
# that evidence did not support association
note_text <- c(
  submitted = "CIViC EID status: submitted",
  unsupported = "CIViC stated that available evidence was not in support of the putative association")

# figure appearance. the two hues the hazard ratio cells use
up_hue <- "#B2182B"; down_hue <- "#2166AC"
ink <- "#1a1a19"; muted <- "#4a4a48"; rule <- "#d9d8d4"

# how far each tinted block is blended towards white
chip_tint <- 0.25

# cell colour saturates below this adjusted p. intensity is linear in -log10(q)
q_cap <- 1e-3

# figure geometry, in millimetres. a figure is a full PLOS page wide, with every text in Arial at 8 pt,
# the PLOS minimum. the table is as wide as its columns' contents need, and starts after a strip on the
# left that leaves src/assemble_plos_figures.R room for a panel letter. the page is as tall as its rows
# and notes need. src/cox_example_panels.R sizes Fig 3's top panels to what the prognostic page
# (398 pt) leaves of 8.25 in, so a change to that page's height has to be matched there
font_family <- "Arial"
base_pt <- 8
fig_width <- 7.5 * 25.4                  # 190.5 mm
margin <- 2                           # at the top, right and bottom
left_mm <- 6                           # the left margin, room for a panel letter
line_mm <- base_pt * 25.4 / 72 * 1.18  # one line of text
row_mm <- line_mm + 1.1               # one item's row
head_gap <- 1.0                         # between the header's rule and the first row
block_gap <- 1.8                         # between the rows of two cancer types
foot_gap <- 3.5                         # between the last row and the footer
gutter <- 1.0                         # gap between a cell fill and the next column
pad <- 0.6                         # text inset from a column edge
chip_mm <- 3.2                         # the cancer type chip

####################################################################################################

##### helpers (local, only for this script), analysis
####################################################################################################

# an estimand's coefficient: main effect if prognostic, interaction with treatment if predictive
estimand_term <- function(key, prognostic) {
  base <- estimands$term[match(key, estimands$key)]
  ifelse(prognostic, base, paste0(base, ":treated"))
}

# the id under which a fit is stored, as src/cox_analysis.R composed it
fit_id_of <- function(hyp_id, encoding) paste(hyp_id, encoding, "OS", sep = "__")

# an estimand's 95% confidence interval, read off the summary of its stored fit
estimand_ci <- function(fit_id, term) {
  f <- fit_store[[fit_id]]
  if (is.null(f)) return(c(NA_real_, NA_real_))
  ci <- summary(f)$conf.int
  if (!(term %in% rownames(ci))) return(c(NA_real_, NA_real_))
  unname(ci[term, c("lower .95", "upper .95")])
}

# how many patients contributed treated person-time (at most one treated interval per patient)
n_on_treatment <- function(fit_id) {
  f <- fit_store[[fit_id]]
  if (is.null(f) || is.null(f$model$treated)) return(NA_integer_)
  sum(f$model$treated == 1)
}

# the ONCOTREE codes an item was tested on: empty when the item covers every subtype its broad cancer
# type has in MSK-CHORD, otherwise the codes it was restricted to. this is what separates items that
# look like duplicates, e.g. lung KRAS on LUAD only versus on all of NSCLC
subtypes_by_cancer_type <- lapply(split(samples$ONCOTREE_CODE, samples$CANCER_TYPE),
                                  function(x) sort(unique(x)))
subtype_codes <- function(hyp_id) {
  i <- match(hyp_id, civic$evidence_id)
  codes <- sort(parse_subtypes(civic$ONCOTREE_CODE[i])$oncotree)
  if (setequal(codes, subtypes_by_cancer_type[[civic$CANCER_TYPE[i]]])) "" else
    paste(codes, collapse = ", ")
}

# the receptors a breast item pins down; "?" in CIViC's tag means unspecified, not negative
subtype_receptor <- function(hyp_id) {
  rec <- parse_subtypes(civic$ONCOTREE_CODE[match(hyp_id, civic$evidence_id)])$receptors
  if (is.null(rec)) return("")
  stated <- strsplit(sub("^receptor_status:", "", rec), "_", fixed = TRUE)[[1]]
  paste(stated[grepl("[+-]$", stated)], collapse = ", ")
}

#' Schoenfeld residual test of a stored fit, one row per coefficient
#'
#' `cox.zph()` aggregates a factor's levels into one row by default, which would merge `present` and
#' `high_risk` into one `risk` row; `terms = FALSE` keeps them apart.
#'
#' @param fit_id Character scalar, the id of a fit in `fit_store`.
#'
#' @return Data frame of `fit_id`, `coefficient`, `chisq`, `df`, `p` and `rising`, the sign of the
#'   slope of the scaled Schoenfeld residuals against transformed time: `TRUE` means the log hazard
#'   ratio grows over follow-up, `FALSE` that the effect attenuates. `NULL` if the test fails or warns.
zph_by_coefficient <- function(fit_id) {
  f <- fit_store[[fit_id]]
  z <- tryCatch(cox.zph(f, terms = FALSE), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(z)) return(NULL)
  tbl <- z$table
  rising <- vapply(rownames(tbl), function(nm) {
    if (nm == "GLOBAL" || !(nm %in% colnames(z$y))) return(NA)
    unname(coef(lm(z$y[, nm] ~ z$x))[2] > 0)
  }, logical(1))
  data.frame(fit_id = fit_id, coefficient = rownames(tbl), chisq = tbl[, "chisq"],
             df = tbl[, "df"], p = tbl[, "p"], rising = rising)
}

####################################################################################################

##### helpers, formatting
####################################################################################################

# table text for a hazard ratio, its interval, an adjusted p, a p, a count and a direction arrow
fmt_hr <- function(x) ifelse(is.na(x), "-", sprintf("%.2f", x))
fmt_ci <- function(lo, hi) ifelse(is.na(lo), "", sprintf("(%.2f-%.2f)", lo, hi))
fmt_q <- function(q) ifelse(is.na(q), "-", ifelse(q < 0.001, "<0.001", sprintf("%.3f", q)))
fmt_p <- function(p) ifelse(is.na(p), "-", ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
fmt_n <- function(n) ifelse(is.na(n), "-", format(n, big.mark = ",", trim = TRUE))
arrow <- function(expected) ifelse(expected == "up", "↑", "↓")

# a genomic event's printed name; a composite is collapsed on the part it shares,
# e.g. "SMAD4 (M or 18q Del)"
event_label <- function(m) {
  atoms <- trimws(strsplit(m, " OR ", fixed = TRUE)[[1]])
  atoms <- ifelse(atoms %in% names(event_relabel), event_relabel[atoms], atoms)
  if (length(atoms) == 1) return(unname(atoms))
  locus <- sub(" \\(.*$", "", atoms); type <- sub("^.*\\((.*)\\)$", "\\1", atoms)
  gene <- sub("/.*$", "", locus); arm <- ifelse(grepl("/", locus), sub("^[^/]*/", "", locus), "")
  if (length(unique(gene)) == 1)
    return(sprintf("%s (%s)", gene[1], paste(trimws(paste(arm, type)), collapse = " or ")))
  if (length(unique(type)) == 1) return(sprintf("%s (%s)", paste(gene, collapse = "/"), type[1]))
  paste(atoms, collapse = " or ")
}

# an agent list in lower case: "/" joins substitutes, " + " a combination; `prefix` cuts each name
agent_label <- function(a, interaction = NA, prefix = NA) {
  parts <- tolower(trimws(strsplit(a, ",", fixed = TRUE)[[1]]))
  if (!is.na(prefix)) parts <- substr(parts, 1, prefix)
  paste(parts, collapse = if (isTRUE(interaction == "Combination")) " + " else "/")
}

####################################################################################################

##### helpers, drawing
####################################################################################################

# a figure is drawn in millimetres: the plot region is the whole page, so x and y are millimetres from
# its bottom left corner, and widths are measured in millimetres too. its columns are a layout data
# frame (see the figures section) with one row per column:
#   col    the name a note or a draw call refers to
#   head   the header
#   align  "left", "right" or "centre", for the header and the cells alike
#   left   the column's left edge
#   width  its width, the gutter to the next column included

# blend a colour towards white; f is the fraction of white, so f = 0 is the pure hue
tint <- function(hex, f) { r <- col2rgb(hex); rgb(t(255 - (255 - r) * (1 - f)), maxColorValue = 255) }

# where on the colour ramp an adjusted p falls: 0 at q = 1, 1 below q_cap, linear in -log10(q)
q_alpha <- function(q) if (is.na(q)) 0 else if (q < q_cap) 1 else max(0, log10(q) / log10(q_cap))

# a hazard ratio cell's fill: hue by the direction of the effect, intensity by the adjusted p
q_fill <- function(hr, q, max_tint = 0.60) {
  if (is.na(hr)) return("#ffffff")
  tint(if (hr > 1) up_hue else down_hue, 1 - q_alpha(q) * max_tint)
}

# the width of the widest of some strings, in mm, on the open device
mm <- function(s, font = 1) if (length(s)) max(strwidth(s, units = "inches", font = font)) * 25.4 else 0

# a string broken into lines no wider than width_mm, at spaces
wrap_mm <- function(s, width_mm) {
  out <- character(0); line <- ""
  for (word in strsplit(s, " ", fixed = TRUE)[[1]]) {
    longer <- if (nzchar(line)) paste(line, word) else word
    if (nzchar(line) && mm(longer) > width_mm) { out <- c(out, line); line <- word } else line <- longer
  }
  c(out, line)
}

# draw a string into a column at height y, aligned as the column is; returns the string's width
put <- function(lay, col, y, s, font = 1, colour = ink, shift = 0) {
  if (!nzchar(s)) return(invisible(0))
  k <- match(col, lay$col)
  x <- switch(lay$align[k], left = lay$left[k] + pad, right = lay$left[k] + lay$width[k] - gutter - pad,
              centre = lay$left[k] + (lay$width[k] - gutter) / 2)
  text(x + shift, y, s, adj = c(c(left = 0, right = 1, centre = 0.5)[[lay$align[k]]], 0.5),
       col = colour, font = font)
  invisible(mm(s, font))
}

# a background block spanning one column of the row centred on y
fill_cell <- function(lay, col, y, colour) {
  k <- match(col, lay$col)
  rect(lay$left[k], y - row_mm / 2, lay$left[k] + lay$width[k] - gutter, y + row_mm / 2,
       col = colour, border = NA)
}

####################################################################################################

##### analysis
####################################################################################################

# from the items that reached the feasibility gate to one table per evidence type, ordered by cancer
# type and EID. nothing is printed or drawn here.

# the items that reached the feasibility gate. the ones skipped before it never reach a figure
gated <- unique(gating$hyp_id)

# per-item annotation, kept on every row downstream so the figures need no further joins
ann <- data.frame(
  hyp_id = civic$evidence_id,
  evidence_type = civic$evidence_type,
  cancer_type = civic$CANCER_TYPE,
  event = civic$mhn_events,
  agent = civic$AGENT,
  significance = civic$significance,
  direction = civic$evidence_direction,
  interaction = civic$AGENT_INTERACTION,
  status = civic$evidence_status,
  variants = civic$civic_variants,
  expected = unname(expected_direction[civic$significance]))
ann <- ann[ann$hyp_id %in% gated, ]

# `civic_variants` is a comma-joined SET of concepts, not an expression: unlike `mhn_events` it does
# not use " OR "/" AND ", and it does not say which gene each concept came from. every concept an
# item carries must be one this script knows how to describe, so that one added upstream surfaces
# here rather than silently going unfootnoted
variants_of <- function(v) strsplit(v, ", ", fixed = TRUE)
stopifnot(all(unlist(variants_of(ann$variants)) %in% c(names(proxy_note), direct_variants)))

#' Assemble the item table from the discrete and the score fit of every item
#'
#' A prognostic item is read on the main effects of event presence and risk, a predictive one on
#' their interactions with treatment.
#'
#' @return Data frame with one row per item: its annotation, the hazard ratio and p of the
#'   `present`, `high_risk` and `score` estimands, the patient counts
#'   `n_patients`, `n_absent` (the score cohort) and `n_on_tx`, the allocation and exclusion tests,
#'   and the subtype and receptor restrictions.
assemble_item_table <- function() {

  d <- results[results$risk_mode == "discrete", ]
  s <- results[results$risk_mode == "score", ]
  stopifnot(setequal(d$hyp_id, s$hyp_id), !anyDuplicated(d$hyp_id))
  s <- s[match(d$hyp_id, s$hyp_id), ]

  x <- merge(ann, d[, c("hyp_id", "n_patients", "n_events",
                        "alloc_or", "alloc_fisher_p", "excl_or", "excl_fisher_p",
                        "present_main_hr", "present_main_p", "present_int_hr", "present_int_p",
                        "high_risk_main_hr", "high_risk_main_p",
                        "high_risk_int_hr", "high_risk_int_p")], by = "hyp_id")

  # a prognostic item is read on the main effects, a predictive one on the interactions
  prog <- x$evidence_type == "Prognostic"
  x$prognostic <- prog
  x$present_hr <- ifelse(prog, x$present_main_hr, x$present_int_hr)
  x$present_p <- ifelse(prog, x$present_main_p, x$present_int_p)
  x$high_risk_hr <- ifelse(prog, x$high_risk_main_hr, x$high_risk_int_hr)
  x$high_risk_p <- ifelse(prog, x$high_risk_main_p, x$high_risk_int_p)
  sm <- s[match(x$hyp_id, s$hyp_id), ]
  x$score_hr <- ifelse(prog, sm$score_main_hr, sm$score_int_hr)
  x$score_p <- ifelse(prog, sm$score_main_p, sm$score_int_p)

  # the score cohort is the part of the same patients without the genomic event, so its size is the
  # one the score estimand rests on and differs from n_patients, which belongs to the discrete fit
  x$n_absent <- sm$n_patients
  x$n_on_tx <- vapply(fit_id_of(x$hyp_id, "discrete"), n_on_treatment, integer(1))

  x$subtype <- vapply(x$hyp_id, subtype_codes, character(1))
  x$receptor <- vapply(x$hyp_id, subtype_receptor, character(1))
  x
}

# confidence intervals, read off the stored fits
add_confidence_intervals <- function(x) {
  for (i in seq_len(nrow(estimands))) {
    key <- estimands$key[i]
    ids <- fit_id_of(x$hyp_id, estimands$encoding[i])
    terms <- estimand_term(key, x$prognostic)
    ci <- t(vapply(seq_len(nrow(x)), function(j) estimand_ci(ids[j], terms[j]), numeric(2)))
    x[[paste0(key, "_lo")]] <- ci[, 1]
    x[[paste0(key, "_hi")]] <- ci[, 2]
  }
  x
}

# multiple testing, over every item fitted and before any subsetting
adjust_p_values <- function(x) {
  for (key in estimands$key)
    x[[paste0(key, "_q")]] <- p.adjust(x[[paste0(key, "_p")]], method = "BH")
  x
}

# run the pipeline
tab <- adjust_p_values(add_confidence_intervals(assemble_item_table()))

# the figures' two tables, one per evidence type, each ordered by cancer type, in the order the
# figures' legend lists them, and then by EID
order_items <- function(y)
  y[order(match(unname(civic_to_internal[y$cancer_type]), names(type_display)), y$hyp_id), ]
figure_tables <- list(prognostic = order_items(tab[tab$evidence_type == "Prognostic", ]),
                      predictive = order_items(tab[tab$evidence_type == "Predictive", ]))

#' Annotate the fit table of src/cox_analysis.R with everything this script derives
#'
#' NOTE: the result OVERWRITES civic_results_wide.csv. Re-running src/cox_analysis.R reverts it to
#' the un-annotated form, so the two scripts have to be run in that order.
#'
#' @return `results_all` with `expected`, the adjusted p-values and `n_on_tx` added. The table has
#'   one row per fit, so an item's `expected` lands on both of its encodings, while an adjusted p is
#'   filled only on the encoding that estimated it. PFS rows, if any, keep the derived columns empty.
annotate_results <- function() {
  out <- results_all
  per_item <- data.frame(
    expected = tab$expected,
    present_q = tab$present_q, high_risk_q = tab$high_risk_q, score_q = tab$score_q,
    n_on_tx = tab$n_on_tx)
  i <- ifelse(out$outcome == "OS", match(out$hyp_id, tab$hyp_id), NA_integer_)
  for (nm in names(per_item)) out[[nm]] <- per_item[[nm]][i]

  # an adjusted p belongs to the fit that estimated it, as the hazard ratios already do
  discrete <- out$risk_mode == "discrete"
  out$present_q[!discrete] <- NA_real_
  out$high_risk_q[!discrete] <- NA_real_
  out$score_q[discrete] <- NA_real_
  out$n_on_tx[!discrete] <- NA_integer_
  out
}
results_annotated <- annotate_results()

#' Prepare the labels and footnotes of one figure
#'
#' This is data preparation, not drawing: the number of footnotes decides the page height, so the
#' numbering has to be settled before the figure's device is opened. Notes come from subtype
#' restrictions, from agent lists too wide for their column (shortened in place), from CIViC's
#' curation status and proxied variant concepts, and from `manual_notes`. They are numbered together
#' in reading order, and cells with identical text share one number. Measuring text needs an open
#' device.
#'
#' @param d Data frame of the figure's items, in row order.
#' @param cols Character vector of the figure's columns, left to right.
#'
#' @return A list of `d` (with labels, block starts and agent text added), `marks` (the footnote
#'   marks per row and column), `notes` (the note texts in number order) and `predictive`.
prepare_figure_data <- function(d, cols) {

  d$ct_key <- unname(civic_to_internal[d$cancer_type])
  d$label <- vapply(d$event, event_label, character(1))

  # whether a row opens a new cancer type's block of rows, which the figure sets apart by a gap
  d$new_block <- c(FALSE, d$ct_key[-1] != d$ct_key[-nrow(d)])
  predictive <- nrow(d) > 0 && all(d$evidence_type == "Predictive")

  # an item whose profile mixes several CIViC concepts, at least one of them a proxy, would take a
  # footnote naming a concept without being able to say which gene it applies to, because
  # `civic_variants` keeps the set and not its pairing with genes. no such item has ever reached a
  # figure - three exist and all are filtered or gated out - so stop rather than print a note that
  # cannot be read correctly. fixing it means recording the gene/concept pairing upstream
  ambiguous <- vapply(variants_of(d$variants), function(v)
    length(unique(v)) > 1 && any(v %in% names(proxy_note)), logical(1))
  if (any(ambiguous))
    stop("evidence item(s) ", paste(d$hyp_id[ambiguous], collapse = ", "), " carry several CIViC ",
         "variant concepts including a proxied one, so a proxy footnote cannot say which gene it ",
         "applies to. Record the gene/concept pairing in civic_variants before showing these.")

  # every automatic rule appends (hyp_id, column, text) rows here
  auto <- manual_notes[0, ]
  add <- function(i, column, text) auto <<- rbind(auto, note(d$hyp_id[i], column, text))

  # what the agent cell shows. the column is as wide as the widest single agent, so a list wider than
  # that is cut to fixed-length prefixes, a relabelled item shows its class name, and either way the
  # full list is footnoted. measuring needs an open device, so the caller opens one first
  d$agent_text <- ""
  if (predictive) {
    full <- mapply(agent_label, d$agent, d$interaction, USE.NAMES = FALSE)
    relabel <- unname(agent_relabel[as.character(d$hyp_id)])
    room <- mm(full[!grepl(",", d$agent, fixed = TRUE) & is.na(relabel)])
    for (i in seq_len(nrow(d))) {
      if (!is.na(relabel[i])) {
        d$agent_text[i] <- relabel[i]
        add(i, "agent", full[i])
      } else if (mm(full[i]) <= room) {
        d$agent_text[i] <- full[i]
      } else {
        d$agent_text[i] <- agent_label(d$agent[i], d$interaction[i], prefix = agent_prefix)
        add(i, "agent", full[i])
      }
    }
  }

  for (i in seq_len(nrow(d))) {
    # what CIViC restricted the item to: ONCOTREE codes, a receptor status, or both
    named <- c(d$subtype[i], d$receptor[i])
    named <- named[nzchar(named)]
    if (length(named))
      add(i, "cancer", sprintf("tested on %s only, as per CIViC statement",
                               paste(named, collapse = ", ")))

    # how far CIViC's own curation has got, and whether it concluded the literature supports the
    # association at all. an unsupported item is still read on the direction its significance
    # implies, so the note is the only thing that says CIViC disagrees
    if (d$status[i] == "submitted") add(i, "dir", note_text[["submitted"]])
    if (d$direction[i] == "Does Not Support") add(i, "dir", note_text[["unsupported"]])

    # a concept the MSK event only proxies
    for (v in variants_of(d$variants[i])[[1]])
      if (v %in% names(proxy_note)) add(i, "event", proxy_note[[v]])
  }

  # number the notes in reading order: down the rows, and left to right within a row
  nts <- rbind(auto, manual_notes[manual_notes$hyp_id %in% d$hyp_id, ])
  bad <- setdiff(nts$column, cols)
  if (length(bad)) stop("footnote anchored to unknown column(s): ", paste(bad, collapse = ", "))
  nts <- nts[order(match(nts$hyp_id, d$hyp_id), match(nts$column, cols)), ]
  texts <- unique(nts$text)
  nts$number <- match(nts$text, texts)

  # one mark string per (row, column), e.g. " 1,2)". numbers are assigned by a note's first
  # appearance anywhere in the figure, so within a cell they are sorted before being printed
  marks <- matrix("", nrow = nrow(d), ncol = length(cols), dimnames = list(NULL, cols))
  for (r in seq_len(nrow(d))) for (cc in cols) {
    k <- sort(unique(nts$number[nts$hyp_id == d$hyp_id[r] & nts$column == cc]))
    if (length(k)) marks[r, cc] <- sprintf(" %s)", paste(k, collapse = ","))
  }

  list(d = d, marks = marks, notes = texts, predictive = predictive)
}

####################################################################################################

##### peripheral results
####################################################################################################

# the summaries that appear on no figure. computed here, printed in the console report.

periph <- list()

#' Summarise the hazard ratios of the adjustment covariates over the fits of one evidence type
#'
#' Read off the discrete fits only: each item also has a score fit, but that one sits on the
#' subset without the genomic event, so pooling the two would widen every range for a reason that
#' has nothing to do with the covariate. P-values are unadjusted.
#'
#' @param arm Character scalar, the evidence type.
#'
#' @return Data frame with one row per cancer type and covariate term: the number of fits, the
#'   median, lowest and highest hazard ratio and the number of fits with p < `peripheral_alpha`.
#'   `NULL` without fits.
covariate_effects <- function(arm) {
  fits <- results[results$risk_mode == "discrete" & results$evidence_type == arm, ]
  if (!nrow(fits)) return(NULL)
  long <- do.call(rbind, lapply(seq_len(nrow(fits)), function(i) {
    cf <- summary(fit_store[[fits$fit_id[i]]])$coefficients
    nm <- rownames(cf)[!grepl("^risk|^treated$|:treated$", rownames(cf))]
    data.frame(cancer_type = fits$cancer_type[i], term = nm, hr = cf[nm, "exp(coef)"],
               p = cf[nm, "Pr(>|z|)"])
  }))
  key <- paste(long$cancer_type, long$term, sep = "\r")
  out <- do.call(rbind, lapply(unique(key), function(k) {
    v <- long[key == k, ]
    data.frame(cancer_type = v$cancer_type[1], term = v$term[1], n = nrow(v),
               med = median(v$hr), lo = min(v$hr), hi = max(v$hr),
               n_sig = sum(v$p < peripheral_alpha))
  }))
  out[order(match(out$cancer_type, names(civic_to_internal)), out$term), ]
}
periph$covariates <- list(
  Prognostic = covariate_effects("Prognostic"),
  Predictive = covariate_effects("Predictive"),
  n_items = c(Prognostic = sum(tab$evidence_type == "Prognostic"),
              Predictive = sum(tab$evidence_type == "Predictive")))

# proportional hazards
# five quantities per evidence type: the omnibus test of each encoding's model, and the three
# estimands present, high risk and risk score. a predictive fit is read on the interaction, so both
# arms contribute exactly one coefficient per quantity and the counts are directly comparable
# between them.
zph_all <- do.call(rbind, lapply(results$fit_id, zph_by_coefficient))
zph_all <- merge(zph_all, results[, c("fit_id", "evidence_type", "risk_mode")], by = "fit_id")

ph_quantities <- data.frame(
  label = c("GLOBAL (discrete)", "GLOBAL (score)", "genomic event present", "high risk", "risk score"),
  encoding = c("discrete", "score", "discrete", "discrete", "score"),
  key = c(NA, NA, "present", "high_risk", "score"),
  # an omnibus test over every coefficient has no single direction to report
  directional = c(FALSE, FALSE, TRUE, TRUE, TRUE))

periph$ph <- do.call(rbind, lapply(c("Prognostic", "Predictive"), function(arm) {
  do.call(rbind, lapply(seq_len(nrow(ph_quantities)), function(i) {
    q <- ph_quantities[i, ]
    wanted <- if (is.na(q$key)) "GLOBAL" else estimand_term(q$key, arm == "Prognostic")
    z <- zph_all[zph_all$evidence_type == arm & zph_all$risk_mode == q$encoding &
                 zph_all$coefficient == wanted, ]
    sig <- z[!is.na(z$p) & z$p < peripheral_alpha, ]
    data.frame(arm = arm, quantity = q$label,
               attempted = sum(results$evidence_type == arm & results$risk_mode == q$encoding),
               ran = nrow(z), sig = nrow(sig), directional = q$directional,
               med_chisq_df = if (nrow(sig)) median(sig$chisq / sig$df) else NA_real_,
               rising = sum(sig$rising, na.rm = TRUE),
               falling = sum(!sig$rising, na.rm = TRUE))
  }))
}))

# treatment allocation and prior-treatment exclusion
# the items with a Fisher p < peripheral_alpha; `enriched`: the genomic event is more common in `group`
bias_rows <- function(or_col, p_col, group) {
  hit <- which(!is.na(tab[[p_col]]) & tab[[p_col]] < peripheral_alpha)
  if (!length(hit)) return(NULL)
  data.frame(hyp_id = tab$hyp_id[hit], event = tab$event[hit], group = group,
             or = tab[[or_col]][hit], p = tab[[p_col]][hit],
             enriched = tab[[or_col]][hit] > 1)
}
periph$bias <- rbind(bias_rows("alloc_or", "alloc_fisher_p", "treated"),
                     bias_rows("excl_or", "excl_fisher_p", "prior-treatment-excluded"))
periph$bias <- periph$bias[order(periph$bias$hyp_id, periph$bias$group), ]
periph$bias_tested <- sum(!is.na(tab$alloc_fisher_p)) + sum(!is.na(tab$excl_fisher_p))

# direction of the risk score versus event presence
# does the risk score point the same way as event presence? both are read on the estimands the
# figures show: the main effect for a prognostic item, the interaction for a predictive one. only
# items whose presence hazard ratio clears direction_min_log_hr enter. the score hazard ratio is
# compared on its sign alone, without a threshold or a test: it is per 0.1 of score, so the same
# threshold would not mean the same thing for it
stopifnot(!anyNA(tab$present_hr), !anyNA(tab$score_hr))
periph$direction <- do.call(rbind, lapply(c("Prognostic", "Predictive", "All"), function(arm) {
  y <- if (arm == "All") tab else tab[tab$evidence_type == arm, ]
  clears <- abs(log(y$present_hr)) >= direction_min_log_hr
  data.frame(arm = arm, items = nrow(y), clear = sum(clears),
             same = sum(clears & sign(log(y$score_hr)) == sign(log(y$present_hr))))
}))

####################################################################################################

##### console report
####################################################################################################

# formats what the analysis and peripheral results sections computed. nothing here calculates
# anything.

# print an underlined title
heading <- function(title) cat(sprintf("\n%s\n%s\n", title, strrep("-", nchar(title))))

cat(sprintf("\n%s\nCIViC hypotheses tested by Cox regression - OS\n%s\n",
            strrep("=", 98), strrep("=", 98)))

heading("Adjustment covariates")
cat("  Hazard ratios read off the discrete fits only, since the score fit of the same item sits on\n")
cat("  the subset without the genomic event. p-values are unadjusted.\n")
for (arm in c("Prognostic", "Predictive")) {
  cv <- periph$covariates[[arm]]
  cat(sprintf("\n  %s fits (%d items)\n", arm, periph$covariates$n_items[arm]))
  cat(sprintf("      %-27s %-24s %6s  %-17s %s\n",
              "cancer type", "covariate", "median", "range", sprintf("p<%.2g", peripheral_alpha)))
  for (i in seq_len(nrow(cv)))
    cat(sprintf("      %-27s %-24s %6.3f  [%6.3f - %6.3f]  %2d/%d\n",
                cv$cancer_type[i], cv$term[i], cv$med[i], cv$lo[i], cv$hi[i], cv$n_sig[i], cv$n[i]))
}

heading("Proportional hazards")
cat("  cox.zph per coefficient (terms = FALSE), so a factor's levels are tested separately and each\n")
cat("  evidence type contributes exactly one coefficient per quantity. Predictive fits are read on\n")
cat("  the treatment interactions. 'rising' means the log hazard ratio grows over follow-up.\n")
for (arm in c("Prognostic", "Predictive")) {
  ph <- periph$ph[periph$ph$arm == arm, ]
  cat(sprintf("\n  %s fits\n", arm))
  for (i in seq_len(nrow(ph))) {
    tail_txt <- if (is.na(ph$med_chisq_df[i])) "" else
      sprintf("   median chisq/df %5.2f%s", ph$med_chisq_df[i],
              if (ph$directional[i]) sprintf("  (%d rising, %d falling)",
                                             ph$rising[i], ph$falling[i]) else "")
    cat(sprintf("      %-19s ran %3d/%-3d   significant %3d/%-3d%s\n",
                ph$quantity[i], ph$ran[i], ph$attempted[i], ph$sig[i], ph$ran[i], tail_txt))
  }
}

heading("Treatment allocation and prior-treatment exclusion")
cat(sprintf("  Fisher exact tests, defined for predictive items only. %d of %d reach p < %.2g.\n",
            nrow(periph$bias), periph$bias_tested, peripheral_alpha))
cat("  Odds ratios are conditional MLEs; above 1 the genomic event is more common in the named group.\n\n")
for (i in seq_len(nrow(periph$bias)))
  cat(sprintf("      For EID %-6d %s is %s in %s patients (OR = %.2f, P = %s)\n",
              periph$bias$hyp_id[i], periph$bias$event[i],
              if (periph$bias$enriched[i]) "enriched" else "depleted",
              periph$bias$group[i], periph$bias$or[i], fmt_p(periph$bias$p[i])))

heading("Direction of the risk score versus event presence")
cat(sprintf("  Items whose presence hazard ratio has |log HR| >= %.2g (outside %.3f-%.3f),\n",
            direction_min_log_hr, exp(-direction_min_log_hr), exp(direction_min_log_hr)))
cat("  and how many of their risk score hazard ratios point the same way. Signs only, no test.\n\n")
for (i in seq_len(nrow(periph$direction)))
  cat(sprintf("      %-11s %2d of %2d items clear it, %2d of those in the same direction\n",
              periph$direction$arm[i], periph$direction$clear[i], periph$direction$items[i],
              periph$direction$same[i]))

####################################################################################################

##### persisting what this script derived
####################################################################################################

write.csv(results_annotated, file.path(out_dir, "civic_results_wide.csv"), row.names = FALSE)
heading("Outputs")
cat(sprintf("  civic_results_wide.csv rewritten with %d derived columns: %s\n",
            ncol(results_annotated) - ncol(results),
            paste(setdiff(names(results_annotated), names(results)), collapse = ", ")))
cat("  re-running src/cox_analysis.R reverts them, so run that first and this second.\n")

####################################################################################################

##### figures
####################################################################################################

# one figure per evidence type: a table of its items, each on one line, in one block of rows per cancer
# type, under a header and above a footer with the colour key, the cancer types, the caption and the notes.
# the predictive table has the agents as a column of their own and prints no adjusted p beside the
# hazard ratios, which keeps it within the page; bold and the cell colour still carry the adjusted p.
# every column is as wide as its contents, measured on a throwaway device of the figure's own kind

check_font(font_family)

# a figure's columns, left to right: header, shorter fallback header and alignment
figure_columns <- function(predictive)
  data.frame(
    col = c("eid", "dir", "cancer", "event", if (predictive) "agent", "n",
            "present", "high_risk", "n_absent", "score"),
    head = c("EID", "Dir.", "", "Genomic event", if (predictive) "Treatment",
             if (predictive) "N (on tx)" else "N",
             if (predictive) "Event present (HR, CI)" else "Event present (HR, CI, q)",
             "High oMHN event risk", "N absent", "Event risk score"),
    short = c("EID", "Dir.", "", "Genomic event", if (predictive) "Treatment",
              if (predictive) "N (on tx)" else "N", "Event present", "High event risk", "N absent",
              "Event risk score"),
    align = c("left", "centre", "centre", "left", if (predictive) "left", "right",
              "left", "left", "right", "left"))

# the caption as rows of (bold lead, text); a + b is explained only if the table has such an item
figure_caption <- function(prep) {
  combination <- any(prep$d$interaction == "Combination", na.rm = TRUE)
  text <- c(sprintf(": Benjamini-Hochberg adjusted q < %.2g.", alpha),
            if (prep$predictive) "↑/↓: the interaction CIViC implied - resistance up, sensitivity down."
            else "↑/↓: worse/better outcome implied by the CIViC EID.",
            if (prep$predictive) paste0("Treatment: a/b means either agent, counted from first day of either",
                                        if (combination) "; a + b means both, counted from the first day of both",
                                        "."),
            if (prep$predictive) "N (on tx): number of patients (and how many of them contributed treated person-time)."
            else "N: total number of patients. N absent: patients without the genomic event, risk-scored.")
  data.frame(lead = c("Bold hazard ratio", rep("", length(text) - 1)), text = text)
}

# what the N column shows: the patients in the discrete model, and for a predictive item those on treatment
n_text <- function(d, predictive)
  if (predictive) sprintf("%s (%s)", fmt_n(d$n_patients), fmt_n(d$n_on_tx)) else fmt_n(d$n_patients)

# the columns' positions: each as wide as its widest entry or header, shorter headers if needed
figure_layout <- function(prep) {
  d <- prep$d; m <- prep$marks; show_q <- !prep$predictive
  hr_cell <- function(key) max(vapply(seq_len(nrow(d)), function(i)
    mm(fmt_hr(d[[paste0(key, "_hr")]][i]), font = 2) + 1 +
      mm(fmt_ci(d[[paste0(key, "_lo")]][i], d[[paste0(key, "_hi")]][i])) +
      (if (show_q) 2 + mm(fmt_q(d[[paste0(key, "_q")]][i])) else 0), numeric(1)))
  content <- c(eid = mm(as.character(d$hyp_id)),
               dir = mm(paste0(arrow(d$expected), m[, "dir"])),
               cancer = max(chip_mm, mm(trimws(m[, "cancer"])) + 2 * pad),
               event = mm(paste0(d$label, m[, "event"])),
               agent = if (prep$predictive) mm(paste0(d$agent_text, m[, "agent"])),
               n = mm(n_text(d, prep$predictive)),
               present = hr_cell("present"),
               high_risk = hr_cell("high_risk"),
               n_absent = mm(fmt_n(d$n_absent)),
               score = hr_cell("score"))
  lay <- figure_columns(prep$predictive)
  place <- function(head) {
    width <- pmax(content[lay$col], vapply(head, mm, numeric(1), font = 2)) + 2 * pad + gutter
    width[lay$col == "cancer"] <- content[["cancer"]] + gutter   # the chip fills its column unpadded
    lay$head <- head
    lay$left <- left_mm + c(0, cumsum(width)[-length(width)])
    lay$width <- unname(width)
    lay
  }
  # the longer headers if the table fits the page with them, the shorter ones otherwise
  long <- place(lay$head)
  if (max(long$left + long$width) - gutter <= fig_width - margin) long else place(lay$short)
}

# the footer's text as lines: the caption wrapped to the page, then the notes in two columns
footer_text <- function(prep) {
  width <- fig_width - margin - left_mm
  half <- (width - 4) / 2
  notes <- sprintf("%d) %s", seq_along(prep$notes), prep$notes)
  n_left <- ceiling(length(notes) / 2)
  columns <- lapply(list(head(notes, n_left), tail(notes, length(notes) - n_left)), function(col) {
    lines <- lapply(col, function(s) {
      number <- sub(" .*$", " ", s)
      wrapped <- wrap_mm(substring(s, nchar(number) + 1), half - mm(number))
      data.frame(text = c(paste0(number, wrapped[1]), wrapped[-1]),
                 indent = c(0, rep(mm(number), length(wrapped) - 1)))
    })
    do.call(rbind, c(list(data.frame(text = character(0), indent = numeric(0))), lines))
  })
  cap <- figure_caption(prep)
  caption <- do.call(rbind, lapply(seq_len(nrow(cap)), function(k) {
    wrapped <- wrap_mm(paste0(cap$lead[k], cap$text[k]), width)
    data.frame(lead = c(cap$lead[k], rep("", length(wrapped) - 1)),
               text = c(substring(wrapped[1], nchar(cap$lead[k]) + 1), wrapped[-1]))
  }))
  list(caption = caption, notes = columns, half = half,
       n_lines = nrow(caption) + max(vapply(columns, nrow, integer(1))))
}
# the footer's height in mm
footer_height <- function(foot) foot_gap + 2 * line_mm + 1.5 + foot$n_lines * line_mm + 1

# draw the footer from y down: colour key, cancer types, then caption and notes from footer_text()
draw_footer <- function(foot, y) {
  y <- y - foot_gap - line_mm / 2
  label <- "Cell colour, -log10(q):"
  text(left_mm, y, label, adj = c(0, 0.5), col = muted)
  x <- left_mm + mm(label) + 2
  for (side in list(list(up_hue, "HR > 1"), list(down_hue, "HR < 1"))) {
    text(x, y, side[[2]], adj = c(0, 0.5), col = muted)
    x <- x + mm(side[[2]]) + 1
    for (j in 0:30) rect(x + j * 0.4, y - 1.1, x + (j + 1) * 0.4, y + 1.1,
                         col = tint(side[[1]], 1 - j / 30 * 0.60), border = NA)
    x <- x + 31 * 0.4 + 3
  }
  text(x - 1, y, sprintf("(full at q < %s)", format(q_cap, scientific = FALSE)), adj = c(0, 0.5), col = muted)

  y <- y - line_mm
  text(left_mm, y, "Cancer type:", adj = c(0, 0.5), col = muted)
  x <- left_mm + mm("Cancer type:") + 2
  for (k in names(type_display)) {
    rect(x, y - 1.1, x + 2.6, y + 1.1, col = tint(type_colours[[k]], chip_tint), border = NA)
    text(x + 3.3, y, type_display[[k]], adj = c(0, 0.5), col = muted)
    x <- x + 3.3 + mm(type_display[[k]]) + 2.8
  }

  y <- y - 1.5
  for (j in seq_len(nrow(foot$caption))) {
    y <- y - line_mm
    lead <- foot$caption$lead[j]
    text(left_mm, y, lead, adj = c(0, 0.5), col = muted, font = 2)
    text(left_mm + mm(lead, font = 2), y, foot$caption$text[j], adj = c(0, 0.5), col = muted)
  }
  for (k in seq_along(foot$notes)) {
    lines <- foot$notes[[k]]
    x <- left_mm + (k - 1) * (foot$half + 4)
    for (j in seq_len(nrow(lines)))
      text(x + lines$indent[j], y - j * line_mm, lines$text[j], adj = c(0, 0.5), col = muted)
  }
}

# a figure into the open device, whose page is fig_width x page_h mm
draw_figure <- function(prep, lay, foot, page_h) {

  d <- prep$d; m <- prep$marks
  par(mai = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  plot.new(); plot.window(xlim = c(0, fig_width), ylim = c(0, page_h))
  right <- max(lay$left + lay$width) - gutter

  # the header and the rule under it
  y <- page_h - margin - line_mm / 2
  for (k in seq_len(nrow(lay))) put(lay, lay$col[k], y, lay$head[k], font = 2)
  y <- y - line_mm / 2 - 0.5
  segments(left_mm, y, right, y, col = ink, lwd = 0.8)
  y <- y - head_gap

  # the items, one block of rows per cancer type: a gap sets the blocks apart, and a hairline the rows
  # within a block
  for (i in seq_len(nrow(d))) {
    r <- d[i, ]
    if (r$new_block) y <- y - block_gap
    y <- y - row_mm / 2

    # the two tinted chips: the cancer type, and the direction the item predicts. the direction chip
    # uses the fully saturated end of the same ramp the hazard ratio cells are shaded on
    fill_cell(lay, "dir", y, tint(if (r$expected == "up") up_hue else down_hue, 0.40))
    fill_cell(lay, "cancer", y, tint(type_colours[[r$ct_key]], chip_tint))

    put(lay, "eid", y, as.character(r$hyp_id), colour = muted)
    put(lay, "dir", y, paste0(arrow(r$expected), m[i, "dir"]))
    put(lay, "cancer", y, trimws(m[i, "cancer"]))
    w <- put(lay, "event", y, r$label)
    put(lay, "event", y, m[i, "event"], colour = muted, shift = w)
    if (prep$predictive) put(lay, "agent", y, paste0(r$agent_text, m[i, "agent"]), colour = muted)
    put(lay, "n", y, n_text(r, prep$predictive))
    put(lay, "n_absent", y, fmt_n(r$n_absent))

    # the three hazard ratio cells: filled by adjusted p, the estimate in bold where that p is below
    # alpha, then its confidence interval, and in the prognostic table the adjusted p itself
    for (key in estimands$key) {
      hr <- r[[paste0(key, "_hr")]]; q <- r[[paste0(key, "_q")]]
      fill_cell(lay, key, y, q_fill(hr, q))
      w <- put(lay, key, y, fmt_hr(hr), font = if (!is.na(q) && q < alpha) 2 else 1)
      put(lay, key, y, fmt_ci(r[[paste0(key, "_lo")]], r[[paste0(key, "_hi")]]), shift = w + 1)
      if (!prep$predictive) {
        k <- match(key, lay$col)
        text(lay$left[k] + lay$width[k] - gutter - pad, y, fmt_q(q), adj = c(1, 0.5), col = muted)
      }
    }
    y <- y - row_mm / 2
    if (i < nrow(d) && !d$new_block[i + 1]) segments(left_mm, y, right, y, col = rule, lwd = 0.3)
  }
  draw_footer(foot, y)
}

# render each figure
heading("Figures")
for (name in names(figure_tables)) {
  d <- figure_tables[[name]]
  if (!nrow(d)) { cat(sprintf("  %-11s no items, nothing written\n", name)); next }
  file <- file.path(out_dir, sprintf("%s_overview.pdf", name))

  # the notes, the columns and the footer's lines decide how tall the page has to be, so they are
  # settled first, on a throwaway device of the figure's kind
  cairo_pdf(tempfile(fileext = ".pdf"), width = fig_width / 25.4, height = 10, pointsize = base_pt,
            family = font_family)
  par(mai = c(0, 0, 0, 0)); plot.new()
  prep <- prepare_figure_data(d, figure_columns(name == "predictive")$col)
  lay <- figure_layout(prep)
  foot <- footer_text(prep)
  invisible(dev.off())
  table_right <- max(lay$left + lay$width) - gutter
  if (table_right > fig_width - margin)
    stop(sprintf("the %s table reaches %.1f mm, past the page's %.1f mm", name, table_right,
                 fig_width - margin))

  page_h <- 2 * margin + line_mm + 0.5 + head_gap + nrow(d) * row_mm + sum(prep$d$new_block) * block_gap +
    footer_height(foot)
  cairo_pdf(file, width = fig_width / 25.4, height = page_h / 25.4, pointsize = base_pt,
            family = font_family)
  draw_figure(prep, lay, foot, page_h)
  invisible(dev.off())
  cat(sprintf("  %-11s %2d items -> %s (%.1f x %.1f mm, table %.1f mm wide, %d notes)\n", name, nrow(d),
              basename(file), fig_width, page_h, table_right - left_mm, length(prep$notes)))
}
cat("\n")

####################################################################################################

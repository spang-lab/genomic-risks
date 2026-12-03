# helper functions shared by the R scripts of this project, which load them with
# source("src/helpers.R"). the file defines functions and one list of figure specs and loads no
# packages: its functions call packages by namespace or rely on what the calling script has loaded
#
# sections, each with the scripts that use it:
# DATA PARSING AND CLEANING: prep_cn_events_by_gene.R, prep_chord_treatment.R, civic_parsing.R
# EVENT CONDITIONALS: composite events (AND/OR); used by the sections before and after it and by
#   genie/process_sc_masked_sims_against_model_patients.R
# RISK SCORES: process_main_simulations.R, process_simulations_cl.R and
#   genie/process_sc_masked_sims_against_model_patients.R; the risk group labels also by the
#   analysis and plotting scripts
# PAIRED / CLONAL RISK VALIDATION: genie/analyse_paired_risks.R, genie/analyse_clonal_risks.R
# COX MODELING OF CIVIC HYPOTHESES: cox_analysis.R, cox_downstream.R
# ONCOPRINT: cox_example_panels.R
# PLOTTING ACCORDING TO PLOS CB STANDARDS: the plotting scripts and assemble_plos_figures.R

##### DATA PARSING AND CLEANING
####################################################################################################

#' Fetch the previous HGNC symbols of a current HGNC symbol from genenames.org
#'
#' @param symbol Character scalar, a current HGNC symbol.
#'
#' @return Character vector of previous symbols, empty if there are none or the symbol is unknown.
#'
hgnc_prev_symbols <- function(symbol) {
  url <- sprintf(
    "https://rest.genenames.org/fetch/symbol/%s",
    utils::URLencode(symbol, reserved = TRUE)
  )

  resp <- httr::GET(url, httr::add_headers(Accept = "application/json"))
  httr::stop_for_status(resp)

  x <- jsonlite::fromJSON(httr::content(resp, as = "text", encoding = "UTF-8"))
  docs <- x$response$docs

  if (is.null(docs) || NROW(docs) == 0) return(character(0))
  if (NROW(docs) != 1) stop(sprintf("HGNC lookup for '%s' returned %d records (expected 1).", symbol, NROW(docs)))

  prev <- unlist(docs$prev_symbol, use.names = FALSE)
  prev <- prev[!is.na(prev) & nzchar(prev)]
  unique(prev)
}

# replace each row of a combination treatment (e.g. "LETROZOLE-RIBOCICLIB") by one row per agent
expand_combination_treatment <- function(df, combo, agent_col = "AGENT", sep = "-") {
  stopifnot(is.data.frame(df), agent_col %in% names(df), is.character(combo), length(combo) == 1)

  parts <- trimws(strsplit(combo, sep, fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (length(parts) < 2) return(df)

  out_list <- lapply(seq_len(nrow(df)), function(i) {
    if (!is.na(df[[agent_col]][i]) && df[[agent_col]][i] == combo) {
      block <- df[i, , drop = FALSE]
      block <- block[rep(1, length(parts)), , drop = FALSE]
      block[[agent_col]] <- parts
      block
    } else {
      df[i, , drop = FALSE]
    }
  })

  out <- do.call(rbind, out_list)
  rownames(out) <- NULL
  out
}

#' Translate a CIViC molecular profile into an expression of MSK-IMPACT events
#'
#' A profile is translated only if its components (`<gene> <variant>`) are joined by AND alone or by
#' OR alone, without nesting or AND NOT, if every variant has a mapping in `valid_variants` and if
#' every gene is in `valid_genes` or `valid_sv`. A variant that maps to several event types becomes
#' a braced OR group. Amplifications and deletions are written as `<gene>/<chr><region> (Amp)` or
#' `(Del)`.
#'
#' @param mp_string Character scalar, one CIViC molecular profile.
#' @param valid_genes Character vector of testable genes (should be the MSK-IMPACT341 gene list).
#' @param valid_variants Data frame with exactly two columns, `civic_variant` and `msk_variant`,
#'   mapping CIViC variant strings (matched case-insensitively) to event type strings.
#' @param bp_annos Data frame with columns chr, pos, bp_id, gene, region, n_amps, n_dels, as written
#'   by the CNA event calling script. Gives the chromosome and region of CNA events.
#' @param valid_sv Character vector of SV/fusion products as listed in CIViC that were called in
#'   MSK-CHORD.
#'
#' @return A list of `result` (the translated string, `NA` on failure), `status` (`"success"` or the
#'   reason for the failure) and, on success only, `civic_variants`: the set of CIViC variant
#'   concepts used, comma-joined. It is kept because some MSK events only stand in for what CIViC
#'   asserts, e.g. an overexpression tested as an amplification.
#'
parse_civic_molecular_profile <- function(mp_string, valid_genes, valid_variants, bp_annos, valid_sv = c("v::ALK", "TMPRSS2::ERG")) {

    # input checks
    if (!is.character(mp_string) || length(mp_string) != 1L || is.na(mp_string)) stop("mp_string must be a single, non-NA character string")
    if (!is.character(valid_genes) || length(valid_genes) <= 1L || anyNA(valid_genes)) stop("valid_genes must be a character vector of length > 1 with no NAs")
    if (!is.data.frame(valid_variants) || ncol(valid_variants) != 2L || !all(c("civic_variant","msk_variant") %in% names(valid_variants))) stop("valid_variants must be a 2-column data.frame with columns: civic_variant, msk_variant")
    if (!is.data.frame(bp_annos) || !all(c("chr", "pos", "bp_id", "gene", "region", "n_amps", "n_dels") %in% colnames(bp_annos))) stop("'bp_annos' must be a data.frame with cols chr, pos, bp_id, gene, region, n_amps, n_dels")
    if (!is.character(valid_sv) || anyNA(valid_genes)) stop("valid_sv must be a character vector with no NAs")

    # does mp have nested relationships or an AND NOT relationship?
    complex1 <- grepl("\\([^()]* (AND|OR) [^()]*\\)| AND NOT ", mp_string)
    
    # does mp have AND as well as OR relationships on the same/only level?
    complex2 <- grepl(" AND ", mp_string, fixed = TRUE) & grepl(" OR ", mp_string, fixed = TRUE)

    # do not parse if complex relationship
    if (complex1) {
        return(list(result = NA, status = "complex relationship, can't parse"))
    }
    if (complex2) {
        return(list(result = NA, status = "AND + OR on same level, can't parse"))
    }

   # otherwise go on with parsing: 
   # split into components
   components <- strsplit(mp_string, " AND | OR ", fixed = FALSE)[[1]]
   
   # get relationship
   if (length(components) > 1) {
    if (grepl(" AND ", mp_string, fixed = TRUE)) {
        relationship <- " AND "
    } else if (grepl(" OR ", mp_string, fixed = TRUE)) {
        relationship <- " OR "
    }
   } else {
        relationship <- "none"
   }

   # split components into gene IDs x variant IDs
   mp_parts <- stringr::str_split_fixed(stringr::str_trim(components), "\\s+", 2)
   mp_parts_df <- data.frame(gene = mp_parts[, 1], variant = mp_parts[, 2], stringsAsFactors = FALSE)

   # map variant strings to our format
   varmap_idx <- match(tolower(mp_parts_df$variant), tolower(valid_variants$civic_variant))
   mp_parts_df$msk_map <- ifelse(is.na(varmap_idx), NA_character_, valid_variants$msk_variant[varmap_idx])
   mp_parts_df$mappable <- !is.na(varmap_idx)
   # the concept as CIViC names it, taken from the map rather than the profile string so that the
   # casing is canonical whatever the curator typed (profiles carry e.g. both "Loss" and "LOSS")
   mp_parts_df$civic_map <- ifelse(is.na(varmap_idx), NA_character_, valid_variants$civic_variant[varmap_idx])

   # do not parse further if any component has variant that is not valid for us (can't be assessed with MSK-IMPACT)
   if (any(!mp_parts_df$mappable)) {
    return(list(result = NA, status = "at least one component has untestable variant format, can't parse further"))
   }

   # extend valid gene list to include fusion product labels
   valid_genes <- c(valid_genes, valid_sv)

   # do not parse further if any component has gene that is not assessed with MSK-IMPACT341 (and newer versions)
   mp_parts_df$gene_on_impact <- mp_parts_df$gene %in% valid_genes
   if (any(!mp_parts_df$gene_on_impact)) {
    return(list(result = NA, status = "at least one component has gene not tested on MSK-IMPACT, can't parse further"))
   }

   # if survived until here, we can first translate to our format per component
   sub_comps <- c()
   for (c in 1:nrow(mp_parts_df)) {
    # if component has multiple events in our format (Gains and Losses mapping to mutations OR CNAs)
    if (grepl(" OR ", mp_parts_df[c, "msk_map"], fixed = TRUE)) {
        # build bracketed component
        multiple_events <- strsplit(mp_parts_df[c, "msk_map"], " OR ", fixed = TRUE)[[1]]
        for (me in 1:length(multiple_events)) {
            me_variant <- multiple_events[me]
            me_gene <- mp_parts_df[c, "gene"]
            if (me_variant %in% c("(Amp)", "(Del)")) {
                chr <- unique(bp_annos[which(bp_annos$gene == me_gene), "chr"])
                arm <- unique(bp_annos[which(bp_annos$gene == me_gene), "region"])
                multiple_events[me] <- paste0("/", chr, arm, " ", me_variant)
            } else {
                multiple_events[me] <- paste0(" ", multiple_events[me])
            }
        }
        sc <- paste0(mp_parts_df[c, "gene"], multiple_events, collapse = " OR ")
        sub_comps <- c(sub_comps, paste0("{", sc, "}"))
    } else {
            # otherwise, just translate directly
        if (mp_parts_df[c, "msk_map"] %in% c("(Amp)", "(Del)")) {
            me_variant <- mp_parts_df[c, "msk_map"]
            me_gene <- mp_parts_df[c, "gene"]
            chr <- unique(bp_annos[which(bp_annos$gene == me_gene), "chr"])
            arm <- unique(bp_annos[which(bp_annos$gene == me_gene), "region"])
            mp_parts_df[c, "msk_map"] <- paste0("/", chr, arm, " ", me_variant)
        } else {
            mp_parts_df[c, "msk_map"] <- paste0(" ", mp_parts_df[c, "msk_map"]) 
        }
        sub_comps <- c(sub_comps, paste0(mp_parts_df[c, "gene"], mp_parts_df[c, "msk_map"]))
    }
   }

   # now combine components by their original relationship
   msk_string <- paste0(sub_comps, collapse = relationship)

   # check for and remove unnecessary outer braces (happens if a single AND/OR relationship is on the top level)
   msk_string <- strip_outer_braces(msk_string)

   # return successfully parsed result, alongside the CIViC concepts it was built from
   return(list(result = msk_string, status = "success",
               civic_variants = paste(unique(mp_parts_df$civic_map), collapse = ", ")))

}

####################################################################################################

##### EVENT CONDITIONALS
####################################################################################################
# series of small helpers for re-parsing event conditionals into their consitutent base events and relationships

# check if a string is wrapped by ONE outermost {...} pair
is_outer_wrapped <- function(s) {

  # must start with "{" and end with "}"
  if (nchar(s) < 2 || substr(s, 1, 1) != "{" || substr(s, nchar(s), nchar(s)) != "}") return(FALSE)

  # split into characters
  ch <- strsplit(s, "")[[1]]

  # brace nesting depth
  depth <- 0L

  # scan characters left-to-right, keeping track of brace depth level
  for (i in seq_along(ch)) {
    if (ch[i] == "{") depth <- depth + 1L
    else if (ch[i] == "}") depth <- depth - 1L
    if (depth < 0L) stop("Unbalanced braces: ", s)
    if (depth == 0L && i < length(ch)) return(FALSE)
  }
  if (depth != 0L) stop("Unbalanced braces: ", s)

  # at this point must befully wrapped by outer braces
  return(TRUE)
}

# repeatedly remove unnecessary outer braces
strip_outer_braces <- function(s) {
  while (is_outer_wrapped(s)) {
    s <- trimws(substr(s, 2, nchar(s) - 1))
  }
  s
}

# get brace nesting depth at each character position
brace_depth_at <- function(s) {

  # split into characters
  ch <- strsplit(s, "")[[1]]

  # store depth at each position
  d <- integer(length(ch))

  # current depth
  depth <- 0L

  # scan across string
  for (i in seq_along(ch)) {

    # open brace increases depth
    if (ch[i] == "{") depth <- depth + 1L

    # close brace decreases depth
    else if (ch[i] == "}") depth <- depth - 1L

    # invalid close
    if (depth < 0L) stop("Unbalanced braces: ", s)

    # record depth after processing this char
    d[i] <- depth

  }

  # unclosed braces
  if (depth != 0L) stop("Unbalanced braces: ", s)

  # return depth vector
  d

}

# find positions of top-level AND/OR tokens
top_level_op_pos <- function(s, op) {
  # find all occurrences of the operator as a standalone word
  m <- gregexpr(paste0("\\b", op, "\\b"), s, perl = TRUE)[[1]]

  # none found
  if (length(m) == 1L && m[1] == -1L) return(integer(0))

  # nesting depth per character
  d <- brace_depth_at(s)

  # total length
  n <- nchar(s)

  # operator length
  L <- nchar(op)

  # keep only those occurrences that:
  #   (1) occur at brace depth 0 (top-level),
  #   (2) have whitespace on both sides (so we don't split inside event names)
  keep <- vapply(m, function(p) {
    # must have chars on both sides
    if (!(p > 1 && (p + L) <= n)) return(FALSE)

    # operator start must be at top-level
    if (d[p] != 0L) return(FALSE)

    # whitespace before operator
    if (!grepl("\\s", substr(s, p - 1, p - 1))) return(FALSE)

    # whitespace after operator
    if (!grepl("\\s", substr(s, p + L, p + L))) return(FALSE)

    TRUE
  }, logical(1))

  # return only valid split positions
  m[keep]

}

# split a string by operator positions
split_on_ops <- function(s, op, pos) {
  # operator length
  L <- nchar(op)

  # ensure left-to-right
  pos <- sort(pos)

  # number of pieces = splits + 1
  out <- character(length(pos) + 1L)

  # start index of current piece
  start <- 1L

  # for each operator occurrence
  for (i in seq_along(pos)) {
    # substring before operator
    out[i] <- substr(s, start, pos[i] - 1L)

    # jump past operator (whitespace trimmed later)
    start <- pos[i] + L
  }

  # final tail substring
  out[length(out)] <- substr(s, start, nchar(s))

  # remove surrounding whitespace in each piece
  trimws(out)
}

# parse a event conditional
parse_conditional <- function(s) {

  # drop redundant outer { ... }
  s <- strip_outer_braces(s)

  # top-level AND positions
  and_pos <- top_level_op_pos(s, "AND")

  # top-level OR positions
  or_pos <- top_level_op_pos(s, "OR")

  # enforce: no mixed ops at same level
  if (length(and_pos) && length(or_pos)) stop("Mixed AND/OR at same level: ", s)

  # base case: no operators -> atom
  if (!length(and_pos) && !length(or_pos)) {
    # store atom name as-is (trim outer spaces only)
    return(list(type = "atom", name = trimws(s)))
  }

  # determine operator at this level
  op <- if (length(and_pos)) "AND" else "OR"

  # positions for that operator
  pos <- if (op == "AND") and_pos else or_pos

  # split into child expressions
  parts <- split_on_ops(s, op, pos)

  # recursively parse each child
  kids <- lapply(parts, parse_conditional)

  # simplify: flatten nested nodes with the same operator, e.g. AND(AND(A,B),C) -> AND(A,B,C)
  kids <- unlist(lapply(kids, function(k) {
    if (identical(k$type, "op") && identical(k$op, op)) k$children else list(k)
  }), recursive = FALSE)

  # simplify: single-child op node collapses
  if (length(kids) == 1L) return(kids[[1L]])

  # return operator node
  list(type = "op", op = op, children = kids)

}

# collect all atomic event names referenced in a parsed event conditional
collect_atoms <- function(parsed_event) {
  # atom node: return its name
  if (parsed_event$type == "atom") return(parsed_event$name)

  # op node: recurse and uniquify
  unique(unlist(lapply(parsed_event$children, collect_atoms), use.names = FALSE))
}

#' Accumulation time of a (composite) event in every simulated trajectory
#'
#' A composite event accumulates with its last constituent if they are joined by AND and with its
#' first if they are joined by OR. Only one operator level is allowed.
#'
#' @param parsed_event Parse tree of the event, from `parse_conditional()`.
#' @param sim_data Data table of accumulation times, one column per atomic event.
#'
#' @return Vector of accumulation times, one per row of `sim_data`.
#'
eval_event_condition <- function(parsed_event, sim_data) {

  # atomic event: simply return its column 
  if (parsed_event$type == "atom") return(sim_data[[parsed_event$name]])

  # composite event: verify that all first-level components are atomic (no further nesting allowed)
  # and then get all components' columns as list
  cols <- vapply(parsed_event$children, function(x) {
    if (!identical(x$type, "atom")) stop("event conditional is deeper than one operator level")
    x$name
  }, character(1))
  vals <- lapply(cols, function(nm) sim_data[[nm]])

  # if all constituent events are connected by AND,
  # then the condition is TRUE when the last constituent accumulated (pmax)
  # instead if all constituent events are connected by OR,
  # then the condition is TRUE when the first constituent accumulated (pmin)
  # all connectors being either AND/OR is verified by the parse_conditional helper

  # return pmax/pmin accordingly
  if (parsed_event$op == "AND") return(do.call(pmax, vals))
  do.call(pmin, vals)

}

####################################################################################################

##### RISK SCORES
####################################################################################################

# read a simulation file, split off its metadata columns and set events present at observation to 0
load_sims <- function(sims_path, events, format = c("csv", "feather")) {

  format <- match.arg(format)

  # read raw simulations either from a feather/arrow-ipc file (bootstrap analysis case) 
  # or from a (gzipped) csv (main analysis case)
  if (format == "feather") {
    sims <- arrow::read_feather(sims_path)
    data.table::setDT(sims)
  } else {
    sims <- data.table::fread(sims_path)
  }

  # take the identifying columns out and drop them from the table by reference, so that what is
  # left holds the events alone, in file order
  meta_cols <- c("state_id", "trajectory_idx")
  event_cols <- setdiff(names(sims), meta_cols)
  sim_meta <- as.data.frame(sims[, ..meta_cols])
  data.table::set(sims, j = meta_cols, value = NULL)

  # convert the state ID vector to factor
  sim_meta$state_id <- factor(sim_meta$state_id, levels = unique(sim_meta$state_id))

  # sanity check: events df should have same events in same order as simulations
  if (!identical(colnames(events), names(sims))) stop("observed/simulated event sets do not match")

  # sanity check: no non-NA value may be exactly 0;
  # until here, events present at simulation start should be encoded NA 
  # and all actually simulated times should be strictly positive numbers
  # if that is guaranteed, we can replace NAs with 0s for easier downstream processing
  for (j in event_cols) {
    if (any(sims[[j]] == 0, na.rm = TRUE)) stop("found exact 0s in simulated times, assumption violated")
  }

  # replace NAs (events present at simulation start) with 0s
  data.table::setnafill(sims, type = "const", fill = 0, cols = event_cols)

  list(sims = sims, sim_meta = sim_meta)
}

#' Derive risk scores for a set of events from raw simulation data
#'
#' Per-event, per-patients risk scores are defined as P(patient earlier than negative set): 
#' the proportion of (patient trajectory, comparison trajectory) pairs in which the 
#' trajectory of the patient of interst accumulated the event before the comparison trajectory
#' taken from the pool of all other patients that were also negative for the event at observation.
#' Values near 1 mean relatively early acquisition (high risk), 
#' values near 0 mean relatively late acquisition (low risk). 
#' 
#' Events may be atomic (standard MHN events) or composite: multiple atomic events connected
#' by AND/OR statements. If composite, a string structure of 
#' [event_A] [AND/OR] [event_B] [AND/OR] [event_B] ... is expected. 
#' Compositve events must not have nested relationships nor mixed AND/OR on the same level
#' 
#' Events are scored only if all component atomic events were part of simulations and if
#' at least 2 samples were observed without the event. Otherwise, the event is excluded in the output
#'
#' Scores come from one global ranking of all trajectories instead of per-patient rank calls:
#' With `R_i` the summed global rank of patient i among the `total_N` trajectories of 
#' the negative set, `W_i = total_N*ns - R_i - ns*(ns-1)/2` counts the pairs that patient wins 
#' and `score_i = W_i / ((total_N - ns)*ns)`. This requires every patient to
#' contribute the same number of trajectories, which is checked once before scoring starts. Given
#' that, the scores of an event must sum to exactly K/2, which is checked per event.
#'
#' @param sims Data table of accumulation times, as returned by `load_sims()`.
#' @param sim_meta Data frame of `state_id` and `trajectory_idx`, as returned by `load_sims()`.
#' @param patient_ids Character vector of patient IDs, defining the row order of the output.
#' @param query_events Character vector of (composite) events, see above for expected format
#' @param dir_label Character scalar naming the cancer type, used in warnings and errors only.
#' @param event_drop_warn Logical scalar. Whether warning should be given when event is excluded
#'
#' @return A data frame of P(patient earlier than negative set), patients in rows and the scorable
#'   events in columns, `NA` where an event was already present at observation.
#'
score_event_risks <- function(sims, sim_meta, patient_ids, query_events, dir_label = "",
                              event_drop_warn = FALSE) {

  # verify that each sample was simulated the same number of times, this is assumed by
  # both the score calc via rank decomposition and the K/2 score check (sum of all scores is number of scores/2)
  n_per_patient <- table(sim_meta$state_id)
  if (length(unique(as.integer(n_per_patient))) != 1L) {
    stop(sprintf(
      paste0("Patients contribute different numbers of trajectories in '%s' (between %d and %d).\n",
             "  The scoring assumes one equally sized set of trajectories per patient."),
      dir_label, min(n_per_patient), max(n_per_patient)
    ))
  }

  # get the number of trajectories per patient directly from the above guard
  ns <- as.numeric(n_per_patient[[1]])

  # initialise output risk df
  event_risks <- data.frame(matrix(nrow = length(patient_ids), ncol = length(query_events)))
  rownames(event_risks) <- patient_ids; colnames(event_risks) <- query_events

  # iterate over events
  for (qm in query_events) {

    # parse the - possibly composite - event and list its constituent atomic events
    parsed_event <- parse_conditional(qm)
    atoms <- collect_atoms(parsed_event)

    # continue scoring only if all constituent atomic events were included in simulations
    if (all(atoms %in% names(sims))) {

      # evaluate the - possibly composite - event condition for each simulated trajectory,
      # yielding one accumulation time per trajectory
      mats <- eval_event_condition(parsed_event, sims)

      # bind accumulation times to trajectory metadata
      sim_meta_copy <- sim_meta
      sim_meta_copy$mats <- mats

      # get presence at observation per patient: a patient positive for the event carries accumulation
      # time 0 in every one of its trajectories, so their maximum is 0, while for a negative patient
      # not a single one is 0, as load_sims() rules out exact 0s among the simulated times
      max_arrival <- tapply(as.numeric(sim_meta_copy$mats), sim_meta_copy$state_id, FUN = max)
      event_present_at_obs <- max_arrival[patient_ids] == 0

      # get negative patient set K - those without the event at observation.
      neg_ids <- patient_ids[which(!event_present_at_obs)]
      K <- length(neg_ids)

      # require at least 2 negative patients
      if (K < 2L) {
        if (event_drop_warn) warning(paste0("fewer than 2 negative patients for event: ", qm, ". Skipping."))
        event_risks <- event_risks[, names(event_risks) != qm, drop = FALSE]
        next
      }

      # get T/F whether each trajectory comes from a negative patient
      lvl_is_neg <- levels(sim_meta_copy$state_id) %in% neg_ids
      neg_rows <- lvl_is_neg[as.integer(sim_meta_copy$state_id)]

      # get accumulation times from all trajectories from all negative patients, count them
      neg_mats <- as.numeric(sim_meta_copy$mats[neg_rows]) 
      neg_state_ids <- sim_meta_copy$state_id[neg_rows]
      total_N <- as.numeric(length(neg_mats))

      # global rank decomposition: one sort across all K*n_sims trajectories.
      # ties must stay averaged: patients sharing an input state are given copied trajectory values,
      # so exact ties between entire patients are a designed-in case here, not a rarity. an averaged
      # rank splits every tied comparison half a win each way, which is what keeps the two identities
      # below exact and gives copied patients identical scores
      global_ranks <- data.table::frank(neg_mats, ties.method = "average")

      # sum global ranks per patient
      rank_sums <- tapply(global_ranks, neg_state_ids, sum)

      # P(patient earlier than negative set), derived from the global ranks:
      # a trajectory of global rank r beats exactly (total_N - r) of the pooled trajectories, each
      # exact tie counting half a win, so every trajectory carries a win budget of total_N that its
      # own rank is subtracted from. summing that over a patient's ns trajectories gives its wins
      # against the whole pool, own trajectories included; taking off the fixed number of wins it
      # collects against itself leaves its wins against the other patients.

      # take patients' sums of global ranks, in the row order of the negative set
      patient_rank_sums <- rank_sums[neg_ids]

      # calc the summed win budget of one patient's trajectories: total_N of them per trajectory,
      # ns trajectories
      total_N_times_ns <- total_N * ns

      # calc the number of global wins that a patient gets by self-comparisons (constant):
      # each of the ns*(ns-1)/2 own pairs hands out exactly one win, split half-half when tied
      self_comparisons <- ns * (ns - 1) / 2

      # calc number of patients' global wins, without self comparisons
      wins <- total_N_times_ns - patient_rank_sums - self_comparisons

      # calc number of total comparisons: all other trajectories * patient trajectories
      total_comparisons <- (total_N - ns) * ns

      # score: fraction of comparisons the patient won
      frac_values <- as.numeric(wins / total_comparisons)
      names(frac_values) <- neg_ids

      # sanity check: scores must sum to K/2 (mean = 0.5 by construction)
      score_sum <- sum(frac_values)
      expected_sum <- K / 2
      if (abs(score_sum - expected_sum) > 1e-6 * K) {
        stop(sprintf(
          paste0("Score sum sanity check failed for event '%s' in '%s'.\n",
                 "  sum(scores) = %.10f\n",
                 "  expected K/2 = %.10f  (K = %d)\n"),
          qm, dir_label, score_sum, expected_sum, K
        ))
      }

      # extend to all patients (present patients -> NA)
      all_frac_values <- setNames(rep(NA_real_, length(patient_ids)), patient_ids)
      all_frac_values[neg_ids] <- frac_values
      event_risks[, qm] <- all_frac_values

    } else {

      # skip event if some consistuents missing from simulations
      if (event_drop_warn) warning(paste0("At least one constituent event not found in simulations of ", dir_label, ": ", qm, ". Skipping."))
      event_risks <- event_risks[, names(event_risks) != qm, drop = FALSE]

    }

  }

  event_risks
}

#' Turn risk scores into risk group labels
#'
#' `"present"` if the score is `NA` (event present at observation), `"high_risk"` if it is
#' `>= high_threshold`, `"low_risk"` if it is `<= low_threshold`, `"normal_risk"` otherwise.
#'
#' @param risk_scores Data frame or matrix of risk scores, samples in rows and events in columns.
#' @param high_threshold Numeric scalar in [0, 1].
#' @param low_threshold Numeric scalar in [0, 1], below `high_threshold`. The default 0 labels only
#'   scores of exactly 0 as low risk.
#'
#' @return Character matrix of labels with the dimensions and dimnames of `risk_scores`.
#'
derive_risk_groups <- function(risk_scores, high_threshold, low_threshold = 0) {

  # input checks: thresholds must be single, non-overlapping probabilities
  if (!(is.numeric(high_threshold) && length(high_threshold) == 1 && !is.na(high_threshold) &&
        high_threshold >= 0 && high_threshold <= 1)) {
    stop("high_threshold must be a single number in [0, 1]")
  }
  if (!(is.numeric(low_threshold) && length(low_threshold) == 1 && !is.na(low_threshold) &&
        low_threshold >= 0 && low_threshold <= 1)) {
    stop("low_threshold must be a single number in [0, 1]")
  }
  if (low_threshold >= high_threshold) {
    stop("low_threshold must be strictly below high_threshold, got ",
         low_threshold, " and ", high_threshold)
  }

  scores <- as.matrix(risk_scores)
  if (!is.numeric(scores)) stop("risk_scores must be numeric")

  # scores are proportions of won pairwise comparisons and cannot leave [0, 1]
  if (any(scores < 0 | scores > 1, na.rm = TRUE)) {
    stop("risk_scores contains values outside [0, 1]")
  }

  # everything scored starts as normal risk, the two tails are then carved out
  groups <- matrix("normal_risk", nrow = nrow(scores), ncol = ncol(scores), dimnames = dimnames(scores))
  groups[!is.na(scores) & scores >= high_threshold] <- "high_risk"
  groups[!is.na(scores) & scores <= low_threshold] <- "low_risk"

  # unscored events are the ones the patient already carried at observation
  groups[is.na(scores)] <- "present"

  groups
}

####################################################################################################

##### PAIRED / CLONAL RISK VALIDATION
####################################################################################################

#' Fit one logistic model per cancer type and event, under data-scarcity guards
#'
#' An event is fitted only if at least `min_high_frac` of its patients are high risk, if the rarer
#' outcome class has at least `min_rarer_out` rows and if at least `min_patients` patients
#' contribute. The high-risk share counts patients, not rows, and stands in for whether the model
#' separates patients for this event at all. Events failing a guard are reported as untested, not
#' as a negative result.
#'
#' The model is `outcome ~ risk_score_c + covariates`, with the score scaling and the covariates of
#' the pooled models, so every coefficient is a log odds ratio per 0.1 of risk score. P-values come
#' from likelihood-ratio tests, as several fits sit close to separation, where the Wald statistic
#' collapses. They are BH-adjusted over the fits performed.
#'
#' @param df Data frame with `event_key`, `cancer_type`, `event_id`, `PATIENT_ID`, `risk_score`,
#'   `risk_score_c`, `risk_label`, `outcome`, and whatever `covariates` names.
#' @param covariates Character scalar, the right-hand side beside `risk_score_c`, e.g. `"tmb_bin"`.
#' @param min_high_frac Numeric scalar, the minimum share of an event's patients labelled high risk.
#' @param min_rarer_out Numeric scalar, the minimum number of rows in the rarer outcome class.
#' @param min_patients Numeric scalar, the minimum number of distinct patients.
#'
#' @return A list of `event_stats` (one row per event, with guard flags) and `scan_df` (one row per
#'   event with a converged fit, ordered by p-value), the latter `NULL` if nothing was fitted.
#'
per_event_scan <- function(df, covariates, min_high_frac, min_rarer_out, min_patients) {

  event_stats <- do.call(rbind, lapply(unique(df$event_key), function(k) {
    y <- df[df$event_key == k, ]
    pats <- unique(y$PATIENT_ID)
    highs <- unique(y$PATIENT_ID[y$risk_label == "high_risk"])
    data.frame(event_key = k,
               cancer_type = as.character(y$cancer_type[1]),
               event_id = y$event_id[1],
               n = nrow(y),
               n_patients = length(pats),
               n_pos = sum(y$outcome == 1),
               n_neg = sum(y$outcome == 0),
               score_sd = sd(y$risk_score),
               n_high = length(highs),
               frac_high = length(highs) / length(pats),
               stringsAsFactors = FALSE)
  }))

  event_stats$score_sd[!is.finite(event_stats$score_sd)] <- 0

  event_stats$fail_high <- event_stats$frac_high < min_high_frac
  event_stats$fail_outcomes <- pmin(event_stats$n_pos, event_stats$n_neg) < min_rarer_out
  event_stats$fail_patients <- event_stats$n_patients < min_patients
  event_stats$passes <- !(event_stats$fail_high | event_stats$fail_outcomes |
                          event_stats$fail_patients)

  # the reasons overlap, so each is counted independently and the pass count given separately
  n_ev <- nrow(event_stats)
  frac <- function(x) sprintf("%d (%.1f%%)", sum(x), 100 * mean(x))
  cat(paste0("\nPer-event loop guards, over ", n_ev, " cancer type x event combinations:\n"))
  cat(paste0("  high-risk share < ", min_high_frac, ":     ", frac(event_stats$fail_high), "\n"))
  cat(paste0("  rarer outcome class < ", min_rarer_out, ": ", frac(event_stats$fail_outcomes), "\n"))
  cat(paste0("  unique patients < ", min_patients, ":     ", frac(event_stats$fail_patients), "\n"))
  cat(paste0("  failing at least one guard:   ", frac(!event_stats$passes), "\n"))
  cat(paste0("  passing all guards, fitted:   ", frac(event_stats$passes), "\n"))

  scan_rows <- list()

  for (k in event_stats$event_key[event_stats$passes]) {

    e_df <- droplevels(df[df$event_key == k, ])

    fit_e <- tryCatch(
      suppressWarnings(glm(as.formula(paste("outcome ~ risk_score_c +", covariates)),
                           data = e_df, family = binomial)),
      error = function(err) NULL
    )
    if (is.null(fit_e) || !fit_e$converged) next

    coefs <- summary(fit_e)$coefficients
    if (!("risk_score_c" %in% rownames(coefs))) next

    lrt <- drop1(fit_e, scope = ~ risk_score_c, test = "LRT")
    st <- event_stats[event_stats$event_key == k, ]

    scan_rows[[length(scan_rows) + 1]] <- data.frame(
      cancer_type = st$cancer_type,
      event_id = st$event_id,
      n = st$n,
      n_patients = st$n_patients,
      n_outcome = st$n_pos,
      score_sd = st$score_sd,
      frac_high = st$frac_high,
      coef = coefs["risk_score_c", "Estimate"],
      se = coefs["risk_score_c", "Std. Error"],
      p_lrt = lrt[["Pr(>Chi)"]][2],
      stringsAsFactors = FALSE
    )
  }

  scan_df <- do.call(rbind, scan_rows)

  if (is.null(scan_df) || nrow(scan_df) == 0) {

    cat("\n=== per-event loop: no event yielded a usable fit ===\n")

  } else {

    scan_df$p_adj <- p.adjust(scan_df$p_lrt, method = "BH")
    scan_df <- scan_df[order(scan_df$p_lrt), ]

    cat(paste0("\n=== per-event loop: ", nrow(scan_df), " events fitted, ",
               sum(scan_df$p_lrt < 0.05), " significant at unadjusted p < 0.05, ",
               sum(scan_df$p_adj < 0.05), " at BH-adjusted p < 0.05 ===\n"))
    print(scan_df[which(scan_df$p_adj < 0.05), ], row.names = FALSE, digits = 3)
  }

  list(event_stats = event_stats, scan_df = scan_df)
}

#' Summarise fitted logistic regression models into one row each
#'
#' The risk term is the first model term whose name starts with "risk_"; it must carry exactly one
#' coefficient. `converged` is the fitting routine's own verdict. A singular mixed fit counts as
#' converged and is flagged in `singular`, which is `NA` for a fit without random effects.
#'
#' @param fits Named list of fitted `glm`/`merMod` models.
#' @param fit_data Named list of the data frames they were fitted on, names matching `fits`.
#' @param sample_col Character scalar naming the column that holds the confirmation sample ID.
#'
#' @return Data frame with one row per fit: data counts, convergence, and the risk term's estimate,
#'   odds ratio, Wald 95% interval and Wald p-value.
#'
summarise_fits <- function(fits, fit_data, sample_col) {

  do.call(rbind, lapply(names(fits), function(nm) {

    fit <- fits[[nm]]
    df <- fit_data[[nm]]

    # the risk term, taken from the model rather than from the fit's name. a factor contributes a
    # coefficient named after its level, so the two are looked up separately
    term <- grep("^risk_", attr(terms(formula(fit)), "term.labels"), value = TRUE)[1]
    if (is.na(term)) stop("No risk term found in the formula of fit: ", nm)
    cf_name <- grep(paste0("^", term), rownames(summary(fit)$coefficients), value = TRUE)
    if (length(cf_name) != 1) {
      stop("The risk term of fit ", nm, " has ", length(cf_name), " coefficients, expected one")
    }

    cf <- summary(fit)$coefficients[cf_name, ]

    # lme4 records a failed convergence check as a non-zero code; a singular fit only adds a message
    converged <- if (inherits(fit, "merMod")) {
      fit@optinfo$conv$opt == 0 && all(fit@optinfo$conv$lme4$code == 0)
    } else {
      fit$converged
    }

    data.frame(
      fit = nm,
      mixed = inherits(fit, "merMod"),
      converged = converged,
      singular = if (inherits(fit, "merMod")) lme4::isSingular(fit) else NA,
      n_rows = nrow(df),
      n_patients = length(unique(df$PATIENT_ID)),
      n_samples = length(unique(df[[sample_col]])),
      n_events = length(unique(df$event_key)),
      outcome_rate = mean(df$outcome),
      term = cf_name,
      estimate = cf[["Estimate"]],
      se = cf[["Std. Error"]],
      odds_ratio = exp(cf[["Estimate"]]),
      ci_low = exp(cf[["Estimate"]] - 1.96 * cf[["Std. Error"]]),
      ci_high = exp(cf[["Estimate"]] + 1.96 * cf[["Std. Error"]]),
      p_wald = cf[[grep("^Pr", names(cf), value = TRUE)[1]]],
      stringsAsFactors = FALSE)
  }))
}

# tidy the fixed effects of fitted models into one table of odds ratios, incl. reference levels
tidy_fixed_effects <- function(fits, arm) {

  do.call(rbind, lapply(names(fits), function(nm) {

    fit <- fits[[nm]]

    # map every column of the design matrix to the term that produced it. assign is 0 for the
    # intercept and i for the i-th term label, so prepending the intercept indexes it directly
    mm <- model.matrix(fit)
    term_lab <- attr(terms(fit), "term.labels")
    coef_name <- colnames(mm)
    variable <- c("(Intercept)", term_lab)[attr(mm, "assign") + 1]

    cf <- summary(fit)$coefficients
    p_col <- grep("^Pr", colnames(cf), value = TRUE)[1]

    # the reference level of every factor carrying a fixed effect. a mixed fit's model frame also
    # holds its grouping factors, which are excluded by keeping only fixed effect terms
    fr <- model.frame(fit)
    is_fac <- vapply(term_lab, function(v) v %in% names(fr) && is.factor(fr[[v]]), logical(1))
    ref_lvl <- vapply(term_lab[is_fac], function(v) levels(fr[[v]])[1], character(1))

    row <- function(term, variable, level, is_reference, estimate, se, p_wald) {
      data.frame(arm = arm, fit = nm, term = term, variable = variable, level = level,
                 is_reference = is_reference, estimate = estimate, se = se,
                 odds_ratio = exp(estimate),
                 ci_low = exp(estimate - 1.96 * se),
                 ci_high = exp(estimate + 1.96 * se),
                 p_wald = p_wald, stringsAsFactors = FALSE)
    }

    rows <- list()
    seen <- character(0)

    for (i in seq_along(coef_name)) {

      v <- variable[i]

      # a factor's reference row is emitted the first time that factor is reached, so it lands just
      # above its own first fitted level
      if (v %in% names(ref_lvl) && !(v %in% seen)) {
        rows[[length(rows) + 1]] <- row(paste0(v, ref_lvl[[v]]), v, ref_lvl[[v]],
                                        TRUE, 0, NA_real_, NA_real_)
      }
      seen <- c(seen, v)

      if (v == "(Intercept)") next

      rows[[length(rows) + 1]] <- row(
        term = coef_name[i],
        variable = v,
        level = if (v %in% names(ref_lvl)) substring(coef_name[i], nchar(v) + 1) else NA_character_,
        is_reference = FALSE,
        estimate = cf[coef_name[i], "Estimate"],
        se = cf[coef_name[i], "Std. Error"],
        p_wald = if (is.na(p_col)) NA_real_ else cf[coef_name[i], p_col])
    }

    # a reference row has no interval, which exp() of an NA standard error already produces
    do.call(rbind, rows)
  }))
}

# tidy the random intercepts of mixed fits: SD with profile interval, median odds ratio, odds range
tidy_random_effects <- function(fits, arm) {

  mor <- function(sd) exp(sqrt(2) * qnorm(0.75) * sd)

  do.call(rbind, lapply(names(fits), function(nm) {

    fit <- fits[[nm]]
    vc <- as.data.frame(lme4::VarCorr(fit))
    if (!all(vc$var1 == "(Intercept)" & is.na(vc$var2))) {
      stop("Fit ", nm, " has random effects other than scalar intercepts")
    }

    # profile likelihood intervals of the intercept SDs, rows named sd_(Intercept)|<grouping factor>
    ci <- confint(fit, parm = "theta_", method = "profile", oldNames = FALSE)
    i <- match(paste0("sd_(Intercept)|", vc$grp), rownames(ci))

    data.frame(arm = arm,
               fit = nm,
               grp = vc$grp,
               n_groups = as.integer(lme4::ngrps(fit)[vc$grp]),
               sd = vc$sdcor,
               sd_ci_low = ci[i, 1],
               sd_ci_high = ci[i, 2],
               median_or = mor(vc$sdcor),
               median_or_ci_low = mor(ci[i, 1]),
               median_or_ci_high = mor(ci[i, 2]),
               odds_range_low = exp(-qnorm(0.975) * vc$sdcor),
               odds_range_high = exp(qnorm(0.975) * vc$sdcor),
               stringsAsFactors = FALSE)
  }))
}

# round the double columns of a table and write its p-value columns in scientific notation
round_table <- function(df, digits = 3, p_cols = character(0)) {
  for (p in p_cols) df[[p]] <- ifelse(is.na(df[[p]]), NA_character_, sprintf("%.2e", df[[p]]))
  dbl <- vapply(df, is.double, logical(1))
  df[dbl] <- lapply(df[dbl], round, digits)
  df
}

####################################################################################################

##### COX MODELING OF CIVIC HYPOTHESES
####################################################################################################

# split an ONCOTREE_CODE string of src/civic_parsing.R into its codes and optional receptor tag
parse_subtypes <- function(subtype_string) {

  # split into oncotree substring and optional receptor status substring
  opt_split <- strsplit(subtype_string, " ", fixed = TRUE)[[1]]

  if (length(opt_split) == 1) {
    # case without receptor status substring, further split into oncotree codes
    otc_split <- strsplit(opt_split[[1]], ",", fixed = TRUE)[[1]]
    return(list(oncotree = otc_split, receptors = NULL))
  } else if (length(opt_split) == 2) {
    # case with receptor status substring, first split further into oncotree codes
    otc_split <- strsplit(opt_split[1], ",", fixed = TRUE)[[1]]
    # check receptor string format convert to format expected by eligibility checker
    rec <- opt_split[2]
    if (substr(rec, 1, 1) == "(" & substr(rec, nchar(rec), nchar(rec)) == ")") {
      rec <- substr(rec, 2, nchar(rec) - 1)
      rec <- paste0("receptor_status:", rec)
      return(list(oncotree = otc_split, receptors = rec))
    } else {
      stop("receptor string given in wrong format")
    }
  } else {
    stop("subtype string given in wrong format")
  }

}

#' Select the CHORD patients a single hypothesis on a genomic event can be evaluated on
#'
#' Requirements, applied in this order: one CHORD sample per patient; a risk score for that sample;
#' valid sex and age; optionally no medication before MSK; the hypothesis's receptor status (breast
#' items), ONCOTREE codes and sample type; a known stage, optionally one of `stage_labels`; at most
#' `max_acquisition_lag` days between sample acquisition and day 0, as the genomic profile describes
#' the tumour at acquisition; a valid treatment timeline. Day 0 is the first sequencing report,
#' which is also where CHORD's `OS_MONTHS` starts.
#'
#' In predictive mode, patients exposed to an agent of interest before day 0 are removed as well,
#' as they cannot contribute an untreated period. Their IDs are returned.
#'
#' @param first_treatment_starts Patient x agent matrix of the earliest start day of each agent, `NA`
#'   if never given. Written, like the next three, by `src/prep_chord_treatment.R`.
#' @param last_treatment_stops Patient x agent matrix of the latest stop day of each agent, `NA` if
#'   never given.
#' @param pre_seq_total_days Patient x agent matrix of the total days on each agent before day 0.
#' @param post_seq_total_days Patient x agent matrix of the total days on each agent after day 0.
#' @param sample_treatment_metadata The per-sample treatment metadata table written by
#'   `src/prep_chord_treatment.R`.
#' @param patient_metadata CHORD's clinical patient table.
#' @param sample_metadata CHORD's clinical sample table.
#' @param req_agents Character vector of agents for a predictive hypothesis, `NA` when prognostic.
#' @param req_untreated_pre_MSK Logical, whether to keep only patients with no pre-MSK medication.
#' @param sample_type_labels Character vector of the sample types to keep, `"Primary"` and/or
#'   `"Metastasis"`.
#' @param oncotree_labels Character vector of the ONCOTREE codes to keep.
#' @param stage_labels Character vector of the stages to keep, from `"localized"`, `"regional"` and
#'   `"distant"`, or `NULL` when the hypothesis does not specify any.
#' @param receptor_status Character scalar of the form `"receptor_status:HER2[+/-/?]_HR[+/-/?]"`, or
#'   `NULL` when the hypothesis does not specify any.
#' @param max_acquisition_lag Positive integer or `NULL`, the tolerated acquisition-to-day-0 gap in
#'   days.
#' @param is_prognostic Logical, whether the hypothesis has no treatment axis.
#' @param simulated_samples Character vector of SAMPLE_IDs holding a risk score for this genomic
#'   event.
#'
#' @return A character scalar naming the filter that emptied the cohort, or a list of `ids` and the
#'   aligned patient, sample, treatment and prior-exposure data the downstream helpers consume.
#'
get_eligible_patients <- function(first_treatment_starts, last_treatment_stops,
                                  pre_seq_total_days, post_seq_total_days,
                                  sample_treatment_metadata, patient_metadata, sample_metadata,
                                  req_agents, req_untreated_pre_MSK = FALSE,
                                  sample_type_labels = "Primary",
                                  oncotree_labels, stage_labels = NULL, receptor_status = NULL,
                                  max_acquisition_lag = NULL, is_prognostic, simulated_samples) {

  # run input checks
  if (!{x <- unlist(first_treatment_starts, use.names = FALSE); is.numeric(x) && all(is.na(x) | (is.finite(x) & x == floor(x)))}) stop("first_treatment_starts must contain only integers or NA")
  if (!{x <- unlist(last_treatment_stops, use.names = FALSE); is.numeric(x) && all(is.na(x) | (is.finite(x) & x == floor(x))) && identical(dim(last_treatment_stops), dim(first_treatment_starts)) && identical(rownames(last_treatment_stops), rownames(first_treatment_starts)) && identical(colnames(last_treatment_stops), colnames(first_treatment_starts))}) stop("last_treatment_stops must contain only integers or NA and have identical row/colnames to first_treatment_starts")
  if (!{x <- unlist(pre_seq_total_days, use.names = FALSE); is.numeric(x) && !anyNA(x) && all(is.finite(x) & x >= 0 & x == floor(x)) && identical(dim(pre_seq_total_days), dim(first_treatment_starts)) && identical(rownames(pre_seq_total_days), rownames(first_treatment_starts)) && identical(colnames(pre_seq_total_days), colnames(first_treatment_starts))}) stop("pre_seq_total_days must contain only non-negative integers (no NA) and have identical row/colnames to first_treatment_starts")
  if (!{x <- unlist(post_seq_total_days, use.names = FALSE); is.numeric(x) && !anyNA(x) && all(is.finite(x) & x >= 0 & x == floor(x)) && identical(dim(post_seq_total_days), dim(first_treatment_starts)) && identical(rownames(post_seq_total_days), rownames(first_treatment_starts)) && identical(colnames(post_seq_total_days), colnames(first_treatment_starts))}) stop("post_seq_total_days must contain only non-negative integers (no NA) and have identical row/colnames to first_treatment_starts")
  if (!{all(c("PATIENT_ID", "SAMPLE_ID", "sample_type", "single_sample", "diagnosis_date", "acquisition_date", "sequencing_date", "pretreated", "unique_agent_sequence", "treatment_valid") %in% colnames(sample_treatment_metadata)) && all(rownames(first_treatment_starts) %in% sample_treatment_metadata[["PATIENT_ID"]])}) stop("sample_treatment_metadata must contain all required columns and its PATIENT_ID column must include all rownames of first_treatment_starts")
  if(!is.data.frame(patient_metadata) || !all(c("PATIENT_ID","PRIOR_MED_TO_MSK", "HR", "HER2", "GENDER", "CURRENT_AGE_DEID", "OS_MONTHS", "OS_STATUS") %in% colnames(patient_metadata))) stop("'patient_metadata' must be a data.frame with cols PATIENT_ID, PRIOR_MED_TO_MSK, HR, HER2")
  if(!is.data.frame(sample_metadata) || !all(c("PATIENT_ID","SAMPLE_ID","SAMPLE_TYPE", "CANCER_TYPE", "ONCOTREE_CODE","CLINICAL_SUMMARY","TMB_NONSYNONYMOUS") %in% colnames(sample_metadata))) stop("'sample_metadata' must be a data.frame with cols PATIENT_ID, SAMPLE_ID, SAMPLE_TYPE, CANCER_TYPE, ONCOTREE_CODE, CLINICAL_SUMMARY, TMB_NONSYNONYMOUS")
  if (!(is_prognostic || (is.character(req_agents) && !any(is.na(req_agents)) && all(req_agents %in% unique(colnames(first_treatment_starts)))))) stop("'req_agents' must be NA (prognostic mode) or a character vector with all entries mapping to treatment data colnames")
  if(!is.logical(req_untreated_pre_MSK) || length(req_untreated_pre_MSK) != 1L || is.na(req_untreated_pre_MSK)) stop("'req_untreated_pre_MSK' must be TRUE/FALSE")
  if(!is.character(sample_type_labels) || any(is.na(sample_type_labels)) || any(!sample_type_labels %in% c("Primary", "Metastasis"))) stop("'sample_type_labels' must be a character vector with 'Primary' and/or 'Metastasis'")
  if(!is.character(oncotree_labels) || any(is.na(oncotree_labels)) || any(!oncotree_labels %in% sample_metadata$ONCOTREE_CODE)) stop("'oncotree_labels' must be a character vector with all entries mapping to codes in sample metadata")
  if(!is.null(stage_labels) && (!is.character(stage_labels) || any(is.na(stage_labels)) || any(!stage_labels %in% c("localized", "regional", "distant")))) stop("'stage_labels' must be NULL or a character vector from one or more of 'localized', 'regional', 'distant'")
  if (!(is.null(max_acquisition_lag) || (is.numeric(max_acquisition_lag) && length(max_acquisition_lag) == 1L && !is.na(max_acquisition_lag) && is.finite(max_acquisition_lag) && max_acquisition_lag > 0 && max_acquisition_lag == floor(max_acquisition_lag)))) stop("maximum_acquisition_day0_lag must be NULL or a positive integer")
  if (!is.character(simulated_samples) || any(is.na(simulated_samples)) || length(simulated_samples) == 0L) stop("'simulated_samples' must be a non-empty character vector of SAMPLE_IDs with risk coverage for this hypothesis's genomic event")
  
  # exclude patients with more than 1 sample
  multi_sample_patients <- sample_metadata$PATIENT_ID[which(duplicated(sample_metadata$PATIENT_ID))]
  valid_patients <- patient_metadata[which(patient_metadata$PATIENT_ID %in% setdiff(patient_metadata$PATIENT_ID, multi_sample_patients)), ]
  if (nrow(valid_patients) == 0) {return("no eligible patient found after excluding multi-sample patients")}
  rownames(valid_patients) <- valid_patients$PATIENT_ID
  valid_samples <- sample_metadata[which(sample_metadata$PATIENT_ID%in% valid_patients$PATIENT_ID), ]
  rownames(valid_samples) <- valid_samples$PATIENT_ID

  # restrict patients to those with available risk estimates
  valid_samples <- valid_samples[which(valid_samples$SAMPLE_ID %in% simulated_samples), , drop = FALSE]
  valid_patients <- valid_patients[which(valid_patients$PATIENT_ID %in% valid_samples$PATIENT_ID), , drop = FALSE]
  if (nrow(valid_patients) == 0) {return("no eligible patient found after filter for having risk estimates")}

  # exclude patients with invalid or missing gender/age
  valid_patients <- valid_patients[which(!is.na(valid_patients$GENDER) & valid_patients$GENDER %in% c("Female", "Male")), ]
  valid_patients <- valid_patients[which({a <- valid_patients$CURRENT_AGE_DEID; !is.na(a) & is.finite(a) & a == floor(a)}), ]
  if (nrow(valid_patients) == 0) {return("no eligible patient found after enforcing valid gender and age")}
  valid_samples <- valid_samples[which(valid_samples$PATIENT_ID %in% valid_patients$PATIENT_ID), ]

  # optionally exclude patients based on treatment prior to MSK
  if (req_untreated_pre_MSK) {valid_patients <- valid_patients[which(valid_patients$PRIOR_MED_TO_MSK == "No prior medications"), ]; if (nrow(valid_patients) == 0) {return("no eligible patient found after excluding pre-MSK treated patients")}}

  # optionally exclude patients based on receptor status (should be relevant mainly for breast cancer)
  # expected format: "receptor_status:HER2[+/-/?]_HR[+/-/?]"
  if (!is.null(receptor_status)) {
    if (!grepl("receptor_status:", receptor_status, fixed = TRUE)) {stop("Receptor status given in wrong format")}
    rs <- gsub("receptor_status:", "", receptor_status)
    rs <- strsplit(rs, "_")[[1]]
    if (length(rs) == 2) {
      her2_req <- gsub("HER2", "", rs[1])
      if (her2_req %in% c("+", "-", "?")) {
        if (her2_req %in% c("+", "-")) {
          valid_patients <- valid_patients[which(!is.na(valid_patients$HER2)), ]
          valid_patients <- valid_patients[which(valid_patients$HER2 %in% c("Yes", "No")), ]
          if (her2_req == "+") {
            valid_patients <- valid_patients[which(valid_patients$HER2 == "Yes"), ]
          } else if (her2_req == "-") {
            valid_patients <- valid_patients[which(valid_patients$HER2 == "No"), ]
          }
        }
      } else {
        stop("Receptor status given in wrong format")
      }
      hr_req <- gsub("HR", "", rs[2])
      if (hr_req %in% c("+", "-", "?")) {
        if (hr_req %in% c("+", "-")) {
          valid_patients <- valid_patients[which(!is.na(valid_patients$HR)), ]
          valid_patients <- valid_patients[which(valid_patients$HR %in% c("Yes", "No")), ]
          if (hr_req == "+") {
            valid_patients <- valid_patients[which(valid_patients$HR == "Yes"), ]
          } else if (hr_req == "-") {
            valid_patients <- valid_patients[which(valid_patients$HR == "No"), ]
          }
        }
      } else {
        stop("Receptor status given in wrong format")
      }
    } else {
      stop("Receptor status given in wrong format")
    }
    if (nrow(valid_patients) == 0) {return("no eligible patient found after filtering for receptor status specification")}
  }

  # exclude based on cancer type
  valid_samples <- valid_samples[which(valid_samples$ONCOTREE_CODE %in% oncotree_labels), ]
  if (nrow(valid_samples) == 0) {return("no eligible patient found after filtering for cancer type")}

  # exclude based on sample type
  valid_samples <- valid_samples[which(valid_samples$SAMPLE_TYPE %in% sample_type_labels), ]
  if (nrow(valid_samples) == 0) {return("no eligible patient found after filtering for sample type")}

  # recode clinical summary
  valid_samples$CLINICAL_SUMMARY[which(valid_samples$CLINICAL_SUMMARY %in% c("Unknown/Unstaged", "Unstaged Unknown"))] <- NA
  valid_samples$CLINICAL_SUMMARY[which(valid_samples$CLINICAL_SUMMARY %in% c("In Situ", "Localized"))] <- "localized"
  valid_samples$CLINICAL_SUMMARY[which(valid_samples$CLINICAL_SUMMARY %in% c("Regional Both 2 and 3", "Regional by Direct Extension", "Regional Nos", "Regional To Lymph Nodes", "Regional,Direct Extension", "Regional,Extension and Nodes", "Regional,Lymph Nodes Only"))] <- "regional"
  valid_samples$CLINICAL_SUMMARY[which(valid_samples$CLINICAL_SUMMARY %in% c("Distant", "Distant Metastases/Systemic Disease"))] <- "distant"

  # exclude samples with missing staging
  valid_samples <- valid_samples[which(!is.na(valid_samples$CLINICAL_SUMMARY)), ]
  if (nrow(valid_samples) == 0) {return("no eligible patient found after excluding missing/unstaged patients")}

  # optionally further subset to specific stage label(s)
  if (!is.null(stage_labels)) {
    valid_samples <- valid_samples[which(valid_samples$CLINICAL_SUMMARY %in% stage_labels), ]
    if (nrow(valid_samples) == 0) {return("no eligible patient found after filtering for staging")}
  }

  # map exclusions back to patient level
  valid_patients <- valid_patients[which(valid_patients$PATIENT_ID %in% valid_samples$PATIENT_ID), ]
  valid_treatment_metadata <- sample_treatment_metadata[which(sample_treatment_metadata$PATIENT_ID %in% valid_samples$PATIENT_ID), ]
  if (nrow(valid_patients) == 0) {return("no eligible patient found")}
  rownames(valid_treatment_metadata) <- valid_treatment_metadata$PATIENT_ID

  # exclude patients whose sample acquisition -> sequencing-report lag exceeds the allowed maximum
  if (!is.null(max_acquisition_lag)) {
    acq_lag <- valid_treatment_metadata$sequencing_date - valid_treatment_metadata$acquisition_date
    if (any(is.na(acq_lag))) {stop("NA acquisition/sequencing date encountered while computing acquisition-to-day0 lag")}
    if (any(acq_lag < 0)) {stop("found sequencing_date before acquisition_date (data error)")}
    keep_lag <- valid_treatment_metadata$PATIENT_ID[acq_lag <= max_acquisition_lag]
    valid_treatment_metadata <- valid_treatment_metadata[which(valid_treatment_metadata$PATIENT_ID %in% keep_lag), ]
    valid_patients <- valid_patients[which(valid_patients$PATIENT_ID %in% keep_lag), ]
    if (nrow(valid_patients) == 0) {return("no eligible patient found after exclusion based on sampling lag")}
    valid_samples <- valid_samples[which(valid_samples$PATIENT_ID %in% keep_lag), ]
  }

  # exclude cases without treatment timeline
  # this is only a hard requirement for predictive mode, but in order to allow for n_prior_agents covariate adjustment also in the prognostic case, we do it here unconditionally
  valid_treatment_metadata <- valid_treatment_metadata[which(valid_treatment_metadata$treatment_valid), ]
  valid_patients <- valid_patients[which(valid_patients$PATIENT_ID %in% valid_treatment_metadata$PATIENT_ID), ]
  if (nrow(valid_patients) == 0) {return("no eligible patient found after excluding patients with missing treatment data")}
  valid_samples <- valid_samples[which(valid_samples$PATIENT_ID %in% valid_treatment_metadata$PATIENT_ID), ]

  # row-subset the treatment matrices to the eligible patients
  first_treatment_starts <- first_treatment_starts[valid_patients$PATIENT_ID, , drop = FALSE]
  last_treatment_stops <- last_treatment_stops[valid_patients$PATIENT_ID, , drop = FALSE]
  pre_seq_total_days <- pre_seq_total_days[valid_patients$PATIENT_ID, , drop = FALSE]
  post_seq_total_days <- post_seq_total_days[valid_patients$PATIENT_ID, , drop = FALSE]

  # for each patient, count how many unique agents they got administered prior to day 0
  n_prior_agents <- rowSums(pre_seq_total_days[, , drop = FALSE] > 0)

  # prognostic mode: no treatment exposure of interest, so none of the req_agents-specific
  # logic below applies (column subsetting, prior-T exclusion, timing resolution) - return early
  if (is_prognostic) {
    ids <- valid_patients$PATIENT_ID
    return(list(
      ids = ids,
      valid_patients = valid_patients[ids, ],
      valid_samples = valid_samples[ids, ],
      valid_treatment_meta = valid_treatment_metadata[ids, ],
      first_treatment_starts = NULL,
      last_treatment_stops = NULL,
      post_seq_total_days = NULL,
      n_prior_agents = n_prior_agents[ids],
      priorT_excluded_ids = character(0),
      n_excl_priorT = NA_integer_,
      is_prognostic = TRUE
    ))
  }

  # subset treatment data to the agents of interest
  first_treatment_starts <- first_treatment_starts[, req_agents, drop = FALSE]
  last_treatment_stops <- last_treatment_stops[, req_agents, drop = FALSE]
  pre_seq_total_days <- pre_seq_total_days[, req_agents, drop = FALSE]
  post_seq_total_days <- post_seq_total_days[, req_agents, drop = FALSE]

  # of patients who are generally eligible, who was administered any treatment of interest prior to day 0?
  prior_T <- rowSums(pre_seq_total_days) > 0

  # get their IDs to later check if exclusion by prior treatment is associated with the presence
  # of the genomic event
  priorT_excluded_ids <- rownames(first_treatment_starts)[prior_T]

  # subset treatment data for those who did not get treatment of interest before day 0
  keep <- !prior_T
  first_treatment_starts <- first_treatment_starts[keep, , drop = FALSE]
  last_treatment_stops <- last_treatment_stops[keep, , drop = FALSE]
  pre_seq_total_days <- pre_seq_total_days[keep, , drop = FALSE]
  post_seq_total_days <- post_seq_total_days[keep, , drop = FALSE]
  if (nrow(first_treatment_starts) == 0) {return("no eligible patient found after excluding patients treated with the agents of interest before day 0")}

  # return eligible patients' data, metadata and exclusion record
  ids <- rownames(first_treatment_starts)
  list(
    ids = ids,
    valid_patients = valid_patients[ids, ],
    valid_samples = valid_samples[ids, ],
    valid_treatment_meta = valid_treatment_metadata[ids, ],
    first_treatment_starts = first_treatment_starts,
    last_treatment_stops = last_treatment_stops,
    post_seq_total_days = post_seq_total_days,
    n_prior_agents = n_prior_agents[ids],
    priorT_excluded_ids = priorT_excluded_ids,
    n_excl_priorT = length(priorT_excluded_ids),
    is_prognostic = FALSE
  )

}

#' Resolve when each eligible patient started and stopped the treatment of interest
#'
#' A single agent gives its own first start and last stop. `"OR"` (substitutes) gives the earliest
#' start and the latest stop across the agents given. `"AND"` (combination) gives the window in
#' which all agents overlap, which must hold at least one day. A patient who received only part of
#' a combination, or all of it but never concurrently, did not receive the treatment of interest.
#' They are kept in the cohort and counted as untreated.
#'
#' @param elig The list returned by `get_eligible_patients()` in predictive mode.
#' @param req_agents Character vector of the agents of interest.
#' @param req_agents_relationship `"AND"`, `"OR"`, or `NULL` for a single agent.
#'
#' @return A data frame of `PATIENT_ID`, `t_first` and `t_last`, the latter two `NA` for patients
#'   counted as untreated. The attribute `"n_nonconcurrent_untreated"` counts the combination
#'   patients who received every agent but never concurrently.
#'
get_treatment_timing <- function(elig, req_agents, req_agents_relationship = NULL) {

  # validate that the agent relationship is consistent with the number of agents
  # a NULL relationship is only meaningful for a single agent; with multiple agents
  # it must be explicitly declared as AND (combination) or OR (substitute), otherwise
  # timing would silently collapse to the first agent's column only
  if (length(req_agents) > 1L) {
    if (is.null(req_agents_relationship) || !req_agents_relationship %in% c("AND", "OR")) {
      stop("req_agents_relationship must be 'AND' or 'OR' when multiple agents are given")
    }
  } else if (!is.null(req_agents_relationship)) {
    stop("req_agents_relationship must be NULL when a single agent is given")
  }

  # subset the eligible patients' treatment data to the agents requested for timing
  if (!all(req_agents %in% colnames(elig$first_treatment_starts))) {
    stop("req_agents must be a subset of the agent columns carried by elig")
  }
  fs <- elig$first_treatment_starts[, req_agents, drop = FALSE]
  ls <- elig$last_treatment_stops[, req_agents, drop = FALSE]
  post <- elig$post_seq_total_days[, req_agents, drop = FALSE]
  ids <- elig$ids

  # make empty vectors for resolved treatment start and stop days per patient
  t_first <- setNames(rep(NA_real_, length(ids)), ids)
  t_last <- setNames(rep(NA_real_, length(ids)), ids)

  # track how many combination patients got every agent but never with overlapping exposure windows
  n_nonconcurrent <- 0L

  # check agent relationship
  if (is.null(req_agents_relationship)) {

    # case of single agent (no relationship)
    # so we just get the first and last days of that single agent (or leave NA if never given)
    tr <- rowSums(post) >= 1
    t_first[tr] <- fs[tr, 1L]; t_last[tr] <- ls[tr, 1L]

  } else if (req_agents_relationship == "AND") {

    # case of combination therapy
    # here "first day" is the first day where all agents are simultaneously administered
    # and "last day" is the last day where all agents are simultaneously administered.
    # patients who received only some of the agents, or all of them but never simultaneously, never
    # received the treatment of interest: they are kept but treated as untreated (t_first/t_last NA)

    # which patients got all agents after day 0?
    all_agents <- rowSums(post >= 1L) == ncol(post)

    # get for each patient the last day where a combination agent was started and the first day where any combination agent was stopped
    tf <- apply(fs, 1L, max); tl <- apply(ls, 1L, min)

    # who got all combination agents and got them simultaneously for at least 1 day?
    concurrent <- all_agents & (tl >= tf + 1L)

    # who got all combination agents but never simultaneously for at least 1 day?
    nonconcurrent <- all_agents & !(tl >= tf + 1L)

    # for those that got them simultaneously for at least 1 day, record when that first simultaneous day was
    t_first[concurrent] <- tf[concurrent]; t_last[concurrent] <- tl[concurrent]

    # all agents given but never simultaneously: retained, treated as untreated, and counted
    n_nonconcurrent <- sum(nonconcurrent)

  } else if (req_agents_relationship == "OR") {

    # case of substitute therapy
    # here, "first day" means the first day where any of the substituting agents was given
    # here, "last day" means the last day where any of the substituting agents was given
    tr <- rowSums(post >= 1L) >= 1L
    t_first[tr] <- apply(fs[tr, , drop=FALSE], 1L, min, na.rm = TRUE)
    t_last[tr] <- apply(ls[tr, , drop=FALSE], 1L, max, na.rm = TRUE)
    if (any(t_last[tr] < t_first[tr])) stop("OR: t_last < t_first (data error)")

  }

  # compile data from all patients (untreated ones, including nonconcurrent combination patients, with NA timing)
  out <- data.frame(PATIENT_ID = ids, t_first = t_first, t_last = t_last, row.names = NULL)
  attr(out, "n_nonconcurrent_untreated") <- n_nonconcurrent
  out
}

#' Derive overall and progression-free survival for the eligible patients
#'
#' OS is CHORD's own `OS_MONTHS`/`OS_STATUS`, converted to days. PFS ends at the first positive
#' progression call strictly after day 0. The calls are NLP-derived and only `"Y"` counts, not `"N"`
#' or `"Indeterminate"`. Without such a call, PFS is OS, so death counts as the outcome event. The
#' same holds, with a warning, for a call dated after the end of follow-up.
#'
#' A patient absent from the progression timeline has unknown progression and keeps PFS `NA`, so OS
#' and PFS have to be subset independently downstream.
#'
#' @param elig The list returned by `get_eligible_patients()`.
#' @param progression_data CHORD's `data_timeline_progression.txt`, as read.
#'
#' @return A data frame of `PATIENT_ID`, `OS_time`, `OS_event`, `PFS_time`, `PFS_event`, times in days.
#'
get_outcomes <- function(elig, progression_data) {

  # get metadata of valid patients
  vp <- elig$valid_patients

  # recode OS status
  os_status <- ifelse(vp$OS_STATUS == "1:DECEASED", 1,
               ifelse(vp$OS_STATUS == "0:LIVING", 0, NA))

  # convert OS months to days
  os_days <- round((365.2425 / 12) * vp$OS_MONTHS)

  # compile
  d <- data.frame(PATIENT_ID = vp$PATIENT_ID,
                  OS_time = os_days, OS_event = os_status,
                  PFS_time = NA_real_, PFS_event = NA_real_)

  # reduce the timeline to the two things the decision below needs, in one pass over it rather than
  # one pass per patient: who appears in it at all, and the first positive progression call strictly
  # after baseline for those who have one
  in_timeline <- d$PATIENT_ID %in% progression_data$PATIENT_ID
  pos <- progression_data[progression_data$PROGRESSION == "Y" & progression_data$START_DATE > 0, ]
  first_pos <- if (nrow(pos) > 0) {
    tapply(pos$START_DATE, pos$PATIENT_ID, min)[d$PATIENT_ID]
  } else {
    rep(NA_real_, nrow(d))
  }
  first_pos <- as.numeric(first_pos)

  # a patient absent from the timeline has unknown progression status and keeps PFS NA. a patient in
  # it without a positive call is progression-free, so death becomes the first event, or they are
  # censored - either way PFS is OS. the remainder progressed, at first_pos
  no_progression <- in_timeline & is.na(first_pos)

  # guard against invalid progression dates after the end of follow-up; these fall back to OS as PFS
  after_followup <- in_timeline & !is.na(first_pos) & first_pos > d$OS_time
  if (any(after_followup)) {
    warning(sprintf("progression after follow-up for %d patient(s), e.g. %s; using OS as PFS",
                    sum(after_followup), paste(utils::head(d$PATIENT_ID[after_followup], 3), collapse = ", ")))
  }

  # patients taking OS as their PFS
  as_os <- no_progression | after_followup
  d$PFS_time[as_os] <- d$OS_time[as_os]
  d$PFS_event[as_os] <- d$OS_event[as_os]

  # patients with an actual progression event recorded within follow-up
  progressed <- in_timeline & !is.na(first_pos) & !after_followup
  d$PFS_time[progressed] <- first_pos[progressed]
  d$PFS_event[progressed] <- 1

  d
}

#' Join eligibility, treatment timing, outcomes, event presence and risk into one per-patient table
#'
#' Event presence and risk are carried in two encodings. `risk_discrete` is a factor with the levels
#' `event_levels`. `risk_score` is `NA` wherever the genomic event was already present, which
#' restricts the continuous analysis to patients without it once the caller drops those rows. The
#' models use the rescaled `risk_score_c = (risk_score - score_centre) / score_scale`, by default
#' the difference from 0.5 in units of 0.1; 0.5 is the score of a risk that cannot be distinguished
#' from the background distribution.
#'
#' Every input is realigned onto `eligible$ids` and checked: the risk vectors are keyed by
#' SAMPLE_ID, everything else by PATIENT_ID.
#'
#' @param eligible The list returned by `get_eligible_patients()`.
#' @param treatment_times The data frame from `get_treatment_timing()`, ignored when prognostic.
#' @param outcomes The data frame from `get_outcomes()`.
#' @param risks List of `ids`, `discrete` and `score` for one genomic event, all keyed by SAMPLE_ID.
#' @param event_levels The levels of the discrete encoding, reference first.
#' @param covariate_levels Named list of the levels of each categorical covariate, reference first.
#' @param tmb_breaks Named list of bin edges for each TMB binning named in `covariate_levels`.
#' @param score_centre The score value the rescaled covariate is centred on.
#' @param score_scale The score difference that one unit of the rescaled covariate represents.
#'
#' @return A data frame with one row per patient, carrying the covariates, both outcomes, the
#'   treatment start and both encodings. `t_last` is not carried, since a treatment counts as
#'   given for the rest of follow-up once started.
#'
assemble_cohort <- function(eligible, treatment_times, outcomes, risks, event_levels,
                            covariate_levels, tmb_breaks, score_centre = 0.5, score_scale = 0.1) {

  # get patient IDs and patient/sample metadata
  ids <- eligible$ids
  vp <- eligible$valid_patients
  vs <- eligible$valid_samples

  # perform sanity checks on metadata
  if (!setequal(ids, vp$PATIENT_ID)) stop("valid_patients$PATIENT_ID != eligible$ids")
  if (!setequal(ids, vs$PATIENT_ID)) stop("valid_samples$PATIENT_ID != eligible$ids")
  rownames(vp) <- vp$PATIENT_ID; vp <- vp[ids, ]
  rownames(vs) <- vs$PATIENT_ID; vs <- vs[ids, ]
  if (!identical(vp$PATIENT_ID, ids)) stop("failed to align valid_patients")
  if (!identical(vs$PATIENT_ID, ids)) stop("failed to align valid_samples")

  # perform sanity checks on outcome data
  if (!setequal(ids, outcomes$PATIENT_ID)) stop("outcomes$PATIENT_ID != eligible$ids")
  rownames(outcomes) <- outcomes$PATIENT_ID; outcomes <- outcomes[ids, ]
  if (!identical(outcomes$PATIENT_ID, ids)) stop("failed to align outcomes")

  # if predictive, perform sanity checks on treatment data
  if (!eligible$is_prognostic) {
    if (!setequal(ids, treatment_times$PATIENT_ID)) stop("treatment_times$PATIENT_ID != eligible$ids")
    rownames(treatment_times) <- treatment_times$PATIENT_ID
    treatment_times <- treatment_times[ids, ]
    if (!identical(treatment_times$PATIENT_ID, ids)) stop("failed to align treatment_times")
  }

  # get risk data
  risk_sample_ids <- risks$ids
  risk_discrete <- risks$discrete
  risk_score <- risks$score

  # sanity checks on the risks object
  if (!identical(names(risk_discrete), risk_sample_ids)) stop("names(risks$discrete) != risks$ids")
  if (!identical(names(risk_score), risk_sample_ids)) stop("names(risks$score) != risks$ids")

  # check that we have risk data from all relevant patients' samples
  cohort_sample_ids <- vs$SAMPLE_ID
  missing_ids <- setdiff(cohort_sample_ids, risk_sample_ids)
  if (length(missing_ids) > 0) stop("missing risk scores")

  # subset + reorder both encodings to match `ids`, then confirm exact alignment
  risk_discrete <- risk_discrete[cohort_sample_ids]
  risk_score <- risk_score[cohort_sample_ids]
  if (!identical(names(risk_discrete), cohort_sample_ids)) stop("failed to align risks$discrete")
  if (!identical(names(risk_score), cohort_sample_ids)) stop("failed to align risks$score")

  # tumour mutational burden of the risk-scored sample. every binning the caller defines is built,
  # and the cancer type's adjustment set defined in the main script decides which one enters its models
  tmb <- as.numeric(vs$TMB_NONSYNONYMOUS)
  if (anyNA(tmb)) stop("missing TMB_NONSYNONYMOUS for ", sum(is.na(tmb)), " cohort sample(s)")
  tmb_binned <- lapply(names(tmb_breaks), function(b)
    cut(tmb, breaks = tmb_breaks[[b]], labels = covariate_levels[[b]]))
  names(tmb_binned) <- names(tmb_breaks)

  # the categorical covariates get their fixed level sets, reference first, so every model sees the
  # same contrasts. a value outside the declared levels would silently become NA, so it stops instead
  sex <- factor(vp$GENDER, levels = covariate_levels$sex)
  stage <- factor(vs$CLINICAL_SUMMARY, levels = covariate_levels$stage)
  if (anyNA(sex)) stop("unexpected sex value(s): ", paste(unique(vp$GENDER[is.na(sex)]), collapse = ", "))
  if (anyNA(stage)) stop("unexpected stage value(s): ", paste(unique(vs$CLINICAL_SUMMARY[is.na(stage)]), collapse = ", "))

  # the discrete encoding gets its fixed level set too, reference first, for the same reason. a
  # label outside it (e.g. a "low_risk" from a score of exactly 0) would otherwise become NA silently
  event <- factor(risk_discrete, levels = event_levels)
  if (anyNA(event)) stop("unexpected presence/risk label(s): ", paste(unique(risk_discrete[is.na(event)]), collapse = ", "))

  # assemble all data
  cohort <- data.frame(
    PATIENT_ID = ids,
    SAMPLE_ID = cohort_sample_ids,
    age = vp$CURRENT_AGE_DEID,
    sex = sex,
    stage = stage,
    cancer_type = vs$CANCER_TYPE,
    n_prior = eligible$n_prior_agents[ids],
    tmb = tmb,
    tmb_binned,
    OS_time = outcomes$OS_time, OS_event = outcomes$OS_event,
    PFS_time = outcomes$PFS_time, PFS_event = outcomes$PFS_event,
    t_first = if (eligible$is_prognostic) NA_real_ else treatment_times$t_first,
    risk_discrete = event,
    risk_score = as.numeric(risk_score),
    risk_score_c = (as.numeric(risk_score) - score_centre) / score_scale
  )

  # return assembled data
  return(cohort)
  
}

#' Test whether patients with the genomic event got the treatment of interest at a different rate
#'
#' A strong difference means treatment was effectively allocated on the genomic event, which
#' confounds the interaction. Reported as a caveat alongside the fit, not acted on.
#'
#' @param cohort The analysed cohort, carrying `risk_discrete` and `t_first`.
#'
#' @return One-row data frame: the treated proportions among patients with the genomic event and
#'   among the others, their difference, the odds ratio (conditional maximum likelihood estimate of
#'   `fisher.test()`; above 1 the genomic event is more common among the treated) and the Fisher
#'   p-value. All `NA` if the discrete encoding has no `"present"` level.
#'
treatment_event_coocurrence <- function(cohort) {

  # check that present is an existent level of the discrete encoding, return NA otherwise
  if (!"present" %in% levels(cohort$risk_discrete))
    return(data.frame(treat_prop_in_Mpos = NA_real_, treat_prop_in_Mneg = NA_real_,
                      prop_diff = NA_real_, odds_ratio = NA_real_, fisher_p = NA_real_))

  # get which patients ever got the treatment...
  ever_T <- !is.na(cohort$t_first)

  # ... and which ones have the genomic event at diagnosis
  grp <- cohort$risk_discrete == "present"

  # prep that data for Fisher's test and perform test
  x1 <- sum(ever_T & grp); n1 <- sum(grp)
  x2 <- sum(ever_T & !grp); n2 <- sum(!grp)
  ft <- fisher.test(matrix(c(x1, n1 - x1, x2, n2 - x2), 2))

  # return results
  data.frame(treat_prop_in_Mpos = x1 / max(n1, 1), treat_prop_in_Mneg = x2 / max(n2, 1),
             prop_diff = x1 / max(n1, 1) - x2 / max(n2, 1),
             odds_ratio = unname(ft$estimate), fisher_p = ft$p.value)
}

#' Test whether the genomic event is more common among patients excluded for pre-day-0 exposure
#'
#' If it is, the genomic event may be treatment-induced and the retained cohort a selected one.
#' Reported as a caveat alongside the fit, not acted on. SAMPLE_IDs are cut to their first 9
#' characters, the PATIENT_ID.
#'
#' @param retained_ids Character vector of the PATIENT_IDs kept in the analysed cohort.
#' @param excluded_ids Character vector of the PATIENT_IDs dropped for pre-day-0 exposure.
#' @param discrete_risks Named character vector of discrete labels (present, high or normal risk),
#'   keyed by SAMPLE_ID.
#'
#' @return One-row data frame: both group sizes, the proportion with the genomic event in each,
#'   the odds ratio (conditional maximum likelihood estimate of `fisher.test()`; above 1 the
#'   genomic event is more common among the excluded) and the Fisher p-value, the last four `NA`
#'   if nobody was excluded.
#'
prior_treatment_exclusion_event_coocurrence <- function(retained_ids, excluded_ids, discrete_risks) {

  # check if any patients were excluded because they received treatment of interest prior to day 0, if not, return NA test result
  if (length(excluded_ids) == 0)
    return(data.frame(excl_n = 0L, incl_n = length(retained_ids),
                      excl_Mpos_prop = NA_real_, incl_Mpos_prop = NA_real_,
                      odds_ratio = NA_real_, fisher_p = NA_real_))

  # get risk IDs from sample to patient level
  names(discrete_risks) <- substr(names(discrete_risks), 1, 9)

  # check if we have the discrete label for all
  missing <- setdiff(c(retained_ids, excluded_ids), names(discrete_risks))
  if (length(missing) > 0) stop("missing risk data for coocurrence test")

  # get the discrete labels of excluded and retained cases
  me <- discrete_risks[excluded_ids]
  mr <- discrete_risks[retained_ids]

  # from it, get T/F whether the genomic event is present
  me <- me == "present"
  mr <- mr == "present"

  # prep data for Fisher's test and execute
  x1 <- sum(me); n1 <- length(me); x2 <- sum(mr); n2 <- length(mr)
  ft <- fisher.test(matrix(c(x1, n1 - x1, x2, n2 - x2), 2))

  # return results
  data.frame(excl_n = n1, incl_n = n2,
             excl_Mpos_prop = x1 / max(n1, 1), incl_Mpos_prop = x2 / max(n2, 1),
             odds_ratio = unname(ft$estimate), fisher_p = ft$p.value)
}

#' Decide whether one (hypothesis x risk_mode x outcome) cell can be fitted stably
#'
#' The cell fails, in this order, on: non-positive follow-up; no outcome events; fewer than
#' `min_cell_events` outcome events in a level of the discrete encoding (per treatment state if
#' predictive) or in a treatment state (score, predictive); a constant score; fewer than
#' `min_covariate_level_events` outcome events in a level of a categorical covariate, or a constant
#' continuous one; fewer than `min_total_epp` outcome events per model parameter. An outcome event
#' counts as treated if treatment started strictly before it.
#'
#' The adjusting covariates are fixed per cancer type and are never reduced here. Every cohort
#' carries exactly one cancer type: the analysis only tests hypotheses that name one, and no
#' ONCOTREE code in CHORD maps to more than one CANCER_TYPE. The start-stop data and the formula are
#' built by `build_model_data()` from this function's output.
#'
#' @param cohort One-row-per-patient data frame from `assemble_cohort()`, already carrying a `risk`
#'   column for the current mode (factor for discrete, numeric for score) with its NA cases (score
#'   mode: genomic event present) already dropped by the caller.
#' @param risk_mode `"discrete"` or `"score"`.
#' @param outcome Column stem of the current outcome, e.g. `"OS"` or `"PFS"` (resolves `<stem>_time`
#'   and `<stem>_event`). The gate evaluates exactly ONE outcome per call.
#' @param is_prognostic `TRUE` for prognostic hypotheses (no treatment axis, `t_first` all `NA`).
#' @param secondary_covars Character vector of the adjusting covariates (NOT risk, NOT cancer_type).
#'   Categorical ones must be factors carrying their fixed level set, reference first.
#' @param min_cell_events Minimum outcome events per level of the discrete encoding, per treatment
#'   state if predictive.
#' @param min_covariate_level_events Minimum outcome events per level of each categorical covariate.
#' @param tr_after_event_possible `TRUE` when treatment may legitimately start after the outcome
#'   event (PFS), which disables the treatment-after-event integrity check.
#' @param min_total_epp Minimum outcome events per model parameter, applied as the terminal gate.
#'
#' @return A list of `passed`, `record`, `cohort` and `model_spec`. On failure the latter two are
#'   `NULL` and `record$fail_reason` is set; `record` is always populated for logging.
#'
run_feasibility_gate <- function(cohort,
                                 risk_mode,
                                 outcome,
                                 is_prognostic,
                                 secondary_covars,
                                 min_cell_events = 10L,
                                 min_covariate_level_events = 10L,
                                 tr_after_event_possible = FALSE,
                                 min_total_epp) {

  # resolve outcome columns
  time_col <- paste0(outcome, "_time")
  event_col <- paste0(outcome, "_event")

  # initialise the gating record (always returned)
  rec <- list(
    outcome = outcome, risk_mode = risk_mode, is_prognostic = is_prognostic,
    passed = FALSE, fail_reason = NA_character_,
    n_input = nrow(cohort), n_final = NA_integer_, n_events_final = NA_integer_,
    epp_events = NA_integer_, epp_params = NA_integer_, epp_value = NA_real_
  )

  # define mini helper to record gating fails
  fail <- function(reason) { rec$fail_reason <<- reason; list(passed = FALSE, record = rec, cohort = NULL, model_spec = NULL) }

  # sanity checks: risk column present without NAs, cohort data has desired covars and outcome as cols without any NAs
  if (!("risk" %in% names(cohort))) stop("cohort must carry a `risk` column for the current mode")
  if (anyNA(cohort$risk)) stop("NA in risk after the caller's NA drop - invariant violation")
  for (cv in secondary_covars) {
    if (!(cv %in% names(cohort))) stop(sprintf("secondary covariate not found in cohort: %s", cv))
    if (anyNA(cohort[[cv]])) stop(sprintf("NA encountered in secondary covariate: %s", cv))
    if (is.character(cohort[[cv]])) stop(sprintf("categorical covariate must be a factor with fixed levels: %s", cv))
  }
  if (anyNA(cohort[[time_col]]) || anyNA(cohort[[event_col]]))
    stop(sprintf("NA encountered in outcome data (%s / %s)", time_col, event_col))

  # guard against non-positive follow-up time
  if (any(cohort[[time_col]] <= 0)) return(fail("zero_follow_up_time"))

  # subset cohort to cases that actually experienced an outcome event (only for counting purposes)
  ev <- cohort[cohort[[event_col]] == 1, , drop = FALSE]
  if (nrow(ev) == 0) return(fail("no_events"))

  # sanity check: if predictive (treatment relevant) and logically outcome does not allow treatment after the outcome event (OS case), verify that assumption
  if (!is_prognostic && !tr_after_event_possible) {
    if (any(!is.na(ev$t_first) & ev$t_first > ev[[time_col]]))
      stop("treatment start after outcome event with tr_after_event_possible = FALSE (data error)")
  }

  # to correctly distribute outcome events onto treatment states, we have to classify whether they happened before or under treatment
  # for that we compare treatment start times to outcome event times, when they tie, we consider the outcome event to have happened before treatment which matches
  # R's time-dependent Cox logic: https://cran.r-project.org/web/packages/survival/vignettes/timedep.pdf
  treated_ev <- !is.na(ev$t_first) & (ev$t_first < ev[[time_col]])

  # the single-cancer-type invariant this gate relies on; the caller guarantees it upstream
  if (length(unique(as.character(cohort$cancer_type))) != 1L)
    stop("cohort spans several cancer types - run_feasibility_gate assumes exactly one")

  if (risk_mode == "discrete") {

    # every level of the discrete encoding is required, as every covariate level is: the analysis
    # reads the full triplet, so a cohort that cannot support one of its levels fails rather than
    # being fitted without it. a prognostic item needs its outcome events per level, a predictive
    # one per level and treatment state, since the level's interaction with treatment is estimated
    # from both
    if (!is.factor(cohort$risk)) stop("discrete presence/risk encoding must be a factor with fixed levels")
    rv <- as.character(ev$risk)
    for (lv in levels(cohort$risk)) {
      in_lv <- rv == lv
      thin <- if (is_prognostic) {
        if (sum(in_lv) < min_cell_events) "all" else character(0)
      } else {
        c("untreated", "treated")[c(sum(in_lv & !treated_ev) < min_cell_events,
                                    sum(in_lv & treated_ev) < min_cell_events)]
      }
      if (length(thin) > 0)
        return(fail(sprintf("insufficient_level_events:%s[%s]", lv, paste(thin, collapse = "|"))))
    }

  } else {
    # score mode: the genomic event's risk is continuous, so there are no level cells. in predictive
    # mode the treatment contrast still needs outcome events on both sides
    if (!is_prognostic) {
      if (sum(!treated_ev) < min_cell_events) return(fail("insufficient_untreated_events"))
      if (sum(treated_ev) < min_cell_events) return(fail("insufficient_treated_events"))
    }
  }

  # a continuous risk score must still vary once the cohort is final
  if (risk_mode == "score" && length(unique(cohort$risk)) < 2) return(fail("event_score_constant"))

  # the adjusting covariates are fixed per cancer type and are not changed here. every categorical
  # one must support each of its levels with enough events, counted on the cohort as it now stands,
  # and every continuous one must vary. otherwise the fit fails: a thin level leaves its coefficient
  # poorly identified, and adjusting differently would give this fit a different model from every
  # other fit of its cancer type
  for (cv in secondary_covars) {
    x <- cohort[[cv]]
    if (is.factor(x)) {
      lev_events <- table(ev[[cv]])
      thin <- names(lev_events)[lev_events < min_covariate_level_events]
      if (length(thin) > 0)
        return(fail(sprintf("insufficient_covariate_events:%s[%s]", cv, paste(thin, collapse = "|"))))
    } else if (length(unique(x)) < 2) {
      return(fail(paste0("constant_covariate:", cv)))
    }
  }

  # last: the global events-per-parameter check

  # get number of params contributed by the covariate of interest, treatment, their interaction and
  # the secondary covars
  event_params <- if (risk_mode == "discrete") (nlevels(cohort$risk) - 1L) else 1L
  treated_params <- if (!is_prognostic) 1L else 0L
  interaction_params <- if (!is_prognostic) event_params else 0L
  sec_params <- 0L
  for (cv in secondary_covars) {
    sec_params <- sec_params + if (is.factor(cohort[[cv]])) (nlevels(cohort[[cv]]) - 1L) else 1L
  }

  # sum them all up
  total_params <- event_params + treated_params + interaction_params + sec_params

  # get cohort outcome event count
  n_events <- sum(cohort[[event_col]] == 1)

  # record these numbers
  rec$epp_events <- n_events
  rec$epp_params <- total_params
  rec$epp_value <- if (total_params > 0) n_events / total_params else NA_real_

  # a model with too few outcome events for its parameter count is unstable however well its
  # individual cells are filled, so this applies to every cell
  if (!isTRUE(rec$epp_value >= min_total_epp)) return(fail("insufficient_epp"))

  # if code runs until here, gating was sucessful

  # record successful pass
  rec$passed <- TRUE
  rec$n_final <- nrow(cohort)
  rec$n_events_final <- n_events

  # build list of all information needed to specify the exact regression formula
  model_spec <- list(
    risk_mode = risk_mode,
    is_prognostic = is_prognostic,
    outcome = outcome,
    time_col = time_col,
    event_col = event_col,
    event_term = "risk",
    event_ref = if (risk_mode == "discrete") levels(cohort$risk)[1] else NA_character_,
    secondary_terms = secondary_covars
  )

  # return gating success with final data and model specification infos
  list(passed = TRUE, record = rec, cohort = cohort, model_spec = model_spec)
}

#' Gate one (hypothesis x outcome) cell in both encodings of event presence and event risk respectively, one verdict
#'
#' The discrete labels (present, high or normal risk) are gated on all patients and the continuous
#' score on the patients without the genomic event, each by `run_feasibility_gate()` after dropping
#' patients without this outcome. The cell passes only if both encodings pass. The
#' treatment-after-event check is enabled for OS only, as treatment may start after a progression
#' but not after death.
#'
#' @param cohort One-row-per-patient data frame from `assemble_cohort()`, carrying both encodings.
#' @param outcome `"OS"` or `"PFS"`.
#' @param is_prognostic `TRUE` for prognostic hypotheses, which have no treatment axis.
#' @param secondary_covars Character vector of the adjusting covariates, passed straight through.
#' @param min_cell_events Minimum outcome events per level of the discrete encoding, per treatment
#'   state if predictive.
#' @param min_covariate_level_events Minimum outcome events per level of each categorical covariate.
#' @param min_total_epp Minimum outcome events per model parameter.
#' @param cell_label Character scalar naming the cell, used in error messages only.
#'
#' @return A list of `passed`, `record` (a one-row data frame: the cell's verdict and combined
#'   `overall_fail_reason`, then each encoding's own verdict, reason and counts) and `modes`, which
#'   holds for each encoding the gated `cohort`, `model_spec` and the two drop counts the fit record
#'   carries.
#'
gate_cell <- function(cohort, outcome, is_prognostic, secondary_covars,
                      min_cell_events, min_covariate_level_events, min_total_epp, cell_label = "") {

  time_col <- paste0(outcome, "_time")
  event_col <- paste0(outcome, "_event")
  modes <- list()

  for (risk_mode in c("discrete", "score")) {

    # the covariate of interest as this encoding sees it. the score is NA exactly where the genomic
    # event was already present at observation, so dropping those NAs is what restricts the
    # continuous analysis to patients without it; the discrete encoding carries them as a level and
    # drops nobody
    mode_cohort <- cohort
    mode_cohort$risk <- if (risk_mode == "discrete") mode_cohort$risk_discrete else mode_cohort$risk_score_c
    n_dropped_event_present <- sum(is.na(mode_cohort$risk))
    mode_cohort <- mode_cohort[!is.na(mode_cohort$risk), ]

    # drop cases with a missing value for THIS outcome. PFS is NA for patients absent from the
    # progression timeline (status unknown, not "no progression"), so OS and PFS are subset independently
    has_outcome <- !is.na(mode_cohort[[time_col]]) & !is.na(mode_cohort[[event_col]])
    n_dropped_na_outcome <- sum(!has_outcome)
    mode_cohort <- mode_cohort[has_outcome, , drop = FALSE]

    # an empty cohort here would mean the eligibility step returned patients carrying neither a
    # presence/risk value nor an outcome, which cannot happen: stop rather than skip quietly
    if (nrow(mode_cohort) == 0) stop(sprintf("empty %s cohort for %s", risk_mode, cell_label))

    res <- run_feasibility_gate(mode_cohort, risk_mode, outcome, is_prognostic,
                                secondary_covars,
                                min_cell_events = min_cell_events,
                                min_covariate_level_events = min_covariate_level_events,
                                tr_after_event_possible = (outcome == "PFS"),
                                min_total_epp = min_total_epp)

    modes[[risk_mode]] <- list(passed = isTRUE(res$passed), record = res$record,
                               cohort = res$cohort, model_spec = res$model_spec,
                               n_dropped_event_present = n_dropped_event_present,
                               n_dropped_na_outcome = n_dropped_na_outcome)
  }

  # both encodings or neither
  mode_passed <- vapply(modes, `[[`, logical(1), "passed")
  passed <- all(mode_passed)

  # the cell's reason names every encoding that failed and why, e.g. "discrete:insufficient_level_events:high_risk[treated]"
  failing <- names(modes)[!mode_passed]
  fail_reason <- if (passed) NA_character_ else
    paste(sprintf("%s:%s", failing, vapply(modes[failing], function(m) m$record$fail_reason, character(1))),
          collapse = "; ")

  # one row per cell: the verdict first, then each encoding's own verdict, reason and counts
  record <- data.frame(outcome = outcome, overall_passed = passed, overall_fail_reason = fail_reason,
                       stringsAsFactors = FALSE)
  for (risk_mode in names(modes)) {
    r <- modes[[risk_mode]]$record
    record[[paste0(risk_mode, "_passed")]] <- modes[[risk_mode]]$passed
    record[[paste0(risk_mode, "_fail_reason")]] <- r$fail_reason
    record[[paste0(risk_mode, "_n_input")]] <- r$n_input
    record[[paste0(risk_mode, "_n_final")]] <- r$n_final
    record[[paste0(risk_mode, "_n_events_final")]] <- r$n_events_final
    record[[paste0(risk_mode, "_n_dropped_na_outcome")]] <- modes[[risk_mode]]$n_dropped_na_outcome
  }

  list(passed = passed, record = record, modes = modes)
}

#' Turn a gated cohort into the exact data and formula the Cox fit runs on
#'
#' For a prognostic hypothesis the cohort is already fittable and only the formula is built.
#'
#' For a predictive one the treatment has to enter as a time-dependent covariate, because a patient
#' who starts it partway through follow-up was untreated until then. Treating them as treated for the
#' whole period would credit the treatment with survival time it could not have caused, which is the
#' immortal-time bias this split exists to avoid. Each such patient is therefore expanded into an
#' untreated interval `(0, t_first]` and a treated interval `(t_first, T]`, with the outcome event, if any,
#' attached to the second. Patients treated from day 0 contribute one treated interval, and patients
#' whose treatment began at or after their outcome event contribute one untreated interval. This is
#' the counting-process layout of the survival package, see "Counting process and timeline data
#' sets" (T. Therneau): https://cran.r-project.org/web/packages/survival/vignettes/timeline.pdf
#' (last checked on 12 Nov 2026)
#'
#' The expansion is checked rather than trusted: interval lengths must be positive, the total outcome
#' event count must survive it, and the treated one must match what the gate counted.
#'
#' @param fit_cohort The gated cohort returned by `run_feasibility_gate()`.
#' @param model_spec That function's `model_spec`.
#'
#' @return A list of `data`, the frame to fit on, and `formula`.
#'
build_model_data <- function(fit_cohort, model_spec) {

  # get all necessary fit specifications
  is_prognostic <- model_spec$is_prognostic
  time_col <- model_spec$time_col
  event_col <- model_spec$event_col
  event_term <- model_spec$event_term 
  secondary <- model_spec$secondary_terms

  # run sanity checks
  if (!(time_col %in% names(fit_cohort)) || !(event_col %in% names(fit_cohort)))
    stop("outcome columns missing from fit_cohort")
  if (anyNA(fit_cohort[[time_col]]) || anyNA(fit_cohort[[event_col]]))
    stop("NA in outcome columns of fit_cohort")
  if (any(fit_cohort[[time_col]] <= 0))
    stop("non-positive follow-up in build_model_data")

  # build the RHS term - presence/risk covariate (* treatment if predictive) + secondary covars
  rhs <- event_term
  if (!is_prognostic) {rhs <- paste(event_term, "* treated")}
  rhs_terms <- rhs
  if (length(secondary) > 0) rhs_terms <- c(rhs_terms, secondary)

  # build the LHS term and full formula for the prognostic case; there is no time dependence, each patients contributes their raw row to the Surv object
  # return with untouched patient fitting data
  if (is_prognostic) {
    lhs <- sprintf("Surv(%s, %s)", time_col, event_col)
    formula <- as.formula(paste(lhs, "~", paste(rhs_terms, collapse = " + ")))
    environment(formula) <- globalenv()
    return(list(data = fit_cohort, formula = formula))
  }

  # now comes handling of the predictive case

  # get outcome with time and treatment start
  otime <- fit_cohort[[time_col]]
  oevent <- fit_cohort[[event_col]]
  s <- fit_cohort$t_first

  # sanity check treatment times
  if (any(!is.na(s) & s < 0)) stop("negative treatment start time (data error)")

  # check if splitting patient is necessary at all - only if outcome happenend strictly after treatment (aka patient contributes treated person-time)
  is_split <- !is.na(s) & s > 0 & s < otime   # untreated (0,s] then treated (s,T]

  # if patient is treated from day 0, they also do not need to be split (only treated over a single interval)
  from_start <- !is.na(s) & s == 0
  
  # get colnames without outcome and treatment
  base_cols <- setdiff(names(fit_cohort),
                       c("OS_time","OS_event","PFS_time","PFS_event","t_first"))

  # build the expanded frame one patient at a time so each case's mapping is explicit,
  # and each patient's rows are emitted adjacently (no post-hoc reordering needed)

  # iterate over patients
  rows <- vector("list", nrow(fit_cohort))
  for (i in seq_len(nrow(fit_cohort))) {

    # get their covar data, outcome time and status, treatment start time
    base <- fit_cohort[i, base_cols, drop = FALSE]
    Ti <- otime[i]
    di <- oevent[i]
    si <- s[i]

    # if patient needs splitting
    if (is_split[i]) {

      # make untreated interval: copy covar data, assign start at 0, stop at treatment start, untreated and no outcome event
      r1 <- base; r1$tstart <- 0; r1$tstop <- si; r1$treated <- 0L; r1[[event_col]] <- 0

      # make treated interval: copy covar data, assign start at treatment start, stop at outcome time, treated and carrying the outcome event or censoring
      r2 <- base; r2$tstart <- si; r2$tstop <- Ti; r2$treated <- 1L; r2[[event_col]] <- di

      # bind
      rows[[i]] <- rbind(r1, r2)
    } else {
      
      # if no splitting needed, assign start at 0, stop at outcome time, treated only if treated from day 0, carrying the outcome event or censoring
      r <- base
      r$tstart <- 0; r$tstop <- Ti; r$treated <- if (from_start[i]) 1L else 0L; r[[event_col]] <- di

      # bind
      rows[[i]] <- r
    }
  }
  data <- do.call(rbind, rows)
  rownames(data) <- NULL

  # sanity checks
  if (any(data$tstop <= data$tstart))
    stop("non-positive interval length after expansion")
  if (sum(data[[event_col]] == 1) != sum(oevent == 1))
    stop("total outcome event count changed during expansion")
  ev_treated_built <- sum(data[[event_col]] == 1 & data$treated == 1L)
  ev_treated_gate <- sum(oevent == 1 & !is.na(s) & s < otime)   # == gate's treated_ev
  if (ev_treated_built != ev_treated_gate)
    stop("treated outcome event count mismatch vs gate logic")

  # build complete formula
  lhs <- sprintf("Surv(tstart, tstop, %s)", event_col)
  formula <- as.formula(paste(lhs, "~", paste(rhs_terms, collapse = " + ")))
  environment(formula) <- globalenv()

  # return
  list(data = data, formula = formula)
}

#' Fit the Cox model for one feasible (hypothesis x mode x outcome) cell and extract its results
#'
#' Fits the formula from `build_model_data()`: the presence/risk covariate, times `treated` if
#' predictive, plus the adjusting covariates, with Efron ties. The gate guarantees feasibility, not
#' estimability, so convergence, non-finite coefficients and fit warnings are recorded here.
#'
#' The record has a fixed width, so that every fit yields one row of the same table: `hr` and Wald
#' `p` of the main effect and of the interaction with treatment, for the two non-reference levels of
#' the discrete encoding (`high_risk_*`, `present_*`, both against `normal_risk`) and for the
#' continuous score (`score_*`), 12 estimand columns in all. A discrete fit fills the level columns
#' and a score fit the score columns; prognostic fits leave the interaction empty. On-treatment
#' effects (main effect + interaction) are not calculated.
#'
#' @param built The list returned by `build_model_data()`.
#' @param model_spec The `model_spec` returned by `run_feasibility_gate()`.
#' @param fit_id Character scalar identifying this fit, carried into the record.
#'
#' @return A list of `record`, the one-row wide result, and `fit`, the fitted `coxph` object.
#'
fit_and_extract <- function(built, model_spec, fit_id) {

  # get necessary fit specifications
  is_prognostic <- model_spec$is_prognostic
  event_col <- model_spec$event_col
  risk_mode <- model_spec$risk_mode

  warn_flag <- FALSE

  # default settings, kept as an object because the convergence check below reads its iteration budget
  ctrl <- coxph.control()

  # fit the full pre-specified model and capture potential warnings
  full <- withCallingHandlers(
    coxph(built$formula, data = built$data, control = ctrl, ties = "efron", model = TRUE),
    warning = function(w) { warn_flag <<- TRUE; invokeRestart("muffleWarning") }
  )

  # get the coefficients
  b <- coef(full)

  # ask if the fit converged.
  # coxph reports no convergence flag of its own, so the test is that the Newton-Raphson loop stopped
  # before exhausting its iteration budget AND that the log-likelihood it stopped at is finite. hitting
  # the budget means the last step was still moving, and a non-finite loglik means it diverged
  converged <- isTRUE(full$iter < ctrl$iter.max) && all(is.finite(full$loglik))

  # check if any coefficent is non-finite
  has_nonfinite_coef <- any(is.na(b)) || any(!is.finite(b[!is.na(b)]))

  # get some fit metadata. the row count coxph reports is NOT the sample size of a predictive fit,
  # whose patients were split into an untreated and a treated interval, so only patients are recorded
  n_patients <- length(unique(built$data$PATIENT_ID))
  n_events <- full$nevent

  # the coefficient names of this fit's presence/risk terms, keyed by the estimand columns they
  # fill. the discrete levels are fixed, reference first, so their coefficients are always these two
  event_terms <- if (risk_mode == "discrete") {
    c(high_risk = "riskhigh_risk", present = "riskpresent")
  } else {
    c(score = "risk")
  }
  if (!all(event_terms %in% names(b)))
    stop(sprintf("fit %s: presence/risk coefficient(s) missing: %s", fit_id,
                 paste(setdiff(event_terms, names(b)), collapse = ", ")))

  # hazard ratio and Wald p-value per coefficient, taken from the summary survival itself computes
  # rather than recomputed here. a coefficient that was dropped or aliased has no row and reads NA
  coef_tab <- summary(full)$coefficients
  read_term <- function(nm) {
    if (!(nm %in% rownames(coef_tab))) return(list(hr = NA_real_, p = NA_real_))
    list(hr = unname(coef_tab[nm, "exp(coef)"]), p = unname(coef_tab[nm, "Pr(>|z|)"]))
  }

  # init the fixed-width estimand record
  est <- list()
  for (enc in c("high_risk", "present", "score")) for (kind in c("main", "int")) {
    est[[paste0(enc, "_", kind, "_hr")]] <- NA_real_
    est[[paste0(enc, "_", kind, "_p")]] <- NA_real_
  }

  # fill this fit's own columns
  for (enc in names(event_terms)) {
    main_term <- event_terms[[enc]]
    int_term <- paste0(main_term, ":treated")

    # main effect: single-term, read straight from summary coefficients
    m <- read_term(main_term)
    est[[paste0(enc, "_main_hr")]] <- m$hr
    est[[paste0(enc, "_main_p")]] <- m$p

    if (!is_prognostic) {
      # interaction: single-term Wald ("does treatment modify this encoding's effect")
      it <- read_term(int_term)
      est[[paste0(enc, "_int_hr")]] <- it$hr
      est[[paste0(enc, "_int_p")]] <- it$p
    }
  }

  # NOTE: the proportional hazards check does NOT live here. cox.zph aggregates a factor's levels
  # into one row by default, so a summary written into this fixed-width record cannot separate
  # `present` from `high_risk`, and the direction of a departure needs the Schoenfeld residuals
  # themselves, which no summary row can carry. src/cox_downstream.R therefore runs
  # cox.zph(fit, terms = FALSE) over the stored fits, which is where both are available.


  # assemble the record
  meta <- data.frame(
    fit_id = fit_id,
    converged = converged,
    has_nonfinite_coef = has_nonfinite_coef,
    fit_warning = warn_flag,
    n_patients = n_patients,
    n_events = n_events
  )
  est_df <- as.data.frame(est, stringsAsFactors = FALSE)
  record <- cbind(meta, est_df)

  # return
  list(record = record, fit = full)
}

####################################################################################################

##### ONCOPRINT
####################################################################################################

#' Rows, columns, order and blocks of a target's oncoprint
#'
#' A target is one event, or two that a CIViC item joins with OR. Rows are the `n_top` strongest
#' promoting and the `n_top` strongest inhibiting events by their theta entries on the target, with
#' no magnitude threshold; an event that pushes the target's two events in opposite directions is
#' left out. Rows are labelled with their entries and clustered within each block on Jaccard
#' distance. Columns are the patients without the target at observation, sorted by descending risk
#' score and split at `risk_threshold`.
#'
#' @param theta Numeric matrix of oMHN parameters, events in columns. A trailing `Observation` row
#'   and the diagonal of base rates are ignored.
#' @param events Integer 0/1 matrix, patients in rows and events in columns.
#' @param event_id Character vector of one or two events, the target.
#' @param risk_scores Named numeric vector of the target's risk scores, names matching the rows of
#'   `events`. `NA` marks a patient who already carried the target.
#' @param risk_threshold Numeric scalar. Risk score at or above which a column is in the `high`
#'   block.
#' @param n_top Integer scalar, how many events to draw per sign. Fewer are drawn if fewer qualify.
#' @param show_target Logical scalar. Whether to keep the patients who already carry the target
#'   (column block `present`, in the order `oncoPrint()` would give it) and the target's own events
#'   (row block `target`).
#'
#' @return A list of `mat`, the 0/1 matrix of row events by patients, its rows named by `row_labels`;
#'   `row_events`, `row_labels`, `row_split` and `row_order`; `risk`, `present`, `col_split` and
#'   `col_order` for its columns; and `hazard`, each patient's immediate hazard for a single event:
#'   the sum of its theta entries over the events the patient carries, without its base rate. `NULL`
#'   for two events.
#'
onco_data <- function(theta, events, event_id, risk_scores, risk_threshold, n_top = 5,
                      show_target = FALSE) {

  # the two matrices are indexed against each other by name below, so a mismatch has to stop here
  if (!identical(colnames(theta), colnames(events))) {
    stop("theta and events must carry identical column names, in identical order")
  }
  if (!(is.character(event_id) && length(event_id) %in% 1:2 && all(event_id %in% colnames(events)))) {
    stop("event_id must be one or two events named among the columns of theta and events")
  }

  # reduce theta to its interactions: the Observation row is not an event, and the diagonal is the
  # event's own log base rate rather than something another event does to it
  theta <- theta[colnames(theta), , drop = FALSE]
  diag(theta) <- 0

  # the strongest interactions on the target, per sign, largest first. an event counts for a sign
  # only if it pushes none of the target's events the other way
  entries <- theta[event_id, setdiff(colnames(events), event_id), drop = FALSE]
  up <- ifelse(apply(entries, 2, min) >= 0, apply(entries, 2, max), 0)
  down <- ifelse(apply(entries, 2, max) <= 0, apply(entries, 2, min), 0)
  promoting <- head(sort(up[up > 0], decreasing = TRUE), n_top)
  inhibiting <- head(sort(down[down < 0], decreasing = FALSE), n_top)
  if (length(promoting) + length(inhibiting) == 0) {
    stop("no non-zero interactions on event(s): ", paste(event_id, collapse = ", "))
  }

  # the rows, their labels and the block each sits in. a row carries its entry on each event of the
  # target; the target rows carry none, the entries they would report being their own cleared diagonal
  row_events <- c(names(promoting), names(inhibiting))
  entry_text <- function(x) if (length(event_id) == 1) sprintf("%+.2f", x) else
    paste(ifelse(abs(x) < 0.005, "0", sprintf("%+.2f", x)), collapse = " | ")
  row_labels <- sprintf("%s (%s)", row_events, vapply(row_events, function(e) entry_text(entries[, e]),
                                                      character(1)))
  row_blocks <- rep(c("promoting", "inhibiting"), c(length(promoting), length(inhibiting)))
  if (show_target) {
    row_events <- c(event_id, row_events)
    row_labels <- c(event_id, row_labels)
    row_blocks <- c(rep("target", length(event_id)), row_blocks)
  }
  row_split <- factor(row_blocks,
                      levels = c(if (show_target) "target", "promoting", "inhibiting"))

  # the patients the target was scored in are the ones without it at observation. the rest carry it
  # already and are kept only when they are being drawn
  risk <- risk_scores[rownames(events)]
  present <- is.na(risk)
  if (!show_target) {
    events <- events[!present, , drop = FALSE]
    risk <- risk[!present]
    present <- present[!present]
  }

  # the immediate hazard the carried events produce, over the whole theta row (see plot_onco())
  hazard <- if (length(event_id) == 1) as.vector(events %*% theta[event_id, ]) else NULL

  mat <- t(events[, row_events, drop = FALSE])
  rownames(mat) <- row_labels

  # oncoPrint reserves row ordering for its own frequency sort and refuses a logical cluster_rows,
  # so the within-block clustering is done here and handed over as an explicit order. the distance
  # is Jaccard, which is what "these two events co-occur in the same patients" means for 0/1 rows
  cluster_block <- function(idx) {
    if (length(idx) < 3) return(idx)
    idx[hclust(dist(mat[idx, , drop = FALSE], method = "binary"))$order]
  }
  row_order <- unlist(lapply(split(seq_len(nrow(mat)), row_split), cluster_block), use.names = FALSE)

  # columns run from the highest risk score down. the present patients have no score to sort on, so
  # that block gets the waterfall score oncoPrint sorts by when it is handed no order at all: rows
  # in display order, each worth twice the one below it. one column_order covers the whole heatmap,
  # so the default cannot simply be left to oncoPrint for a single block
  waterfall <- 2^(nrow(mat) - seq_len(nrow(mat))) %*% mat[row_order, present, drop = FALSE]
  col_order <- c(which(present)[order(as.vector(waterfall), decreasing = TRUE)],
                 which(!present)[order(risk[!present], decreasing = TRUE)])
  # the block titles are kept to one word: the high-risk block can be a few percent of the columns,
  # and a title wider than its own block runs into its neighbour
  col_split <- factor(ifelse(present, "present", ifelse(risk >= risk_threshold, "high", "normal")),
                      levels = c(if (show_target) "present", "high", "normal"))

  list(mat = mat, row_events = row_events, row_labels = row_labels, row_split = row_split,
       row_order = row_order, risk = risk, present = present, col_split = col_split,
       col_order = col_order, hazard = hazard)
}

# oncoprint of the events that most strongly modify a target, laid out by onco_data()
plot_onco <- function(theta, events, event_id, risk_scores, risk_threshold,
                      n_top = 5, base_pt = 8, small_pt = 7,
                      show_hazard = TRUE, show_target = FALSE, show_row_titles = TRUE) {

  if (show_hazard && length(event_id) > 1) {
    stop("the hazard annotation needs a single event; set show_hazard = FALSE for a target of two")
  }
  d <- onco_data(theta, events, event_id, risk_scores, risk_threshold, n_top = n_top,
                 show_target = show_target)

  # the annotation names sit in the same column as the row names, so a long one sets the width of
  # everything to the right of the heatmap body on its own
  top_anno <- HeatmapAnnotation(
    "Event risk" = anno_points(
      d$risk, pch = 16, size = unit(0.5, "mm"),
      axis_param = list(side = "left", labels_rot = 0, gp = gpar(fontsize = small_pt))
    ),
    annotation_name_gp = gpar(fontsize = small_pt)
  )

  # symmetric about zero, so the sign of a patient's net hazard reads off the colour directly.
  # oncoPrint() takes NULL as "no bottom annotation", so the switch needs nothing else
  bottom_anno <- NULL
  if (show_hazard) {
    haz_max <- max(abs(d$hazard), na.rm = TRUE)
    haz_colours <- colorRamp2(c(-haz_max, 0, haz_max), c("#2166AC", "white", "#B2182B"))
    bottom_anno <- HeatmapAnnotation(
      "Immediate event hazard" = anno_points(
        d$hazard, pch = 16, size = unit(0.5, "mm"), gp = gpar(col = haz_colours(d$hazard)),
        axis_param = list(side = "left", labels_rot = 0, gp = gpar(fontsize = small_pt))
      ),
      annotation_name_gp = gpar(fontsize = small_pt)
    )
  }

  # one alteration type only: a patient either carries the event or does not
  alter_fun <- list(
    events = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                            gp = gpar(fill = "black", col = NA)))
  alter_col <- c(events = "black")

  suppressMessages(oncoPrint(
    list(events = d$mat),
    alter_fun = alter_fun,
    col = alter_col,
    row_split = d$row_split,
    column_split = d$col_split,
    row_order = d$row_order,
    column_order = d$col_order,
    show_pct = FALSE,
    right_annotation = NULL,
    top_annotation = top_anno,
    bottom_annotation = bottom_anno,
    row_names_gp = gpar(fontsize = small_pt),
    row_title_gp = gpar(fontsize = base_pt),
    # a rotated row title needs its block to be as tall as the title is long, which the target block
    # never is, so the titles lie flat as soon as that block exists
    row_title_rot = if (show_target) 0 else 90,
    column_title_gp = gpar(fontsize = base_pt),
    column_title_rot = 0,
    # one empty string per block is what suppresses the labels: a single "" collapses to
    # character(0), which ComplexHeatmap reads as "unset" and fills back in from the split levels
    row_title = if (show_row_titles) NULL else rep("", nlevels(d$row_split)),
    # the slices sit closer together than the 1 mm default, and each carries an outline
    row_gap = unit(0.5, "mm"),
    column_gap = unit(0.5, "mm"),
    show_heatmap_legend = FALSE,
    border = TRUE
  ))

}

####################################################################################################

##### PLOTTING ACCORDING TO PLOS CB STANDARDS
####################################################################################################

# define specs as in https://journals.plos.org/ploscompbiol/s/figures (Nov 2026):
#   TIFF, RGB 8 bit or grayscale, LZW, no alpha, no layers, one page,
#   300-600 dpi, width 2.63-7.5 in, height <= 8.75 in, < 10 MB,
#   text in Arial, Times or Symbol at 8-12 pt.

plos_spec <- list(min_w_in = 2.63, max_w_in = 7.5, max_h_in = 8.75,
                  min_dpi = 300, max_dpi = 600, max_mb = 10,
                  min_pt = 8, max_pt = 12,
                  fonts = c("Arial", "Times", "Symbol"))

# define a ggplot2 theme according to PLOS CB standards
theme_plos <- function(base = 8, family = "Arial", base_theme = ggplot2::theme_classic) {
  base_theme(base_size = base, base_family = family) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = base),
      axis.title = ggplot2::element_text(size = base + 1),
      legend.text = ggplot2::element_text(size = base),
      legend.title = ggplot2::element_text(size = base + 1),
      strip.text = ggplot2::element_text(size = base + 1),
      plot.caption = ggplot2::element_text(size = base),
      plot.tag = ggplot2::element_text(size = 12, face = "bold"),
      plot.tag.position = "topleft")
}

# make sure "Arial" is really Arial, not a silent fallback
check_font <- function(family = "Arial") {
  found <- systemfonts::font_info(family = family)$family[1]
    if (!identical(tolower(found), tolower(family))) stop("Font '", family, "' is not installed; R would use '", found, "'", call. = FALSE)
}

# read a PowerPoint panel at its exact final pixel size
read_panel <- function(file, width_in, height_in, dpi = 600, tol_in = 0.01) {
  want <- round(c(width_in, height_in) * dpi)
  if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
    ps <- pdftools::pdf_pagesize(file)[1, ]
    got <- c(ps$width, ps$height) / 72
    if (any(abs(got - c(width_in, height_in)) > tol_in))
      stop(sprintf(paste0("%s is %.3f x %.3f in but the panel is %.3f x %.3f in.\n",
                          "  Set PowerPoint's slide size to the panel size and re-export; ",
                          "scaling would change every font size."),
                   basename(file), got[1], got[2], width_in, height_in), call. = FALSE)
    img <- magick::image_read_pdf(file, pages = 1, density = dpi)
  } else {
    img <- magick::image_read(file)
  }
  info <- magick::image_info(img)
  px <- c(info$width, info$height)
  if (any(abs(px - want) > 2))
    stop(sprintf("%s is %d x %d px; expected %d x %d px (%.2f x %.2f in at %d dpi).",
                 basename(file), px[1], px[2], want[1], want[2], width_in, height_in, dpi),
         call. = FALSE)
  if (any(px != want))   # off by rounding: pad/crop instead of resampling
    img <- magick::image_extent(img, sprintf("%dx%d", want[1], want[2]),
                                gravity = "northwest", color = "white")
  magick::image_flatten(magick::image_background(img, "white"))   # transparency -> white
}

# place panels on canvas, coordinates in inches from top-left
panel_vp <- function(x, y, w, h)
  grid::viewport(x = grid::unit(x, "in"), y = grid::unit(1, "npc") - grid::unit(y, "in"),
                 width = grid::unit(w, "in"), height = grid::unit(h, "in"),
                 just = c("left", "top"))

# draw one panel (image, ggplot, patchwork, heatmap, grob or drawing function) at its place
place_panel <- function(p, x, y, w, h) {
  grid::pushViewport(panel_vp(x, y, w, h))
  on.exit(grid::popViewport())
  if (inherits(p, "magick-image")) {
    grid::grid.raster(as.raster(p), interpolate = FALSE)            # 1:1 pixels
  } else if (inherits(p, "patchwork")) {
    grid::grid.draw(patchwork::patchworkGrob(p))
  } else if (inherits(p, "ggplot")) {
    grid::grid.draw(ggplot2::ggplotGrob(p))
  } else if (inherits(p, c("Heatmap", "HeatmapList"))) {
    ComplexHeatmap::draw(p, newpage = FALSE)
  } else if (inherits(p, "grob")) {
    grid::grid.draw(p)
  } else if (is.function(p)) {
    p()
  } else stop("Don't know how to draw an object of class ", class(p)[1], call. = FALSE)
}

# make panel letter at the top-left corner of a panel, offset like ggplot's default tag
panel_label <- function(label, x, y, family = "Arial", size = 12, offset_pt = 5.5)
  grid::grid.text(label,
                  x = grid::unit(x, "in") + grid::unit(offset_pt, "pt"),
                  y = grid::unit(1, "npc") - grid::unit(y, "in") - grid::unit(offset_pt, "pt"),
                  just = c("left", "top"),
                  gp = grid::gpar(fontfamily = family, fontface = "bold", fontsize = size))

# write and verify the TIFF
write_plos_tiff <- function(file, width, height, dpi = 600, draw, spec = plos_spec) {
  stopifnot(width >= spec$min_w_in, width <= spec$max_w_in, height <= spec$max_h_in,
            dpi >= spec$min_dpi, dpi <= spec$max_dpi)
  ragg::agg_tiff(file, width = width, height = height, units = "in", res = dpi,
                 compression = "lzw", background = "white")
  tryCatch({ grid::grid.newpage(); draw() }, finally = grDevices::dev.off())
  invisible(file)
}

####################################################################################################

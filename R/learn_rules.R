#' @name learn-rules-internal
#' @title Rule Learning, Exhaustive DFS BnB, and Greedy DNF Extension
#' @description Orchestrates candidate discovery, per-class conjunction search
#'   (mRMR + BFS BnB or exhaustive DFS BnB), optional precursor windows, and
#'   greedy multi-clause DNF expansion.
#' @details
#'   * DFS admissibility with base hits: for a disjunction `B | C`, adding ion
#'     `j` to `C` only shrinks free positives and free negatives. Thus
#'     `round(MCC(tp_B + tp_free(C), fp_B), decimals)` upper-bounds every
#'     superset extension of `C`. Tied nodes are expanded while
#'     `next_depth <= best_len` so the canonical 6-key winner is never pruned.
#'   * Storage: tying solutions accumulate in a doubling preallocated list
#'     buffer (`st$buf_cap`, initially `16L`) to avoid quadratic copying.
#'   * Deferred compilation: internal stages pass `emit_massql = FALSE` so
#'     `to_massql()` compiles only final learned rules.
#' @keywords internal
#' @noRd
NULL

#' @title Reserved label for background (non-target) negative spectra
#' @keywords internal
#' @noRd
background_label <- function() {
  ".stq_background"
}

#' @title Exhaustive Branch-and-Bound search for the best conjunction
#' @description Depth-first search over all conjunctions of `cands` (up to
#'   `max_ions` ions) for one class, maximizing the MCC of
#'   `base_hits | conjunction`. With an empty `base_hits` this is the plain
#'   best-conjunction search. A branch is expanded only while its admissible
#'   bound `MCC(tp_union, fp_base)` (no superset can gain positives or lose
#'   base false positives) rounded to `decimals` exceeds the best rounded MCC
#'   found so far (or equals it when the next depth does not exceed the
#'   shortest length tying that best score), and a child is kept only if it
#'   removes at least one false positive. Search stops after `max_nodes` node
#'   expansions.
#' @return `list(skeleton, ions, tp, fp, complete)`: all evaluated
#'   conjunctions tying the best rounded MCC (for
#'   `summarize_best_queries()`), and whether the search finished.
#' @keywords internal
#' @noRd
search_best_conjunction <- function(
  s,
  cands,
  labels,
  hits_lookup,
  max_ions,
  decimals,
  max_nodes = 1e6,
  base_hits = NULL
) {
  m <- length(cands)
  if (m == 0L) {
    return(list(
      skeleton = character(0L),
      ions = list(),
      tp = numeric(0L),
      fp = numeric(0L),
      complete = TRUE
    ))
  }
  n_total <- sum(!is.na(labels))
  is_pos <- !is.na(labels) & labels == s
  is_neg <- !is.na(labels) & labels != s
  n_pos <- sum(is_pos)
  if (is.null(base_hits)) {
    base_hits <- logical(length(labels))
  }
  tp_b <- sum(base_hits & is_pos)
  fp_b <- sum(base_hits & is_neg)
  free_pos <- is_pos & !base_hits
  free_neg <- is_neg & !base_hits
  hit_mat <- matrix(
    unlist(hits_lookup[cands], use.names = FALSE),
    ncol = m
  )
  pos_mat <- hit_mat[free_pos, , drop = FALSE]
  neg_mat <- hit_mat[free_neg, , drop = FALSE]

  n_pos_d <- as.numeric(n_pos)
  n_tot_d <- as.numeric(n_total)
  tp_b_d <- as.numeric(tp_b)
  fp_b_d <- as.numeric(fp_b)
  score <- function(tp, fp) {
    round(
      calc_mcc_counts_fast(tp_b_d + tp, fp_b_d + fp, n_pos_d, n_tot_d),
      decimals
    )
  }
  tp1 <- .colSums(pos_mat, nrow(pos_mat), m)
  fp1 <- .colSums(neg_mat, nrow(neg_mat), m)
  mcc1 <- score(tp1, fp1)
  best <- max(mcc1)

  st <- new.env(parent = emptyenv())
  st$best <- best
  st$best_len <- Inf
  st$nodes <- 0L
  st$complete <- TRUE
  st$buf_cap <- 16L
  st$found <- vector("list", st$buf_cap)
  st$n_found <- 0L
  record <- function(idx, tp, fp, mcc) {
    if (mcc > st$best) {
      st$best <- mcc
      st$best_len <- length(idx)
      st$n_found <- 0L
    }
    if (mcc >= st$best) {
      if (length(idx) < st$best_len) {
        st$best_len <- length(idx)
      }
      n_f <- st$n_found + 1L
      if (n_f > st$buf_cap) {
        st$buf_cap <- st$buf_cap * 2L
        length(st$found) <- st$buf_cap
      }
      st$found[[n_f]] <- list(
        ions = cands[idx],
        tp = tp_b_d + tp,
        fp = fp_b_d + fp
      )
      st$n_found <- n_f
    }
  }
  for (j in which(mcc1 >= st$best)) {
    record(j, tp1[j], fp1[j], mcc1[j])
  }

  expand <- function(idx, ph, nh, tp, fp) {
    if (st$nodes >= max_nodes) {
      st$complete <- FALSE
      return(invisible(NULL))
    }
    st$nodes <- st$nodes + 1L
    last <- idx[length(idx)]
    if (last >= m) {
      return(invisible(NULL))
    }
    js <- (last + 1L):m
    fp_v <- .colSums(neg_mat[nh, js, drop = FALSE], length(nh), length(js))
    keep <- fp_v < fp
    if (!any(keep)) {
      return(invisible(NULL))
    }
    js <- js[keep]
    fp_v <- fp_v[keep]
    tp_v <- .colSums(pos_mat[ph, js, drop = FALSE], length(ph), length(js))
    keep <- tp_v > 0
    if (!any(keep)) {
      return(invisible(NULL))
    }
    js <- js[keep]
    fp_v <- fp_v[keep]
    tp_v <- tp_v[keep]
    mcc_v <- score(tp_v, fp_v)
    hit_best <- which(mcc_v >= st$best)
    for (r in hit_best) {
      record(c(idx, js[r]), tp_v[r], fp_v[r], mcc_v[r])
    }
    if (length(idx) + 1L >= max_ions) {
      return(invisible(NULL))
    }
    # Explore the most promising children first so the bound tightens early
    ub_v <- score(tp_v, numeric(length(tp_v)))
    next_depth <- length(idx) + 2L
    for (r in order(mcc_v, decreasing = TRUE)) {
      can_tie <- ub_v[r] == st$best && next_depth <= st$best_len
      if (fp_v[r] > 0 && (ub_v[r] > st$best || can_tie)) {
        j <- js[r]
        expand(
          c(idx, j),
          ph[pos_mat[ph, j]],
          nh[neg_mat[nh, j]],
          tp_v[r],
          fp_v[r]
        )
      }
    }
    invisible(NULL)
  }

  if (max_ions > 1L) {
    ub1 <- score(tp1, numeric(m))
    for (j in order(mcc1, decreasing = TRUE)) {
      if (
        fp1[j] > 0 &&
          tp1[j] > 0 &&
          (ub1[j] > st$best || (ub1[j] == st$best && 2L <= st$best_len))
      ) {
        expand(
          j,
          which(pos_mat[, j]),
          which(neg_mat[, j]),
          tp1[j],
          fp1[j]
        )
      }
    }
  }

  found <- st$found[seq_len(st$n_found)]
  list(
    skeleton = rep(s, length(found)),
    ions = lapply(found, `[[`, "ions"),
    tp = vapply(found, `[[`, numeric(1L), "tp"),
    fp = vapply(found, `[[`, numeric(1L), "fp"),
    complete = st$complete
  )
}

#' @title Learn the precursor m/z range of a class
#' @description Closed range spanning the known (finite, positive) class
#'   precursors, widened by the fragment tolerance plus `margin` Da and rounded
#'   outward to 1e-4 Da so the emitted MassQL range contains it.
#' @keywords internal
#' @noRd
learn_precursor_range <- function(precursor_mz, is_pos, dalton, ppm, margin) {
  p <- precursor_mz[is_pos & is.finite(precursor_mz) & precursor_mz > 0]
  if (length(p) == 0L) {
    return(c(NA_real_, NA_real_))
  }
  lo <- min(p)
  hi <- max(p)
  lo <- lo - mz_tolerance(lo, dalton, ppm) - margin
  hi <- hi + mz_tolerance(hi, dalton, ppm) + margin
  # Inner round() absorbs floating-point noise before floor()/ceiling()
  c(
    max(0, floor(round(lo * 1e4, 6L)) / 1e4),
    ceiling(round(hi * 1e4, 6L)) / 1e4
  )
}

#' @title Split a canonical ion expression into DNF clauses
#' @keywords internal
#' @noRd
expression_clauses <- function(expr) {
  if (is.na(expr) || !nzchar(expr)) {
    return(list())
  }
  lapply(
    strsplit(expr, " | ", fixed = TRUE)[[1L]],
    function(cl) strsplit(cl, " & ", fixed = TRUE)[[1L]]
  )
}

#' @title Format DNF clauses as a canonical ion expression
#' @keywords internal
#' @noRd
clauses_expression <- function(clauses) {
  paste(
    vapply(clauses, canonical_ion_conjunction, character(1L)),
    collapse = " | "
  )
}

#' @title Select candidate ions and search the best conjunction per class
#' @description One learning pass over the given labels and hit vectors,
#'   using either mRMR candidate preselection plus Branch-and-Bound
#'   (`search = "mrmr"`, the 0.1.0 algorithm) or exhaustive search over all
#'   filtered candidates (`search = "exhaustive"`).
#' @return `list(table, cands, complete)` where `table` is the
#'   `summarize_best_queries()` output, `cands` the per-class candidate ion
#'   lists and `complete` a named logical (exhaustive search completion).
#' @keywords internal
#' @noRd
learn_conjunctions <- function(
  hits,
  labels,
  p,
  only_groups = NULL,
  merged_mat = NULL,
  emit_massql = TRUE
) {
  if (is.null(merged_mat)) {
    cand_cols <- names(hits)
    merged_mat <- matrix(
      unlist(hits, use.names = FALSE),
      nrow = length(labels),
      ncol = length(cand_cols),
      dimnames = list(labels, cand_cols)
    )
  }
  exhaustive <- identical(p$search, "exhaustive")
  n_labeled <- sum(!is.na(labels))
  ions_list <- extract_candidate_ions(
    merged_mat = merged_mat,
    total_spectra = n_labeled,
    n_skel_min = p$n_skel_min,
    n_spec_min = p$n_spec_min,
    ions_max = if (exhaustive) Inf else p$ions_max,
    precision_min = p$precision_min,
    recall_min = p$recall_min,
    mcc_min = p$mcc_min,
    mrmr_redundancy_weight = p$mrmr_redundancy_weight,
    exclude_groups = background_label(),
    only_groups = only_groups
  )
  if (length(ions_list) == 0L) {
    return(list(
      table = empty_query_table(),
      cands = list(),
      complete = logical(0)
    ))
  }
  complete <- stats::setNames(rep(TRUE, length(ions_list)), names(ions_list))
  if (exhaustive) {
    parts <- lapply(names(ions_list), function(s) {
      search_best_conjunction(
        s = s,
        cands = ions_list[[s]],
        labels = labels,
        hits_lookup = hits,
        max_ions = p$ions_max,
        decimals = p$decimals,
        max_nodes = p$control$max_nodes
      )
    })
    complete[] <- vapply(parts, `[[`, logical(1L), "complete")
    candidates <- list(
      skeleton = unlist(lapply(parts, `[[`, "skeleton"), use.names = FALSE),
      ions = do.call(c, lapply(parts, `[[`, "ions")),
      tp = unlist(lapply(parts, `[[`, "tp"), use.names = FALSE),
      fp = unlist(lapply(parts, `[[`, "fp"), use.names = FALSE)
    )
  } else {
    candidates <- prune_combinations_bnb(
      ions_list = ions_list,
      skeleton = labels,
      hits_lookup = hits,
      max_ions = p$ions_max,
      decimals = p$decimals
    )
  }
  tab <- summarize_best_queries(
    candidates = candidates,
    skeleton_counts = table(labels),
    total_spectra = n_labeled,
    decimals = p$decimals,
    dalton = p$dalton,
    ppm = p$ppm,
    intensity_min = p$intensity_min,
    emit_massql = emit_massql
  )
  list(table = tab, cands = ions_list, complete = complete)
}

#' @title Greedily extend a class rule with extra DNF clauses
#' @description Adds conjunctive clauses (searched exhaustively over the
#'   class candidate list) while the rounded MCC of the disjunction strictly
#'   improves, up to `max_clauses` clauses.
#' @keywords internal
#' @noRd
extend_rule_dnf <- function(s, clauses, cands, labels, hits, mask, p) {
  rule_vec <- function(cls) {
    Reduce(
      `|`,
      lapply(cls, function(cl) Reduce(`&`, hits[cl])),
      logical(length(labels))
    ) &
      mask
  }
  is_pos <- !is.na(labels) & labels == s
  is_neg <- !is.na(labels) & labels != s
  n_pos <- sum(is_pos)
  n_total <- sum(!is.na(labels))
  cur <- rule_vec(clauses)
  cur_mcc <- round(
    calc_mcc_vec(sum(cur & is_pos), sum(cur & is_neg), n_pos, n_total),
    p$decimals
  )
  masked_hits <- if (all(mask)) {
    hits[cands]
  } else {
    lapply(hits[cands], `&`, mask)
  }
  complete <- TRUE
  while (length(clauses) < p$max_clauses) {
    found <- search_best_conjunction(
      s = s,
      cands = cands,
      labels = labels,
      hits_lookup = masked_hits,
      max_ions = p$ions_max,
      decimals = p$decimals,
      max_nodes = p$control$max_nodes,
      base_hits = cur
    )
    complete <- complete && isTRUE(found$complete)
    if (length(found$ions) == 0L) {
      break
    }
    mcc_raw <- calc_mcc_vec(found$tp, found$fp, n_pos, n_total)
    mcc <- round(mcc_raw, p$decimals)
    denom_prec <- found$tp + found$fp
    prec <- numeric(length(denom_prec))
    pos_prec <- denom_prec > 0
    if (any(pos_prec)) {
      prec[pos_prec] <- found$tp[pos_prec] / denom_prec[pos_prec]
    }
    sizes <- lengths(found$ions)
    n_frags <- vapply(
      found$ions,
      function(x) sum(is_frag_ion(x)),
      integer(1L)
    )
    canonical <- vapply(
      found$ions,
      canonical_ion_conjunction,
      character(1L),
      USE.NAMES = FALSE
    )
    k <- order(-mcc, sizes, -mcc_raw, -prec, -n_frags, canonical)[1L]
    if (mcc[k] <= cur_mcc) {
      break
    }
    clauses <- c(clauses, list(found$ions[[k]]))
    cur <- cur | Reduce(`&`, masked_hits[found$ions[[k]]])
    cur_mcc <- mcc[k]
  }
  list(
    clauses = absorb_dnf_clauses(clauses),
    mcc = cur_mcc,
    complete = complete
  )
}

#' @title Learn one diagnostic rule per class
#' @description Runs conjunction learning (globally, or per class on
#'   precursor-range masked hits when `p$precursor_range`), then optional DNF
#'   extension, and returns a rule table with list column `clauses`, numeric
#'   `prec_lo` / `prec_hi`, and logical `search_complete`.
#' @keywords internal
#' @noRd
learn_rules <- function(
  hits,
  labels,
  precursor_mz,
  p,
  base_hit_mat = NULL,
  emit_massql = TRUE
) {
  if (!isTRUE(p$precursor_range)) {
    if (!is.null(base_hit_mat)) {
      rownames(base_hit_mat) <- labels
    }
    res <- learn_conjunctions(
      hits,
      labels,
      p,
      merged_mat = base_hit_mat,
      emit_massql = FALSE
    )
    tab <- res$table
    ranges <- matrix(NA_real_, nrow = nrow(tab), ncol = 2L)
    cands <- res$cands
    complete <- res$complete
  } else {
    groups <- setdiff(
      names(which(table(labels) >= p$n_skel_min)),
      background_label()
    )
    groups <- sort(as.character(groups), method = "radix")
    if (is.null(base_hit_mat)) {
      cand_cols <- names(hits)
      base_hit_mat <- matrix(
        unlist(hits, use.names = FALSE),
        nrow = length(labels),
        ncol = length(cand_cols),
        dimnames = list(labels, cand_cols)
      )
      valid_lab <- !is.na(labels)
      keep_cand <- .colSums(
        base_hit_mat[valid_lab, , drop = FALSE],
        sum(valid_lab),
        ncol(base_hit_mat)
      ) >=
        p$n_spec_min
      base_hit_mat <- base_hit_mat[, keep_cand, drop = FALSE]
      hits_cls <- hits[keep_cand]
    } else {
      rownames(base_hit_mat) <- labels
      hits_cls <- hits
    }
    p_cls <- p
    p_cls$n_spec_min <- 1L
    parts <- lapply(groups, function(s) {
      rng <- learn_precursor_range(
        precursor_mz,
        !is.na(labels) & labels == s,
        p$dalton,
        p$ppm,
        p$control$precursor_margin
      )
      mask <- precursor_range_mask(precursor_mz, rng)
      if (all(mask)) {
        m_hits <- hits_cls
        m_mat <- base_hit_mat
      } else {
        m_hits <- lapply(hits_cls, `&`, mask)
        m_mat <- base_hit_mat & mask
      }
      res <- learn_conjunctions(
        m_hits,
        labels,
        p_cls,
        s,
        merged_mat = m_mat,
        emit_massql = FALSE
      )
      list(res = res, rng = rng)
    })
    tabs <- lapply(parts, function(x) x$res$table)
    keep <- vapply(tabs, nrow, integer(1L)) > 0L
    tab <- do.call(rbind, c(list(empty_query_table()), tabs[keep]))
    ranges <- do.call(
      rbind,
      c(
        list(matrix(numeric(0), ncol = 2L)),
        lapply(parts[keep], `[[`, "rng")
      )
    )
    cands <- do.call(c, lapply(parts[keep], function(x) x$res$cands))
    complete <- unlist(lapply(parts[keep], function(x) x$res$complete)) %||%
      logical(0)
    if (nrow(tab) > 0L) {
      ord <- order(-tab$mcc, seq_len(nrow(tab)))
      tab <- tab[ord, , drop = FALSE]
      ranges <- ranges[ord, , drop = FALSE]
    }
  }
  n <- nrow(tab)
  tab$clauses <- lapply(tab$combined_ions, expression_clauses)
  tab$prec_lo <- ranges[seq_len(n), 1L]
  tab$prec_hi <- ranges[seq_len(n), 2L]
  tab$search_complete <- unname(complete[tab$skeleton])
  if (n > 0L && p$max_clauses > 1L) {
    for (i in seq_len(n)) {
      s <- tab$skeleton[[i]]
      rng <- c(tab$prec_lo[[i]], tab$prec_hi[[i]])
      ext <- extend_rule_dnf(
        s = s,
        clauses = tab$clauses[[i]],
        cands = cands[[s]],
        labels = labels,
        hits = hits,
        mask = precursor_range_mask(precursor_mz, rng),
        p = p
      )
      tab$clauses[[i]] <- ext$clauses
      tab$mcc[[i]] <- ext$mcc
      tab$combined_ions[[i]] <- clauses_expression(ext$clauses)
      tab$search_complete[[i]] <- isTRUE(tab$search_complete[[i]]) &&
        isTRUE(ext$complete)
    }
    tab <- tab[order(-tab$mcc, seq_len(n)), , drop = FALSE]
  }
  if (n > 0L) {
    tab$massql <- if (isTRUE(emit_massql)) {
      to_massql(
        tab$combined_ions,
        dalton = p$dalton,
        ppm = p$ppm,
        intensity_min = p$intensity_min,
        precursor_range = if (isTRUE(p$precursor_range)) {
          cbind(tab$prec_lo, tab$prec_hi)
        } else {
          NULL
        }
      )
    } else {
      character(n)
    }
  }
  rownames(tab) <- NULL
  tab
}

#' @title Emit a progress message when verbose is TRUE
#' @keywords internal
#' @noRd
log_step <- function(verbose, ...) {
  if (isTRUE(verbose)) {
    message(...)
  }
}

#' @title Discover m/z-binned fragment and neutral-loss candidate ions
#' @description Label-free candidate discovery (0.1.0 algorithm): preprocess,
#'   harmonize m/z across spectra, derive neutral losses, build feature
#'   matrices and keep features present in `>= n_spec_min` spectra with summed
#'   relative intensity `> zero_val`.
#' @return Character vector of `_frag` / `_nl` tokens.
#' @keywords internal
#' @noRd
discover_mz_ions <- function(
  spectra_obj,
  dalton,
  ppm,
  decimals,
  intensity_min,
  n_spec_min,
  zero_val,
  on_stage = NULL
) {
  if (length(spectra_obj) == 0L) {
    return(character(0))
  }
  emit <- function(...) {
    if (!is.null(on_stage)) {
      on_stage(paste0(...))
    }
  }
  emit(
    "Preprocessing ",
    length(spectra_obj),
    " MS2 spectra (relative intensity >= ",
    intensity_min,
    "%)."
  )
  sp_1 <- preprocess_spectra(
    spectra_obj,
    dalton = dalton,
    ppm = ppm,
    intensity_min = intensity_min
  )
  emit(
    "Harmonizing fragment and neutral-loss m/z values (tolerance ",
    dalton,
    " Da + ",
    ppm,
    " ppm)."
  )
  sp_w <- harmonize_mzs(sp_1, dalton = dalton, ppm = ppm)
  sp_nl <- sp_1 |>
    Spectra::neutralLoss(
      Spectra::PrecursorMzParam(
        filterPeaks = "abovePrecursor",
        msLevel = ms2_level,
        tolerance = dalton,
        ppm = ppm
      )
    ) |>
    Spectra::reduceSpectra(tolerance = dalton, ppm = ppm) |>
    normalize_and_filter_spectra(intensity_min)
  sp_w_nl <- harmonize_mzs(sp_nl, dalton = dalton, ppm = ppm)

  frag_mat <- extract_feature_matrix(
    sp_w,
    suffix = "frag",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  nl_mat <- extract_feature_matrix(
    sp_w_nl,
    suffix = "nl",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  unique(c(
    colnames(frag_mat)[colSums(frag_mat) > zero_val],
    colnames(nl_mat)[colSums(nl_mat) > zero_val]
  ))
}

#' @title Discover candidate ions with the configured feature mode
#' @return `list(ions, formulas)`; `formulas` is `NULL` in `"mz"` mode.
#' @keywords internal
#' @noRd
discover_candidates <- function(spectra_obj, p) {
  if (identical(p$feature_mode, "formula")) {
    d <- discover_formula_ions(
      spectra_obj,
      decimals = p$decimals,
      intensity_min = p$intensity_min,
      n_spec_min = p$n_spec_min,
      zero_val = p$zero_val,
      formula_ppm = p$control$formula_ppm,
      formula_dalton = p$control$formula_dalton,
      dalton = p$dalton,
      ppm = p$ppm
    )
    log_step(
      p$verbose,
      "Formula-annotated ",
      d$n_annotated,
      " of ",
      length(spectra_obj),
      " spectra."
    )
    return(list(ions = d$ions, formulas = d$formulas))
  }
  list(
    ions = discover_mz_ions(
      spectra_obj,
      dalton = p$dalton,
      ppm = p$ppm,
      decimals = p$decimals,
      intensity_min = p$intensity_min,
      n_spec_min = p$n_spec_min,
      zero_val = p$zero_val,
      on_stage = if (isTRUE(p$verbose)) message else NULL
    ),
    formulas = NULL
  )
}

#' @title Concatenate library and background query data
#' @keywords internal
#' @noRd
combine_query_data <- function(qd, bg) {
  if (is.null(bg) || length(bg$mz) == 0L) {
    return(qd)
  }
  list(
    mz = c(qd$mz, bg$mz),
    precursor_mz = c(qd$precursor_mz, bg$precursor_mz),
    skeleton = c(qd$skeleton, rep(background_label(), length(bg$mz)))
  )
}

#' @title Fit diagnostic rules on a library (and optional background)
#' @description Runs candidate discovery on the library spectra, scores every
#'   candidate on library plus background spectra, and learns one rule per
#'   class.
#' @return `list(rules, qd, formulas, hits)`; `rules` is the `learn_rules()`
#'   table (empty when no candidates are found).
#' @keywords internal
#' @noRd
fit_queries <- function(lib, bg, p) {
  log_step(p$verbose, "Discovering candidate ions (", p$feature_mode, ").")
  disc <- discover_candidates(lib, p)
  qd <- combine_query_data(
    prepare_query_data(lib, intensity_min = p$intensity_min),
    bg
  )
  empty <- list(
    rules = empty_rule_table(),
    qd = qd,
    formulas = disc$formulas,
    hits = NULL
  )
  if (length(disc$ions) == 0L) {
    return(empty)
  }
  hits <- precompute_ion_hits(
    unique_ions = disc$ions,
    all_mz = qd$mz,
    precursor_mz = qd$precursor_mz,
    valid_prec_and_spec = is.finite(qd$precursor_mz) & (lengths(qd$mz) > 0L),
    dalton = p$dalton,
    ppm = p$ppm
  )
  log_step(p$verbose, "Selecting candidate ions per skeleton.")
  log_step(p$verbose, "Searching ion combinations.")
  rules <- learn_rules(hits, qd$skeleton, qd$precursor_mz, p)
  list(rules = rules, qd = qd, formulas = disc$formulas, hits = hits)
}

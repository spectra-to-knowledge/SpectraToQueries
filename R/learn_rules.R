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
#'   found so far, and a child is kept only if it removes at least one false
#'   positive. Search stops after `max_nodes` node expansions.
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

  score <- function(tp, fp) {
    round(calc_mcc_vec(tp_b + tp, fp_b + fp, n_pos, n_total), decimals)
  }
  tp1 <- colSums(pos_mat)
  fp1 <- colSums(neg_mat)
  mcc1 <- score(tp1, fp1)
  best <- max(mcc1)

  st <- new.env(parent = emptyenv())
  st$best <- best
  st$nodes <- 0L
  st$complete <- TRUE
  st$found <- list()
  record <- function(idx, tp, fp, mcc) {
    if (mcc > st$best) {
      st$best <- mcc
      st$found <- list()
    }
    if (mcc >= st$best) {
      st$found[[length(st$found) + 1L]] <- list(
        ions = cands[idx],
        tp = tp_b + tp,
        fp = fp_b + fp
      )
    }
  }
  for (j in seq_len(m)) {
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
    fp_v <- colSums(neg_mat[nh, js, drop = FALSE])
    keep <- fp_v < fp
    if (!any(keep)) {
      return(invisible(NULL))
    }
    js <- js[keep]
    fp_v <- fp_v[keep]
    tp_v <- colSums(pos_mat[ph, js, drop = FALSE])
    keep <- tp_v > 0
    if (!any(keep)) {
      return(invisible(NULL))
    }
    js <- js[keep]
    fp_v <- fp_v[keep]
    tp_v <- tp_v[keep]
    mcc_v <- score(tp_v, fp_v)
    for (r in seq_along(js)) {
      record(c(idx, js[r]), tp_v[r], fp_v[r], mcc_v[r])
    }
    if (length(idx) + 1L >= max_ions) {
      return(invisible(NULL))
    }
    # Explore the most promising children first so the bound tightens early
    ub_v <- score(tp_v, 0)
    for (r in order(mcc_v, decreasing = TRUE)) {
      if (fp_v[r] > 0 && ub_v[r] > st$best) {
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
    ub1 <- score(tp1, 0)
    for (j in order(mcc1, decreasing = TRUE)) {
      if (fp1[j] > 0 && tp1[j] > 0 && ub1[j] > st$best) {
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

  found <- st$found
  list(
    skeleton = rep(s, length(found)),
    ions = lapply(found, `[[`, "ions"),
    tp = vapply(found, `[[`, numeric(1L), "tp"),
    fp = vapply(found, `[[`, numeric(1L), "fp"),
    complete = st$complete
  )
}

#' @title Evaluate DNF ion rules (with optional precursor range) on spectra
#' @param clauses List of character vectors (one per conjunctive clause).
#' @param prec_range Numeric `c(lo, hi)` or `NULL`.
#' @param qd Query data list (`mz`, `precursor_mz`).
#' @return Logical vector over spectra.
#' @keywords internal
#' @noRd
rule_hits <- function(clauses, prec_range, qd, dalton, ppm) {
  n <- length(qd$mz)
  if (length(clauses) == 0L) {
    return(logical(n))
  }
  toks <- unique(unlist(clauses, use.names = FALSE))
  hits <- precompute_ion_hits(
    unique_ions = toks,
    all_mz = qd$mz,
    precursor_mz = qd$precursor_mz,
    valid_prec_and_spec = is.finite(qd$precursor_mz) & lengths(qd$mz) > 0L,
    dalton = dalton,
    ppm = ppm
  )
  out <- Reduce(
    `|`,
    lapply(clauses, function(cl) Reduce(`&`, hits[cl])),
    logical(n)
  )
  out & precursor_range_mask(qd$precursor_mz, prec_range)
}

#' @title Logical mask of spectra whose precursor m/z lies in a closed range
#' @keywords internal
#' @noRd
precursor_range_mask <- function(precursor_mz, prec_range) {
  if (is.null(prec_range) || anyNA(prec_range)) {
    return(rep(TRUE, length(precursor_mz)))
  }
  ok <- is.finite(precursor_mz)
  ok & precursor_mz >= prec_range[[1L]] & precursor_mz <= prec_range[[2L]]
}

#' @title Learn the precursor m/z range of a class
#' @description Closed range spanning the class precursors, widened by the
#'   fragment tolerance plus `margin` Da and rounded outward to 1e-4 Da so the
#'   emitted MassQL range contains it.
#' @keywords internal
#' @noRd
learn_precursor_range <- function(precursor_mz, is_pos, dalton, ppm, margin) {
  p <- precursor_mz[is_pos & is.finite(precursor_mz)]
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
learn_conjunctions <- function(hits, labels, p, only_groups = NULL) {
  cand_cols <- names(hits)
  merged_mat <- matrix(
    unlist(hits, use.names = FALSE),
    nrow = length(labels),
    ncol = length(cand_cols),
    dimnames = list(labels, cand_cols)
  )
  exhaustive <- identical(p$search, "exhaustive")
  ions_list <- extract_candidate_ions(
    merged_mat = merged_mat,
    total_spectra = length(labels),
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
    total_spectra = length(labels),
    decimals = p$decimals,
    dalton = p$dalton,
    ppm = p$ppm,
    intensity_min = p$intensity_min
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
  n_total <- sum(!is.na(labels))
  cur <- rule_vec(clauses)
  cur_mcc <- round(
    calc_mcc_vec(sum(cur & is_pos), sum(cur & !is_pos), sum(is_pos), n_total),
    p$decimals
  )
  while (length(clauses) < p$max_clauses) {
    found <- search_best_conjunction(
      s = s,
      cands = cands,
      labels = labels,
      hits_lookup = lapply(hits[cands], `&`, mask),
      max_ions = p$ions_max,
      decimals = p$decimals,
      max_nodes = p$control$max_nodes,
      base_hits = cur
    )
    # Single ions are always recorded, so `found` is never empty
    mcc <- round(
      calc_mcc_vec(found$tp, found$fp, sum(is_pos), n_total),
      p$decimals
    )
    sizes <- lengths(found$ions)
    k <- order(-mcc, sizes, -found$tp)[1L]
    if (mcc[k] <= cur_mcc) {
      break
    }
    clauses <- c(clauses, list(found$ions[[k]]))
    cur <- rule_vec(clauses)
    cur_mcc <- mcc[k]
  }
  list(clauses = clauses, mcc = cur_mcc)
}

#' @title Learn one diagnostic rule per class
#' @description Runs conjunction learning (globally, or per class on
#'   precursor-range masked hits when `p$precursor_range`), then optional DNF
#'   extension, and returns a rule table with list column `clauses`, numeric
#'   `prec_lo` / `prec_hi`, and logical `search_complete`.
#' @keywords internal
#' @noRd
learn_rules <- function(hits, labels, precursor_mz, p) {
  if (!isTRUE(p$precursor_range)) {
    res <- learn_conjunctions(hits, labels, p)
    tab <- res$table
    ranges <- matrix(NA_real_, nrow = nrow(tab), ncol = 2L)
    cands <- res$cands
    complete <- res$complete
  } else {
    groups <- setdiff(
      names(which(table(labels) >= p$n_skel_min)),
      background_label()
    )
    groups <- sort(groups, method = "radix")
    parts <- lapply(groups, function(s) {
      rng <- learn_precursor_range(
        precursor_mz,
        labels == s,
        p$dalton,
        p$ppm,
        p$control$precursor_margin
      )
      mask <- precursor_range_mask(precursor_mz, rng)
      res <- learn_conjunctions(lapply(hits, `&`, mask), labels, p, s)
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
    }
    tab <- tab[order(-tab$mcc, seq_len(n)), , drop = FALSE]
  }
  if (n > 0L) {
    tab$massql <- to_massql(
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
  }
  rownames(tab) <- NULL
  tab
}

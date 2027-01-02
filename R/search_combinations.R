#' @name search-combinations-internal
#' @title Exact Branch-and-Bound Combination Search and 7-Key Rule Ranking
#' @description Breadth-first Branch-and-Bound enumeration of candidate ion
#'   conjunctions per class and deterministic tie-breaking summarization.
#' @details
#'   * Admissible zero-FP upper bound: adding an ion to a conjunction `C`
#'     cannot increase `TP` (`TP(C & j) <= TP(C)`) and cannot decrease `TN`
#'     below `N_neg` (`FP >= 0`). Since MCC is strictly non-decreasing in `TP`
#'     (for `TP + FP <= N_pos` or at fixed `FP = 0`) and maximized at `FP = 0`
#'     for any fixed `TP > 0`, `round(MCC(TP(C), 0), decimals)` upper-bounds
#'     every strict superset of `C`. Any child failing to eliminate at least
#'     one false positive (`FP(C & j) == FP(C)`) is strictly dominated.
#'   * 7-key rule total order:
#'     `(-round(MCC), n_ions, -MCC_raw, -precision, -n_frags, canonical_ions,`
#'     `skeleton)`.
#'     `summarize_best_queries()` pre-filters per skeleton to candidates tying
#'     the best numeric 5-tuple before calling `canonical_ion_conjunction()`.
#'   * Complexity: worst-case exponential in `ions_max`, heavily pruned in
#'     practice; `.colSums()` eliminates `is.data.frame()` dispatch overhead.
#' @keywords internal
#' @noRd
NULL

#' @title Build positive/negative hit matrices and initial BnB frontier
#' @keywords internal
#' @noRd
init_bnb_state <- function(
  cands,
  skeleton,
  s,
  hits_lookup,
  decimals,
  total_spectra
) {
  m <- length(cands)
  is_pos <- !is.na(skeleton) & (skeleton == s)
  is_neg <- !is.na(skeleton) & (skeleton != s)
  n_pos <- sum(is_pos)
  n_neg <- sum(is_neg)

  pos_mat <- matrix(
    unlist(
      lapply(cands, function(u) hits_lookup[[u]][is_pos]),
      use.names = FALSE
    ),
    nrow = n_pos,
    ncol = m
  )
  neg_mat <- matrix(
    unlist(
      lapply(cands, function(u) hits_lookup[[u]][is_neg]),
      use.names = FALSE
    ),
    nrow = n_neg,
    ncol = m
  )

  kept_tp <- .colSums(pos_mat, n_pos, m)
  kept_fp <- .colSums(neg_mat, n_neg, m)
  active <- lapply(seq_len(m), function(j) {
    list(
      idx = j,
      last = j,
      ph = which(pos_mat[, j]),
      nh = which(neg_mat[, j]),
      tp = kept_tp[j],
      fp = kept_fp[j]
    )
  })
  best_mcc <- max(round(
    calc_mcc_counts_fast(
      kept_tp,
      kept_fp,
      as.numeric(n_pos),
      as.numeric(total_spectra)
    ),
    decimals
  ))

  list(
    pos_mat = pos_mat,
    neg_mat = neg_mat,
    n_pos = n_pos,
    kept_tp = kept_tp,
    kept_fp = kept_fp,
    active = active,
    best_mcc = best_mcc
  )
}

#' @title Filter BnB frontier nodes whose zero-FP upper bound exceeds best_mcc
#' @keywords internal
#' @noRd
filter_expandable_bnb_nodes <- function(
  active,
  m,
  n_pos,
  total_spectra,
  decimals,
  best_mcc
) {
  Filter(
    function(node) {
      node$last < m &&
        node$tp > 0 &&
        node$fp > 0 &&
        round(
          calc_mcc_counts_fast(
            node$tp,
            0.0,
            as.numeric(n_pos),
            as.numeric(total_spectra)
          ),
          decimals
        ) >
          best_mcc
    },
    active
  )
}

#' @title Expand one BnB search level across all expandable parent nodes
#' @keywords internal
#' @noRd
expand_bnb_level <- function(
  expandable,
  cands,
  pos_mat,
  neg_mat,
  n_pos,
  total_spectra,
  decimals,
  best_mcc,
  has_next_level
) {
  m <- length(cands)
  max_children <- sum(m - vapply(expandable, `[[`, integer(1L), "last"))
  next_active <- if (has_next_level) vector("list", max_children) else NULL
  lvl_ions <- vector("list", max_children)
  lvl_tp <- numeric(max_children)
  lvl_fp <- numeric(max_children)
  n_next <- 0L
  n_act <- 0L

  for (node in expandable) {
    cand_js <- (node$last + 1L):m
    nh <- node$nh
    fp_vec <- .colSums(
      neg_mat[nh, cand_js, drop = FALSE],
      length(nh),
      length(cand_js)
    )
    # Prune if adding ion j fails to eliminate any false positives
    keep_fp <- fp_vec < node$fp
    if (!any(keep_fp)) {
      next
    }
    cand_js <- cand_js[keep_fp]
    fp_vec <- fp_vec[keep_fp]

    ph <- node$ph
    tp_vec <- .colSums(
      pos_mat[ph, cand_js, drop = FALSE],
      length(ph),
      length(cand_js)
    )
    keep_tp <- tp_vec > 0
    if (!any(keep_tp)) {
      next
    }
    cand_js <- cand_js[keep_tp]
    fp_vec <- fp_vec[keep_tp]
    tp_vec <- tp_vec[keep_tp]

    n_pos_d <- as.numeric(n_pos)
    n_tot_d <- as.numeric(total_spectra)
    mcc_vec <- round(
      calc_mcc_counts_fast(tp_vec, fp_vec, n_pos_d, n_tot_d),
      decimals
    )
    best_mcc <- max(best_mcc, max(mcc_vec))
    ub_vec <- if (has_next_level) {
      round(
        calc_mcc_counts_fast(tp_vec, numeric(length(tp_vec)), n_pos_d, n_tot_d),
        decimals
      )
    } else {
      NULL
    }

    base_idx <- node$idx
    for (r in seq_along(cand_js)) {
      j <- cand_js[r]
      idx_new <- c(base_idx, j)
      n_next <- n_next + 1L
      lvl_ions[[n_next]] <- cands[idx_new]
      lvl_tp[n_next] <- tp_vec[r]
      lvl_fp[n_next] <- fp_vec[r]
      if (has_next_level && j < m && fp_vec[r] > 0 && ub_vec[r] > best_mcc) {
        n_act <- n_act + 1L
        next_active[[n_act]] <- list(
          idx = idx_new,
          last = j,
          ph = ph[pos_mat[ph, j]],
          nh = nh[neg_mat[nh, j]],
          tp = tp_vec[r],
          fp = fp_vec[r]
        )
      }
    }
  }

  keep_idx <- seq_len(n_next)
  list(
    ions = lvl_ions[keep_idx],
    tp = lvl_tp[keep_idx],
    fp = lvl_fp[keep_idx],
    active = if (n_act > 0L) next_active[seq_len(n_act)] else list(),
    best_mcc = best_mcc
  )
}

#' @title Search ion combinations for one skeleton via Branch-and-Bound
#' @keywords internal
#' @noRd
prune_skeleton_bnb <- function(
  s,
  cands,
  skeleton,
  hits_lookup,
  max_ions,
  decimals,
  total_spectra
) {
  m <- length(cands)
  if (m == 0L) {
    return(NULL)
  }

  st <- init_bnb_state(
    cands = cands,
    skeleton = skeleton,
    s = s,
    hits_lookup = hits_lookup,
    decimals = decimals,
    total_spectra = total_spectra
  )
  active <- st$active
  best_mcc <- st$best_mcc
  max_k <- min(m, as.integer(max_ions))
  level_ions <- vector("list", max_k)
  level_tp <- vector("list", max_k)
  level_fp <- vector("list", max_k)
  level_ions[[1L]] <- as.list(cands)
  level_tp[[1L]] <- st$kept_tp
  level_fp[[1L]] <- st$kept_fp
  n_levels <- 1L

  for (k in seq_len(max(0L, max_k - 1L))) {
    expandable <- filter_expandable_bnb_nodes(
      active = active,
      m = m,
      n_pos = st$n_pos,
      total_spectra = total_spectra,
      decimals = decimals,
      best_mcc = best_mcc
    )
    if (length(expandable) == 0L) {
      break
    }

    lvl <- expand_bnb_level(
      expandable = expandable,
      cands = cands,
      pos_mat = st$pos_mat,
      neg_mat = st$neg_mat,
      n_pos = st$n_pos,
      total_spectra = total_spectra,
      decimals = decimals,
      best_mcc = best_mcc,
      has_next_level = k < (max_k - 1L)
    )
    best_mcc <- lvl$best_mcc
    if (length(lvl$ions) == 0L) {
      break
    }
    n_levels <- n_levels + 1L
    level_ions[[n_levels]] <- lvl$ions
    level_tp[[n_levels]] <- lvl$tp
    level_fp[[n_levels]] <- lvl$fp
    if (length(lvl$active) == 0L) {
      break
    }
    active <- lvl$active
  }

  kept_combs <- do.call(c, level_ions[seq_len(n_levels)])
  list(
    skeleton = rep(s, length(kept_combs)),
    ions = kept_combs,
    tp = unlist(level_tp[seq_len(n_levels)], use.names = FALSE),
    fp = unlist(level_fp[seq_len(n_levels)], use.names = FALSE)
  )
}

#' @title Prune redundant superset combinations via exact Branch-and-Bound
#' @keywords internal
#' @noRd
prune_combinations_bnb <- function(
  ions_list,
  skeleton,
  hits_lookup,
  max_ions,
  decimals
) {
  total_spectra <- sum(!is.na(skeleton))
  valid_names <- names(hits_lookup)
  skel_names <- names(ions_list)
  empty_eval <- list(
    skeleton = character(0),
    ions = list(),
    tp = numeric(0),
    fp = numeric(0)
  )
  if (length(skel_names) == 0L || total_spectra == 0) {
    return(empty_eval)
  }

  parts <- Filter(
    Negate(is.null),
    lapply(skel_names, function(s) {
      prune_skeleton_bnb(
        s = s,
        cands = intersect(ions_list[[s]], valid_names),
        skeleton = skeleton,
        hits_lookup = hits_lookup,
        max_ions = max_ions,
        decimals = decimals,
        total_spectra = total_spectra
      )
    })
  )

  list(
    skeleton = unlist(
      c(list(character(0)), lapply(parts, `[[`, "skeleton")),
      use.names = FALSE
    ),
    ions = do.call(c, c(list(list()), lapply(parts, `[[`, "ions"))),
    tp = unlist(
      c(list(numeric(0)), lapply(parts, `[[`, "tp")),
      use.names = FALSE
    ),
    fp = unlist(
      c(list(numeric(0)), lapply(parts, `[[`, "fp")),
      use.names = FALSE
    )
  )
}

#' @title Evaluate query MCC and summarize minimal best queries per skeleton
#' @keywords internal
#' @noRd
summarize_best_queries <- function(
  candidates,
  skeleton_counts,
  total_spectra,
  decimals,
  dalton,
  ppm,
  intensity_min,
  emit_massql = TRUE
) {
  if (length(candidates$ions) == 0L) {
    return(empty_query_table())
  }

  skel_vec <- candidates$skeleton
  ions_vec <- candidates$ions
  tp <- as.numeric(candidates$tp)
  fp <- as.numeric(candidates$fp)
  n_pos <- as.numeric(unname(skeleton_counts[skel_vec]))

  mcc_raw_vec <- calc_mcc_counts_fast(
    tp,
    fp,
    n_pos,
    as.numeric(total_spectra)
  )
  mcc_vec <- round(mcc_raw_vec, decimals)
  denom_prec <- tp + fp
  prec_vec <- numeric(length(denom_prec))
  pos_prec <- denom_prec > 0
  if (any(pos_prec)) {
    prec_vec[pos_prec] <- tp[pos_prec] / denom_prec[pos_prec]
  }

  n_ions_vec <- lengths(ions_vec)
  n_frags_vec <- vapply(
    ions_vec,
    function(x) sum(is_frag_ion(x)),
    integer(1L)
  )

  # Pre-filter per skeleton to candidates attaining the best numeric 5-tuple
  # before formatting canonical ion strings
  ord_num <- order(
    skel_vec,
    -mcc_vec,
    n_ions_vec,
    -mcc_raw_vec,
    -prec_vec,
    -n_frags_vec
  )
  first_skel <- !duplicated(skel_vec[ord_num])
  rep_idx <- cumsum(first_skel)
  lead_idx <- ord_num[first_skel][rep_idx]
  tie_ok <- mcc_vec[ord_num] == mcc_vec[lead_idx] &
    n_ions_vec[ord_num] == n_ions_vec[lead_idx] &
    mcc_raw_vec[ord_num] == mcc_raw_vec[lead_idx] &
    prec_vec[ord_num] == prec_vec[lead_idx] &
    n_frags_vec[ord_num] == n_frags_vec[lead_idx]
  surv <- ord_num[tie_ok]

  canonical_surv <- vapply(
    ions_vec[surv],
    canonical_ion_conjunction,
    character(1L),
    USE.NAMES = FALSE
  )

  # Final 7-key total order: rounded MCC, parsimony, unrounded MCC, precision,
  # fragments, canonical ion conjunction, and skeleton name
  ord_win <- order(
    -mcc_vec[surv],
    n_ions_vec[surv],
    -mcc_raw_vec[surv],
    -prec_vec[surv],
    -n_frags_vec[surv],
    canonical_surv,
    skel_vec[surv]
  )
  win_idx <- surv[ord_win]
  win_canon <- canonical_surv[ord_win]
  first_win <- !duplicated(skel_vec[win_idx])
  final_idx <- win_idx[first_win]
  combined_vec <- win_canon[first_win]
  massql_vec <- if (isTRUE(emit_massql)) {
    to_massql(
      combined_vec,
      dalton = dalton,
      ppm = ppm,
      intensity_min = intensity_min
    )
  } else {
    character(length(combined_vec))
  }
  data.frame(
    skeleton = skel_vec[final_idx],
    mcc = mcc_vec[final_idx],
    combined_ions = combined_vec,
    massql = massql_vec,
    stringsAsFactors = FALSE
  )
}

#' @name validate-internal
#' @title Conditional Permutation Test and Group-Preaggregated BLAS Bootstrap
#' @description Estimates statistical significance and resampling uncertainty
#'   for learned rules while preserving the caller's `.Random.seed` state.
#' @details
#'   * Conditional Phipson-Smyth permutation test: labels are assigned per
#'     structure group (majority label, radix tie-break) and permuted via a
#'     single `sample.int(n_grp)` draw per iteration. Only permutations giving
#'     a class at least `n_skel_min` spectra enter its denominator:
#'     `perm_p = (1 + exceed) / (n_eligible + 1)`, followed by BH adjustment
#'     (`perm_q`). Invariant group mappings and filtered incidence matrix
#'     `nz_mat` are hoisted outside the loop, and `emit_massql = FALSE` skips
#'     MassQL compilation on null rules.
#'   * Group-preaggregated BLAS bootstrap: per-group rule confusion counts
#'     (`grp_pos`, `grp_tp`, `grp_fp` of shape `G x R`) and sizes `grp_size`
#'     are tabulated once. Resample weight matrix `W` (`G x B`) records
#'     `tabulate(sample.int(n_grp, replace = TRUE), n_grp)` for each draw, and
#'     all `R x B` confusion matrices are evaluated via `crossprod()`.
#'   * Complexity: permutation `O(B * T_learn)`; bootstrap `O(G * R * B)` BLAS
#'     with exact integer counts in IEEE-754 double.
#' @keywords internal
#' @noRd
NULL

#' @title Evaluate an expression with a temporary RNG seed
#' @description Restores the caller's `.Random.seed` (or its absence) on exit
#'   so validation never perturbs the user's random stream.
#' @keywords internal
#' @noRd
with_seed <- function(seed, expr) {
  genv <- globalenv()
  seed_var <- ".Random.seed"
  had_seed <- exists(seed_var, envir = genv, inherits = FALSE)
  if (had_seed) {
    old <- get(seed_var, envir = genv, inherits = FALSE)
  }
  on.exit(
    if (had_seed) {
      assign(seed_var, old, envir = genv)
    } else if (exists(seed_var, envir = genv, inherits = FALSE)) {
      rm(list = seed_var, envir = genv)
    },
    add = TRUE
  )
  set.seed(seed)
  expr
}

#' @title Append the plain `cv_folds` column to a report
#' @keywords internal
#' @noRd
add_cv_column <- function(tab, p, cv_mcc) {
  if (!isTRUE(p$validate) && !is.null(p$cv_folds)) {
    tab$cv_mcc <- cv_mcc %||% numeric(nrow(tab))
  }
  tab
}

#' @title Permute labels across structure groups
#' @description Each group carries its most frequent label (ties broken by
#'   radix sort); labels are permuted unrestrictedly across groups so
#'   replicate spectra of one structure keep a shared label.
#' @keywords internal
#' @noRd
permute_group_labels <- function(labels, groups) {
  grp_ids <- unique(groups)
  gi <- match(groups, grp_ids)
  grp_label <- vapply(
    seq_along(grp_ids),
    function(g) {
      tab <- table(labels[gi == g])
      sort(names(tab)[tab == max(tab)], method = "radix")[[1L]]
    },
    character(1L)
  )
  new_label <- grp_label[sample.int(length(grp_ids))]
  new_label[gi]
}

#' @title Label-permutation null distribution of the best rule MCC per class
#' @description Reruns the full rule selection (`learn_rules()`) on the
#'   label-free candidate hit vectors after group-level label permutation.
#'   Discovery is label-free and is not repeated. Only classes with at least
#'   `n_skel_min` spectra are reported, so the null of a class is restricted to
#'   the permutations that also give it `n_skel_min` spectra: counting the
#'   others, which learn no rule, as MCC 0 would understate `perm_p`.
#' @return `data.frame` with `skeleton`, `perm_p`, `perm_q`.
#' @keywords internal
#' @noRd
permutation_test_rules <- function(fit, p, groups) {
  classes <- fit$rules$skeleton
  obs <- fit$rules$mcc
  labels <- fit$qd$skeleton
  n_lib <- length(groups)
  lib_idx <- seq_len(n_lib)
  lib_labels <- labels[lib_idx]
  grp_ids <- unique(groups)
  gi <- match(groups, grp_ids)
  n_grp <- length(grp_ids)
  grp_label <- vapply(
    seq_len(n_grp),
    function(g) {
      tab <- table(lib_labels[gi == g])
      sort(names(tab)[tab == max(tab)], method = "radix")[[1L]]
    },
    character(1L)
  )
  cand_cols <- names(fit$hits)
  base_hit_mat <- matrix(
    unlist(fit$hits, use.names = FALSE),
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
  nz_mat <- base_hit_mat[, keep_cand, drop = FALSE]
  hits_sub <- fit$hits[keep_cand]

  exceed <- numeric(length(classes))
  n_eligible <- numeric(length(classes))
  n_perm <- as.integer(p$control$n_perm)
  for (b in seq_len(n_perm)) {
    perm <- labels
    perm[lib_idx] <- grp_label[sample.int(n_grp)][gi]
    null_rules <- learn_rules(
      hits_sub,
      perm,
      fit$qd$precursor_mz,
      p,
      base_hit_mat = nz_mat,
      emit_massql = FALSE
    )
    null_mcc <- null_rules$mcc[match(classes, null_rules$skeleton)]
    null_mcc[is.na(null_mcc)] <- -Inf
    eligible <- tabulate(match(perm, classes), length(classes)) >= p$n_skel_min
    n_eligible <- n_eligible + eligible
    exceed <- exceed + (eligible & null_mcc >= obs - 1e-12)
  }
  perm_p <- (1 + exceed) / (n_eligible + 1)
  data.frame(
    skeleton = classes,
    perm_p = perm_p,
    perm_q = stats::p.adjust(perm_p, method = "BH"),
    stringsAsFactors = FALSE
  )
}

#' @title Group bootstrap percentile intervals of the selected rule MCC
#' @param groups Integer group ids of all scored spectra (library, then
#'   background).
#' @keywords internal
#' @noRd
bootstrap_rules <- function(fit, p, groups) {
  rules <- fit$rules
  labels <- fit$qd$skeleton
  n_rules <- nrow(rules)
  grp_ids <- sort(unique(groups))
  gi <- match(groups, grp_ids)
  n_grp <- length(grp_ids)
  grp_size <- as.double(tabulate(gi, n_grp))
  grp_pos <- matrix(0.0, nrow = n_grp, ncol = n_rules)
  grp_tp <- matrix(0.0, nrow = n_grp, ncol = n_rules)
  grp_fp <- matrix(0.0, nrow = n_grp, ncol = n_rules)
  for (i in seq_len(n_rules)) {
    h_i <- rule_hits(
      rules$clauses[[i]],
      c(rules$prec_lo[[i]], rules$prec_hi[[i]]),
      fit$qd,
      p$dalton,
      p$ppm,
      hits = fit$hits
    )
    pos_i <- labels == rules$skeleton[[i]]
    grp_pos[, i] <- as.double(tabulate(gi[pos_i], n_grp))
    grp_tp[, i] <- as.double(tabulate(gi[h_i & pos_i], n_grp))
    grp_fp[, i] <- as.double(tabulate(gi[h_i & !pos_i], n_grp))
  }
  n_boot <- as.integer(p$control$n_boot)
  weights <- matrix(0.0, nrow = n_grp, ncol = n_boot)
  for (b in seq_len(n_boot)) {
    weights[, b] <- tabulate(sample.int(n_grp, replace = TRUE), n_grp)
  }
  n_rows_b <- as.double(crossprod(grp_size, weights))
  n_pos_mat <- crossprod(grp_pos, weights)
  tp_mat <- crossprod(grp_tp, weights)
  fp_mat <- crossprod(grp_fp, weights)
  boot <- matrix(NA_real_, nrow = n_rules, ncol = n_boot)
  if (n_rules > 0L) {
    n_tot_mat <- matrix(n_rows_b, nrow = n_rules, ncol = n_boot, byrow = TRUE)
    ok <- n_pos_mat > 0 & n_pos_mat < n_tot_mat
    if (any(ok)) {
      boot[ok] <- calc_mcc_counts_fast(
        tp_mat[ok],
        fp_mat[ok],
        n_pos_mat[ok],
        n_tot_mat[ok]
      )
    }
  }
  ci <- apply(boot, 1L, function(x) {
    if (all(is.na(x))) {
      c(NA_real_, NA_real_)
    } else {
      stats::quantile(x, probs = c(0.025, 0.975), names = FALSE, na.rm = TRUE)
    }
  })
  data.frame(
    skeleton = rules$skeleton,
    mcc_ci_lo = round(ci[1L, ], p$decimals),
    mcc_ci_hi = round(ci[2L, ], p$decimals),
    stringsAsFactors = FALSE
  )
}

#' @title Validate learned rules (cross-validation, permutation, bootstrap)
#' @keywords internal
#' @noRd
validate_rules <- function(lib, bg, fit, p) {
  groups <- cv_groups(lib, fit, p)
  cv <- cross_validate_rules(lib, bg, fit, p, groups)
  rs_groups <- resampling_groups(groups %||% fit$groups)
  with_seed(p$control$seed, {
    perm <- permutation_test_rules(fit, p, rs_groups)
    boot <- bootstrap_rules(fit, p, c(rs_groups, max(rs_groups) + bg$groups))
  })
  out <- merge(cv, perm, by = "skeleton", sort = FALSE)
  merge(out, boot, by = "skeleton", sort = FALSE)
}

#' @title Align validation columns to the report rows
#' @keywords internal
#' @noRd
validation_columns <- function(validation, skeleton) {
  cols <- c(
    "cv_mcc",
    "cv_mcc_sd",
    "cv_precision",
    "cv_recall",
    "perm_p",
    "perm_q",
    "mcc_ci_lo",
    "mcc_ci_hi"
  )
  out <- as.data.frame(
    stats::setNames(
      rep(list(numeric(length(skeleton))), length(cols)),
      cols
    )
  )
  if (length(skeleton) == 0L) {
    return(out)
  }
  if (is.null(validation)) {
    out[] <- NA_real_
    return(out)
  }
  idx <- match(skeleton, validation$skeleton)
  for (cl in cols) {
    out[[cl]] <- validation[[cl]][idx]
  }
  out
}

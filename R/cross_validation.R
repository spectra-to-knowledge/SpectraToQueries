#' @title Deterministically assign stratified (optionally grouped) CV folds
#' @description Assigns spectra into `cv_folds` stratified folds with zero RNG.
#'   When `groups` is provided, identical non-NA, non-empty group values are
#'   kept strictly within the same fold via greedy bin-packing ordered by
#'   descending group size and canonical label (permutation-invariant).
#' @keywords internal
#' @noRd
assign_grouped_folds <- function(skeleton, cv_folds, groups = NULL) {
  skel_norm <- normalize_skeleton_labels(skeleton)
  n <- length(skel_norm)
  k <- as.integer(cv_folds)
  fold_id <- integer(n)
  if (n == 0L) {
    return(fold_id)
  }

  skel_levels <- sort(unique(skel_norm), method = "radix")
  if (is.null(groups)) {
    fold_sizes <- integer(k)
    for (s in skel_levels) {
      idx <- which(skel_norm == s)
      for (j in seq_along(idx)) {
        f <- which.min(fold_sizes)
        fold_id[idx[j]] <- f
        fold_sizes[f] <- fold_sizes[f] + 1L
      }
    }
    return(fold_id)
  }

  g_chr <- trimws(as.character(groups))
  g_na <- is.na(g_chr) | !nzchar(g_chr)
  g_key <- paste0("G:", g_chr)
  if (any(g_na)) {
    g_key[g_na] <- sprintf("S:%d", which(g_na))
  }

  grp_idx <- split(seq_len(n), g_key)
  grp_names <- names(grp_idx)
  grp_sizes <- lengths(grp_idx)
  grp_primary_skel <- vapply(
    grp_idx,
    function(ii) {
      tab <- table(skel_norm[ii])
      sort(names(tab)[tab == max(tab)], method = "radix")[1L]
    },
    character(1L),
    USE.NAMES = FALSE
  )
  ord <- order(-grp_sizes, grp_primary_skel, grp_names, method = "radix")
  grp_idx <- grp_idx[ord]
  grp_primary_skel <- grp_primary_skel[ord]

  fold_total <- integer(k)
  fold_skel <- matrix(
    0L,
    nrow = length(skel_levels),
    ncol = k,
    dimnames = list(skel_levels, NULL)
  )
  for (g_i in seq_along(grp_idx)) {
    ii <- grp_idx[[g_i]]
    ps <- grp_primary_skel[g_i]
    f <- order(fold_skel[ps, ], fold_total, seq_len(k))[1L]
    fold_id[ii] <- f
    fold_total[f] <- fold_total[f] + length(ii)
    for (sv in skel_norm[ii]) {
      fold_skel[sv, f] <- fold_skel[sv, f] + 1L
    }
  }
  fold_id
}

#' @title Compute pooled out-of-fold MCC for discovered skeleton queries
#' @keywords internal
#' @noRd
compute_cv_mcc <- function(
  mia_spectra,
  target_skeletons,
  cv_folds,
  cv_group,
  dalton,
  decimals,
  intensity_min,
  ions_max,
  n_skel_min,
  n_spec_min,
  ppm,
  mcc_min,
  precision_min,
  recall_min,
  zero_val,
  mrmr_redundancy_weight
) {
  n_t <- length(target_skeletons)
  if (n_t == 0L) {
    return(numeric(0))
  }

  qd_full <- prepare_query_data(mia_spectra, intensity_min = intensity_min)
  valid_ps_full <- is.finite(qd_full$precursor_mz) & (lengths(qd_full$mz) > 0L)
  groups_vec <- if (is.null(cv_group)) {
    NULL
  } else {
    Spectra::spectraData(mia_spectra)[[cv_group]]
  }
  folds <- assign_grouped_folds(qd_full$skeleton, cv_folds, groups = groups_vec)
  n_skel_min_train <- cv_train_n_skel_min(n_skel_min, as.integer(cv_folds))

  oof_tp <- numeric(n_t)
  oof_fp <- numeric(n_t)
  oof_n_pos <- numeric(n_t)
  oof_n_test <- numeric(n_t)

  for (f in seq_len(as.integer(cv_folds))) {
    test_idx <- which(folds == f)
    train_idx <- which(folds != f)
    if (length(test_idx) == 0L || length(train_idx) == 0L) {
      next
    }

    fold_q <- discover_skeleton_queries(
      mia_spectra = mia_spectra[train_idx],
      dalton = dalton,
      decimals = decimals,
      intensity_min = intensity_min,
      ions_max = ions_max,
      n_skel_min = n_skel_min_train,
      n_spec_min = n_spec_min,
      ppm = ppm,
      mcc_min = mcc_min,
      precision_min = precision_min,
      recall_min = recall_min,
      zero_val = zero_val,
      mrmr_redundancy_weight = mrmr_redundancy_weight,
      on_stage = NULL
    )

    test_skel <- qd_full$skeleton[test_idx]
    n_test_f <- length(test_idx)
    oof_n_test <- oof_n_test + n_test_f
    for (j in seq_len(n_t)) {
      oof_n_pos[j] <- oof_n_pos[j] + sum(test_skel == target_skeletons[j])
    }

    match_pos <- match(target_skeletons, fold_q$skeleton)
    hit_targets <- which(!is.na(match_pos))
    if (length(hit_targets) == 0L) {
      next
    }

    ion_lists <- stats::setNames(
      strsplit(
        fold_q$combined_ions[match_pos[hit_targets]],
        " & ",
        fixed = TRUE
      ),
      target_skeletons[hit_targets]
    )
    fold_ions <- unique(unlist(ion_lists, use.names = FALSE))
    hits_f <- precompute_ion_hits(
      unique_ions = fold_ions,
      all_mz = qd_full$mz[test_idx],
      precursor_mz = qd_full$precursor_mz[test_idx],
      valid_prec_and_spec = valid_ps_full[test_idx],
      dalton = dalton,
      ppm = ppm
    )

    for (j in hit_targets) {
      s <- target_skeletons[j]
      pred <- Reduce(`&`, hits_f[ion_lists[[s]]])
      pos_mask <- test_skel == s
      oof_tp[j] <- oof_tp[j] + sum(pred[pos_mask])
      oof_fp[j] <- oof_fp[j] + sum(pred[!pos_mask])
    }
  }

  round(calc_mcc_vec(oof_tp, oof_fp, oof_n_pos, oof_n_test), decimals)
}

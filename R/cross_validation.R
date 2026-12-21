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

#' @title Structure group key from a standard InChI (formula, c and h layers)
#' @keywords internal
#' @noRd
inchi_skeleton_key <- function(inchi) {
  vapply(
    inchi,
    function(x) {
      if (is.na(x) || !startsWith(x, "InChI=")) {
        return(NA_character_)
      }
      layers <- strsplit(sub("^InChI=1S?/", "", x), "/", fixed = TRUE)[[1L]]
      main <- c(layers[[1L]], layers[-1L][grepl("^[ch]", layers[-1L])])
      paste(main, collapse = "/")
    },
    character(1L),
    USE.NAMES = FALSE
  )
}

#' @title Group spectra by chemical structure for leakage-free resampling
#' @description Uses the InChIKey first block, else the InChI main layers
#'   (formula, connectivity, hydrogens; stereo ignored), else the SMILES
#'   string. Spectra without structure form singleton groups.
#' @return Integer group ids, one per spectrum.
#' @keywords internal
#' @noRd
structure_groups <- function(spectra_obj) {
  key <- substr(
    spectra_char_var(spectra_obj, c("INCHIKEY", "inchikey", "InChIKey")),
    1L,
    14L
  )
  inchi <- inchi_skeleton_key(
    spectra_char_var(spectra_obj, c("INCHI", "inchi", "InChI"))
  )
  smiles <- spectra_char_var(spectra_obj, c("SMILES", "smiles"))
  miss <- is.na(key) | !nzchar(key)
  key[miss] <- ifelse(is.na(inchi[miss]), NA, paste0("I:", inchi[miss]))
  miss <- is.na(key)
  key[miss] <- ifelse(
    is.na(smiles[miss]) | !nzchar(smiles[miss]),
    NA,
    paste0("S:", smiles[miss])
  )
  miss <- is.na(key)
  key[miss] <- sprintf("#%d", which(miss))
  match(key, unique(key))
}

#' @title Number of training spectra a class needs inside one CV fold
#' @description Scales `n_skel_min` by the training share `(k - 1) / k`, so a
#'   class that qualifies on the full library still qualifies on most
#'   training folds (at least 2 spectra).
#' @keywords internal
#' @noRd
cv_train_n_skel_min <- function(n_skel_min, k) {
  as.integer(max(2L, floor(n_skel_min * (k - 1L) / k)))
}

#' @title Effective number of cross-validation folds
#' @keywords internal
#' @noRd
cv_fold_count <- function(p) {
  as.integer(p$cv_folds %||% p$control$cv_folds)
}

#' @title Grouping vector for cross-validation folds
#' @description The `cv_group` column when given; otherwise, under
#'   `validate = TRUE`, inferred structure groups (unless
#'   `control$cv_grouping = "spectrum"`); otherwise `NULL` (no grouping).
#' @keywords internal
#' @noRd
cv_groups <- function(lib, fit, p) {
  if (!is.null(p$cv_group)) {
    return(Spectra::spectraData(lib)[[p$cv_group]])
  }
  if (!isTRUE(p$validate) || identical(p$control$cv_grouping, "spectrum")) {
    return(NULL)
  }
  fit$groups
}

#' @title Resampling groups (permutation, bootstrap) from CV groups
#' @description Missing or empty group values become singletons; `NULL`
#'   groups mean one group per spectrum.
#' @keywords internal
#' @noRd
resampling_groups <- function(groups, n) {
  if (is.null(groups)) {
    return(seq_len(n))
  }
  g <- trimws(as.character(groups))
  miss <- is.na(g) | !nzchar(g)
  g <- paste0("G:", g)
  g[miss] <- sprintf("S:%d", which(miss))
  match(g, unique(g))
}

#' @title Check cross-validation settings against the loaded library
#' @keywords internal
#' @noRd
check_cv_settings <- function(lib, p) {
  cv_folds <- p$cv_folds
  cv_group <- p$cv_group
  validate <- isTRUE(p$validate)
  if (
    !is.null(cv_group) &&
      (!is.null(cv_folds) || validate) &&
      !(cv_group %in% Spectra::spectraVariables(lib))
  ) {
    abort_input(sprintf(
      "`cv_group` column '%s' not found in `spectra` metadata.",
      cv_group
    ))
  }
  if (validate || !is.null(cv_folds)) {
    effective_folds <- cv_fold_count(p)
    if (length(lib) > 0L && length(lib) < effective_folds) {
      abort_input("`cv_folds` cannot exceed the number of MS2 spectra.")
    }
  }
  invisible(TRUE)
}

#' @title Subset plain query data by index
#' @keywords internal
#' @noRd
subset_query_data <- function(qd, idx) {
  list(
    mz = qd$mz[idx],
    precursor_mz = qd$precursor_mz[idx],
    skeleton = qd$skeleton[idx]
  )
}

#' @title Grouped stratified cross-validation of the whole pipeline
#' @description Refits discovery, scoring and rule learning on each training
#'   split (with `n_skel_min` scaled by `(k - 1) / k`, at least 2) and scores
#'   each class rule on the held-out split. Folds come from
#'   `assign_grouped_folds()`; background spectra are dealt to folds
#'   round-robin, so cross-validation uses no random numbers.
#' @return `data.frame` with `skeleton`, `cv_mcc`, `cv_mcc_sd`,
#'   `cv_precision`, `cv_recall`.
#' @keywords internal
#' @noRd
cross_validate_rules <- function(lib, bg, fit, p, groups) {
  classes <- fit$rules$skeleton
  if (length(classes) == 0L) {
    return(data.frame(
      skeleton = character(0),
      cv_mcc = numeric(0),
      cv_mcc_sd = numeric(0),
      cv_precision = numeric(0),
      cv_recall = numeric(0),
      stringsAsFactors = FALSE,
      row.names = NULL
    ))
  }
  k <- cv_fold_count(p)
  n_lib <- length(lib)
  lib_labels <- fit$qd$skeleton[seq_len(n_lib)]
  folds <- assign_grouped_folds(lib_labels, k, groups = groups)
  n_bg <- if (is.null(bg)) 0L else length(bg$mz)
  bg_folds <- rep_len(seq_len(k), n_bg)
  p_train <- p
  p_train$verbose <- FALSE
  p_train$n_skel_min <- cv_train_n_skel_min(p$n_skel_min, k)

  pooled <- matrix(
    0,
    nrow = length(classes),
    ncol = 4L,
    dimnames = list(classes, c("tp", "fp", "fn", "tn"))
  )
  fold_mcc <- matrix(NA_real_, nrow = length(classes), ncol = k)
  for (f in seq_len(k)) {
    train <- which(folds != f)
    test <- which(folds == f)
    if (length(train) == 0L || length(test) == 0L) {
      next
    }
    bg_train <- if (n_bg > 0L) {
      list(
        mz = bg$mz[bg_folds != f],
        precursor_mz = bg$precursor_mz[bg_folds != f]
      )
    } else {
      NULL
    }
    test_qd <- subset_query_data(
      fit$qd,
      c(test, n_lib + which(bg_folds == f))
    )
    fit_f <- fit_queries(lib[train], bg_train, p_train)
    match_pos <- match(classes, fit_f$rules$skeleton)
    active_rows <- match_pos[!is.na(match_pos)]
    all_ions <- unique(unlist(
      fit_f$rules$clauses[active_rows],
      use.names = FALSE
    ))
    test_hits <- precompute_ion_hits(
      unique_ions = all_ions,
      all_mz = test_qd$mz,
      precursor_mz = test_qd$precursor_mz,
      valid_prec_and_spec = is.finite(test_qd$precursor_mz) &
        lengths(test_qd$mz) > 0L,
      dalton = p$dalton,
      ppm = p$ppm
    )
    for (ci in seq_along(classes)) {
      s <- classes[[ci]]
      r <- match_pos[[ci]]
      h <- if (is.na(r)) {
        logical(length(test_qd$mz))
      } else {
        rule_hits(
          fit_f$rules$clauses[[r]],
          c(fit_f$rules$prec_lo[[r]], fit_f$rules$prec_hi[[r]]),
          test_qd,
          p$dalton,
          p$ppm,
          hits = test_hits
        )
      }
      pos <- test_qd$skeleton == s
      cnt <- c(sum(h & pos), sum(h & !pos), sum(!h & pos), sum(!h & !pos))
      pooled[ci, ] <- pooled[ci, ] + cnt
      if (any(pos)) {
        fold_mcc[ci, f] <- calc_mcc_vec(
          cnt[[1L]],
          cnt[[2L]],
          sum(pos),
          length(pos)
        )
      }
    }
  }
  n_pos <- pooled[, "tp"] + pooled[, "fn"]
  data.frame(
    skeleton = classes,
    cv_mcc = round(
      calc_mcc_vec(pooled[, "tp"], pooled[, "fp"], n_pos, rowSums(pooled)),
      p$decimals
    ),
    cv_mcc_sd = round(
      apply(fold_mcc, 1L, function(x) {
        x <- x[!is.na(x)]
        if (length(x) > 1L) stats::sd(x) else NA_real_
      }),
      p$decimals
    ),
    cv_precision = round(
      safe_ratio(pooled[, "tp"], pooled[, "tp"] + pooled[, "fp"]),
      p$decimals
    ),
    cv_recall = round(safe_ratio(pooled[, "tp"], n_pos), p$decimals),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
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
  if (length(target_skeletons) == 0L) {
    return(numeric(0))
  }
  p <- list(
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    intensity_min = intensity_min,
    ions_max = ions_max,
    n_skel_min = n_skel_min,
    n_spec_min = n_spec_min,
    mcc_min = mcc_min,
    precision_min = precision_min,
    recall_min = recall_min,
    zero_val = zero_val,
    mrmr_redundancy_weight = mrmr_redundancy_weight,
    verbose = FALSE,
    cv_folds = cv_folds,
    cv_group = cv_group,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = FALSE,
    report = "basic",
    validate = FALSE,
    has_background = FALSE,
    control = stq_control()
  )
  fit <- list(
    rules = data.frame(
      skeleton = target_skeletons,
      stringsAsFactors = FALSE
    ),
    qd = prepare_query_data(mia_spectra, intensity_min = intensity_min)
  )
  groups_vec <- if (is.null(cv_group)) {
    NULL
  } else {
    Spectra::spectraData(mia_spectra)[[cv_group]]
  }
  cross_validate_rules(mia_spectra, NULL, fit, p, groups_vec)$cv_mcc
}

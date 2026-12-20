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

#' @title Whether rule options are the package defaults
#' @keywords internal
#' @noRd
uses_default_rules <- function(p) {
  identical(p$feature_mode, "mz") &&
    identical(p$search, "mrmr") &&
    p$max_clauses == 1L &&
    !isTRUE(p$precursor_range) &&
    !isTRUE(p$has_background)
}

#' @title Check cross-validation settings against the loaded library
#' @keywords internal
#' @noRd
check_cv_settings <- function(lib, cv_folds, cv_group, validate) {
  if (
    !is.null(cv_group) &&
      (!is.null(cv_folds) || isTRUE(validate)) &&
      !(cv_group %in% Spectra::spectraVariables(lib))
  ) {
    abort_input(sprintf(
      "`cv_group` column '%s' not found in `spectra` metadata.",
      cv_group
    ))
  }
  if (
    !is.null(cv_folds) &&
      length(lib) > 0L &&
      length(lib) < as.integer(cv_folds)
  ) {
    abort_input("`cv_folds` cannot exceed the number of MS2 spectra.")
  }
  invisible(TRUE)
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
  k <- cv_fold_count(p)
  classes <- fit$rules$skeleton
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
    for (ci in seq_along(classes)) {
      s <- classes[[ci]]
      r <- match(s, fit_f$rules$skeleton)
      h <- if (is.na(r)) {
        logical(length(test_qd$mz))
      } else {
        rule_hits(
          fit_f$rules$clauses[[r]],
          c(fit_f$rules$prec_lo[[r]], fit_f$rules$prec_hi[[r]]),
          test_qd,
          p$dalton,
          p$ppm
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

#' @title Permute labels between structure groups of equal size
#' @description Each group carries its most frequent label; labels are
#'   shuffled among groups of the same size, so class sizes are preserved and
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
      names(tab)[which.max(tab)]
    },
    character(1L)
  )
  grp_size <- tabulate(gi, length(grp_ids))
  new_label <- grp_label
  for (sz in unique(grp_size)) {
    idx <- which(grp_size == sz)
    if (length(idx) > 1L) {
      new_label[idx] <- grp_label[idx[sample.int(length(idx))]]
    }
  }
  new_label[gi]
}

#' @title Label-permutation null distribution of the best rule MCC per class
#' @description Reruns the full rule selection (`learn_rules()`) on the
#'   label-free candidate hit vectors after group-level label permutation.
#'   Discovery is label-free and is not repeated.
#' @return `data.frame` with `skeleton`, `perm_p`, `perm_q`.
#' @keywords internal
#' @noRd
permutation_test_rules <- function(fit, p, groups) {
  classes <- fit$rules$skeleton
  obs <- fit$rules$mcc
  labels <- fit$qd$skeleton
  n_lib <- length(groups)
  lib_idx <- seq_len(n_lib)
  exceed <- numeric(length(classes))
  n_perm <- as.integer(p$control$n_perm)
  for (b in seq_len(n_perm)) {
    perm <- labels
    perm[lib_idx] <- permute_group_labels(labels[lib_idx], groups)
    null_rules <- learn_rules(fit$hits, perm, fit$qd$precursor_mz, p)
    null_mcc <- null_rules$mcc[match(classes, null_rules$skeleton)]
    null_mcc[is.na(null_mcc)] <- 0
    exceed <- exceed + (null_mcc >= obs - 1e-12)
  }
  perm_p <- (1 + exceed) / (n_perm + 1)
  data.frame(
    skeleton = classes,
    perm_p = perm_p,
    perm_q = stats::p.adjust(perm_p, method = "BH"),
    stringsAsFactors = FALSE
  )
}

#' @title Group bootstrap percentile intervals of the selected rule MCC
#' @keywords internal
#' @noRd
bootstrap_rules <- function(fit, p, groups) {
  rules <- fit$rules
  labels <- fit$qd$skeleton
  n_lib <- length(groups)
  n_all <- length(labels)
  # Background spectra resample as singleton groups
  all_groups <- c(groups, max(groups) + seq_len(n_all - n_lib))
  grp_rows <- split(seq_len(n_all), all_groups)
  hits <- lapply(seq_len(nrow(rules)), function(i) {
    rule_hits(
      rules$clauses[[i]],
      c(rules$prec_lo[[i]], rules$prec_hi[[i]]),
      fit$qd,
      p$dalton,
      p$ppm
    )
  })
  n_boot <- as.integer(p$control$n_boot)
  boot <- matrix(NA_real_, nrow = nrow(rules), ncol = n_boot)
  for (b in seq_len(n_boot)) {
    rows <- unlist(
      grp_rows[sample.int(length(grp_rows), replace = TRUE)],
      use.names = FALSE
    )
    lab_b <- labels[rows]
    for (i in seq_len(nrow(rules))) {
      pos <- lab_b == rules$skeleton[[i]]
      h <- hits[[i]][rows]
      boot[i, b] <- calc_mcc_vec(
        sum(h & pos),
        sum(h & !pos),
        sum(pos),
        length(rows)
      )
    }
  }
  ci <- apply(boot, 1L, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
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
  rs_groups <- resampling_groups(groups, length(lib))
  with_seed(p$control$seed, {
    perm <- permutation_test_rules(fit, p, rs_groups)
    boot <- bootstrap_rules(fit, p, rs_groups)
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

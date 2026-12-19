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

#' @title Assign structure groups to stratified cross-validation folds
#' @description Each group takes its most frequent label; within each label,
#'   groups are shuffled and dealt round-robin starting from the currently
#'   smallest fold, so every class is spread across folds and no structure is
#'   split.
#' @return Integer fold id per spectrum.
#' @keywords internal
#' @noRd
assign_group_folds <- function(groups, labels, k) {
  grp_ids <- unique(groups)
  grp_label <- vapply(
    grp_ids,
    function(g) {
      tab <- table(labels[groups == g])
      names(tab)[which.max(tab)]
    },
    character(1L)
  )
  grp_size <- tabulate(match(groups, grp_ids), length(grp_ids))
  fold_of_group <- integer(length(grp_ids))
  fold_load <- numeric(k)
  for (lab in sort(unique(grp_label), method = "radix")) {
    idx <- which(grp_label == lab)
    idx <- idx[sample.int(length(idx))]
    start <- order(fold_load, sample.int(k))[1L]
    folds <- ((start - 1L + seq_along(idx) - 1L) %% k) + 1L
    fold_of_group[idx] <- folds
    fold_load <- fold_load + tabulate(rep(folds, grp_size[idx]), k)
  }
  fold_of_group[match(groups, grp_ids)]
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
#'   each class rule on the held-out split. Background spectra are split into
#'   folds at random.
#' @return `data.frame` with `skeleton`, `cv_mcc`, `cv_mcc_sd`,
#'   `cv_precision`, `cv_recall`.
#' @keywords internal
#' @noRd
cross_validate_rules <- function(lib, bg, fit, p, groups) {
  k <- as.integer(p$control$cv_folds)
  classes <- fit$rules$skeleton
  n_lib <- length(lib)
  lib_labels <- fit$qd$skeleton[seq_len(n_lib)]
  folds <- assign_group_folds(groups, lib_labels, k)
  n_bg <- if (is.null(bg)) 0L else length(bg$mz)
  bg_folds <- if (n_bg > 0L) sample(rep_len(seq_len(k), n_bg)) else integer(0)
  p_train <- p
  p_train$verbose <- FALSE
  p_train$n_skel_min <- max(2L, floor(p$n_skel_min * (k - 1L) / k))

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
  groups <- if (identical(p$control$cv_grouping, "spectrum")) {
    seq_along(lib)
  } else {
    fit$groups
  }
  with_seed(p$control$seed, {
    cv <- cross_validate_rules(lib, bg, fit, p, groups)
    perm <- permutation_test_rules(fit, p, groups)
    boot <- bootstrap_rules(fit, p, groups)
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

make_planted_df <- function(n_per = 8L, seed = 11L, planted = TRUE) {
  set.seed(seed)
  classes <- rep(c("A", "B", "C"), each = n_per)
  noise_pool <- seq(60.05, 290.05, by = 10)
  mz <- lapply(classes, function(cl) {
    noise <- sample(noise_pool, 6L)
    marker <- if (!planted) {
      sample(c(150.123, 250.234, 175.345), 1L)
    } else if (cl == "A") {
      150.123
    } else if (cl == "B") {
      250.234
    } else {
      175.345
    }
    sort(c(noise, marker))
  })
  df <- make_spectra_df(
    skeleton = classes,
    mz = mz,
    intensity = lapply(mz, function(x) seq(10, 100, length.out = length(x))),
    precursorMz = rep(400, length(classes)),
    INCHI = sprintf("InChI=1S/C10H12N2/c1-%d/h1H/t%d", seq_along(classes), 1L)
  )
  df
}

testthat::test_that("with_seed restores the caller RNG state", {
  set.seed(99L)
  before <- .Random.seed
  x <- with_seed(1L, stats::runif(1L))
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_identical(x, with_seed(1L, stats::runif(1L)))
  rm(".Random.seed", envir = globalenv())
  with_seed(1L, stats::runif(1L))
  testthat::expect_false(exists(".Random.seed", envir = globalenv()))
  with_seed(1L, NULL)
  testthat::expect_false(exists(".Random.seed", envir = globalenv()))
  set.seed(NULL)
})

testthat::test_that("structure keys ignore stereochemistry and fall back", {
  keys <- inchi_skeleton_key(c(
    "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/t1-/m0/s1",
    "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3/t1+/m1/s1",
    NA,
    "C2H6O",
    "  InChI=1S/CH4/h1H4  ",
    "InChI=bad",
    "InChI=1S/",
    "InChI=1S//c1"
  ))
  testthat::expect_identical(keys[[1L]], keys[[2L]])
  testthat::expect_identical(keys[[1L]], "C2H6O/c1-2-3/h3H,2H2,1H3")
  testthat::expect_identical(keys[[5L]], "CH4/h1H4")
  testthat::expect_true(all(is.na(keys[c(3:4, 6:8)])))

  df <- make_two_class_df()
  df$INCHIKEY <- c("AAAAAAAAAAAAAA-XX", "AAAAAAAAAAAAAA-YY", NA, NA)
  df$INCHI <- c(NA, NA, "InChI=1S/CH4/h1H4", NA)
  df$SMILES <- c(NA, NA, NA, "C")
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(df)),
    c(1L, 1L, 2L, 3L)
  )
  bare <- make_two_class_df()
  testthat::expect_identical(structure_groups(Spectra::Spectra(bare)), 1:4)
  bare$SMILES <- c("C", "C", "", NA)
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(bare)),
    c(1L, 1L, 2L, 3L)
  )
})

testthat::test_that("structure groups link every shared identifier", {
  inchi <- c("InChI=1S/CH4/h1H4", "InChI=1S/H2O/h1H2")
  df <- make_two_class_df()
  df$INCHIKEY <- c("AAAAAAAAAAAAAA-XX", NA, "N/A", "N/A")
  df$INCHI <- inchi[c(1L, 1L, 2L, NA)]
  df$SMILES <- c("N/A", "C", "O", "C")
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(df)),
    c(1L, 1L, 2L, 1L)
  )
  df$INCHI <- "N/A"
  df$SMILES <- "N/A"
  testthat::expect_identical(structure_groups(Spectra::Spectra(df)), 1:4)
})

testthat::test_that("validation folds keep structures together", {
  labels <- rep(c("A", "B"), c(12L, 9L))
  groups <- c(rep(1:6, each = 2L), 7:15)
  folds <- assign_grouped_folds(labels, 3L, groups = groups)
  for (g in unique(groups)) {
    testthat::expect_length(unique(folds[groups == g]), 1L)
  }
  testthat::expect_identical(sort(unique(folds)), 1:3)
  testthat::expect_true(all(table(folds[labels == "B"]) == 3L))
})

testthat::test_that("cv helpers resolve folds, groups and thresholds", {
  testthat::expect_identical(cv_train_n_skel_min(5L, 5L), 4L)
  testthat::expect_identical(cv_train_n_skel_min(2L, 5L), 2L)
  testthat::expect_identical(
    cv_fold_count(list(control = list(cv_folds = 4L))),
    4L
  )
  testthat::expect_identical(
    cv_fold_count(list(cv_folds = 3L, control = list(cv_folds = 4L))),
    3L
  )
  testthat::expect_identical(
    resampling_groups(c("x", NA, "x", "", "y")),
    c(1L, 2L, 1L, 3L, 4L)
  )
  sp <- Spectra::Spectra(make_two_class_df(GRP = c("g", "g", "h", NA)))
  fit <- list(groups = c(1L, 1L, 2L, 3L))
  testthat::expect_identical(
    cv_groups(sp, fit, list(cv_group = "GRP")),
    c("g", "g", "h", NA)
  )
  testthat::expect_null(cv_groups(
    sp,
    fit,
    list(control = list(cv_grouping = "spectrum"))
  ))
  testthat::expect_identical(
    cv_groups(sp, fit, list(cv_folds = 2L, control = stq_control())),
    fit$groups
  )
  tab <- data.frame(skeleton = "A")
  testthat::expect_identical(
    add_cv_column(tab, list(cv_folds = 2L), NULL)$cv_mcc,
    0
  )
  testthat::expect_null(
    add_cv_column(tab, list(cv_folds = 2L, validate = TRUE), 1)$cv_mcc
  )
})

testthat::test_that("plain cv_folds and validate agree on default rules", {
  df <- make_planted_df()
  df$GRP <- rep(sprintf("g%02d", 1:12), each = 2L)
  args <- list(
    spectra = df,
    export = NULL,
    n_skel_min = 5L,
    n_spec_min = 2L,
    ppm = 0,
    cv_folds = 4L,
    cv_group = "GRP"
  )
  plain <- do.call(spectra_to_queries, args)
  full <- do.call(
    spectra_to_queries,
    c(args, list(validate = TRUE, control = list(n_perm = 1L, n_boot = 1L)))
  )
  testthat::expect_identical(colnames(plain)[5L], "cv_mcc")
  testthat::expect_identical(
    plain$cv_mcc,
    full$cv_mcc[match(plain$skeleton, full$skeleton)]
  )
  ext <- do.call(
    spectra_to_queries,
    utils::modifyList(args, list(precursor_range = TRUE))
  )
  testthat::expect_identical(ext$cv_mcc, plain$cv_mcc)
  testthat::expect_error(
    do.call(
      spectra_to_queries,
      utils::modifyList(
        args,
        list(cv_folds = NULL, validate = TRUE, cv_group = "NOPE")
      )
    ),
    class = "stq_input_error"
  )
})

testthat::test_that("group label permutation preserves group coherence", {
  labels <- c("A", "A", "B", "C", "C", "D")
  groups <- c(1L, 1L, 2L, 3L, 4L, 5L)
  moved <- FALSE
  for (s in 1:20) {
    set.seed(s)
    perm <- permute_group_labels(labels, groups)
    testthat::expect_identical(perm[[1L]], perm[[2L]])
    testthat::expect_true(all(perm %in% c("A", "B", "C", "D")))
    if (!identical(perm[1:2], c("A", "A"))) {
      moved <- TRUE
    }
  }
  testthat::expect_true(moved)
  # Majority tie-break is deterministic (radix sort): "A" beats "B"
  tie_labels <- c("B", "A", "C", "C")
  tie_groups <- c(1L, 1L, 2L, 2L)
  set.seed(1L)
  tie_perm <- permute_group_labels(tie_labels, tie_groups)
  testthat::expect_setequal(unique(tie_perm), c("A", "C"))
  # Each group carries its own label, whatever the other groups hold
  set.seed(1L)
  own <- permute_group_labels(c("A", "B", rep("C", 5L)), c(1L, 2L, rep(3L, 5L)))
  testthat::expect_identical(sort(own[1:3]), c("A", "B", "C"))
})

testthat::test_that("replicates of one structure are no evidence", {
  # Class A is one structure measured five times: under permutation it reaches
  # `n_skel_min` only when it falls on that structure again
  mz <- c(
    rep(list(c(150.123, 300.5)), 5L),
    lapply(seq(200.05, by = 1, length.out = 20L), c, 300.5)
  )
  df <- make_spectra_df(
    skeleton = rep(c("A", "B"), c(5L, 20L)),
    mz = mz,
    precursorMz = rep(400, 25L),
    INCHI = sprintf("InChI=1S/C%dH4/h1H4", c(rep(1L, 5L), 2:21))
  )
  run <- function(cv_grouping) {
    spectra_to_queries(
      df,
      export = NULL,
      n_spec_min = 2L,
      ppm = 0,
      validate = TRUE,
      control = list(n_perm = 39L, n_boot = 2L, cv_grouping = cv_grouping)
    )
  }
  res <- run("structure")
  testthat::expect_identical(res$mcc[res$skeleton == "A"], 1)
  testthat::expect_identical(res$perm_p[res$skeleton == "A"], 1)
  # `cv_grouping` sets the folds, not the permuted or resampled units
  by_spectrum <- run("spectrum")
  cols <- c("skeleton", "perm_p", "mcc_ci_lo", "mcc_ci_hi")
  testthat::expect_identical(by_spectrum[cols], res[cols])
})

testthat::test_that("background replicates share a cross-validation fold", {
  # Both markers separate A from B; only the held-out background structure
  # shows that the first one is unspecific
  df <- make_spectra_df(
    skeleton = rep(c("A", "B"), each = 6L),
    mz = rep(list(c(150.123, 170.321, 300.5), c(250.234, 300.5)), each = 6L),
    precursorMz = rep(400, 12L)
  )
  bg <- make_spectra_df(
    skeleton = rep(NA_character_, 2L),
    mz = rep(list(c(150.123, 90)), 2L),
    precursorMz = rep(400, 2L),
    SMILES = rep("CCO", 2L)
  )
  res <- spectra_to_queries(
    df,
    export = NULL,
    n_spec_min = 2L,
    ppm = 0,
    background = bg,
    report = "full",
    cv_folds = 2L
  )
  testthat::expect_identical(res$cv_bg_fpr[res$skeleton == "A"], 1)
})

testthat::test_that("planted markers are significant and generalize", {
  df <- make_planted_df()
  res <- spectra_to_queries(
    spectra = df,
    export = NULL,
    n_skel_min = 5L,
    n_spec_min = 2L,
    ppm = 0,
    validate = TRUE,
    control = list(n_perm = 19L, n_boot = 20L, cv_folds = 4L)
  )
  testthat::expect_identical(sort(res$skeleton), c("A", "B", "C"))
  testthat::expect_true(all(res$mcc == 1))
  testthat::expect_true(all(res$cv_mcc == 1))
  testthat::expect_true(all(res$perm_p <= 0.05))
  testthat::expect_true(all(res$n_structures == 8L))
  testthat::expect_true(all(res$mcc_ci_lo == 1))
  testthat::expect_identical(
    colnames(res),
    c(
      "skeleton",
      "mcc",
      "combined_ions",
      "massql",
      "n_pos",
      "n_structures",
      "tp",
      "fp",
      "fn",
      "tn",
      "precision",
      "recall",
      "cv_mcc",
      "cv_mcc_sd",
      "cv_precision",
      "cv_recall",
      "perm_p",
      "perm_q",
      "mcc_ci_lo",
      "mcc_ci_hi"
    )
  )
})

testthat::test_that("random labels are not significant and do not generalize", {
  df <- make_planted_df(planted = FALSE, seed = 2L)
  res <- spectra_to_queries(
    spectra = df,
    export = NULL,
    n_skel_min = 5L,
    n_spec_min = 2L,
    ppm = 0,
    validate = TRUE,
    control = list(n_perm = 19L, n_boot = 20L, cv_folds = 4L)
  )
  testthat::expect_true(all(res$cv_mcc <= res$mcc))
  testthat::expect_true(mean(res$perm_p) > 0.1)
  testthat::expect_true(mean(res$cv_mcc) < 0.5)
})

testthat::test_that("validation is reproducible and leaves the RNG untouched", {
  df <- make_planted_df(planted = FALSE, seed = 4L)
  run <- function() {
    spectra_to_queries(
      spectra = df,
      export = NULL,
      n_skel_min = 5L,
      n_spec_min = 2L,
      ppm = 0,
      validate = TRUE,
      control = list(n_perm = 5L, n_boot = 5L, cv_folds = 3L, seed = 8L)
    )
  }
  set.seed(1L)
  before <- .Random.seed
  r1 <- run()
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_identical(r1, run())
})

testthat::test_that("validation on MIADB keeps cv below in-sample MCC", {
  res <- spectra_to_queries(
    spectra = make_miadb_subset(),
    export = NULL,
    ions_max = 4L,
    validate = TRUE,
    control = list(n_perm = 3L, n_boot = 5L, cv_folds = 3L)
  )
  testthat::expect_true(all(res$cv_mcc <= res$mcc + 1e-12))
  testthat::expect_true(all(res$perm_p > 0 & res$perm_p <= 1))
  testthat::expect_true(all(res$perm_q >= res$perm_p - 1e-12))
  testthat::expect_true(all(res$mcc_ci_lo <= res$mcc_ci_hi))
  testthat::expect_true(all(res$tp + res$fn == res$n_pos))
  testthat::expect_equal(
    res$mcc,
    round(
      calc_mcc_vec(
        res$tp,
        res$fp,
        res$n_pos,
        res$tp[1] + res$fp[1] + res$fn[1] + res$tn[1]
      ),
      4L
    )
  )
  spectrum_cv <- spectra_to_queries(
    spectra = make_miadb_subset(),
    export = NULL,
    ions_max = 4L,
    validate = TRUE,
    control = list(
      n_perm = 1L,
      n_boot = 2L,
      cv_folds = 3L,
      cv_grouping = "spectrum"
    )
  )
  testthat::expect_identical(spectrum_cv$skeleton, res$skeleton)
})

testthat::test_that("cross-validation handles absent rules and background", {
  df <- make_planted_df(n_per = 5L)
  bg <- make_spectra_df(
    skeleton = rep(NA_character_, 4L),
    mz = list(c(150.123, 99), c(250.234), c(10, 20), c(175.345, 30)),
    precursorMz = rep(400, 4L)
  )
  bg$SKELETON <- NULL
  args <- list(
    spectra = df,
    export = NULL,
    n_skel_min = 5L,
    n_spec_min = 2L,
    ppm = 0,
    background = bg,
    report = "full",
    control = list(n_perm = 2L, n_boot = 3L, cv_folds = 5L, prevalence = 0.1)
  )
  res <- do.call(spectra_to_queries, c(args, list(validate = TRUE)))
  testthat::expect_true(all(res$bg_n == 4L))
  testthat::expect_true(all(res$bg_fp == 1L))
  testthat::expect_equal(res$bg_fpr, rep(0.25, 3L))
  # The FDR uses held-out recall and the held-out background false-positive
  # rate (fp + 1) / (n + 1), so it is never 0
  fpr <- (res$cv_bg_fpr * 4 + 1) / 5
  testthat::expect_equal(
    res$fdr_at_prevalence,
    fpr * 0.9 / (fpr * 0.9 + res$cv_recall * 0.1)
  )
  testthat::expect_true(all(res$fdr_at_prevalence > 0))
  plain <- do.call(spectra_to_queries, c(args, list(cv_folds = 5L)))
  testthat::expect_identical(plain$fdr_at_prevalence, res$fdr_at_prevalence)
  in_sample <- do.call(spectra_to_queries, args)
  testthat::expect_true(all(is.na(in_sample$fdr_at_prevalence)))
  # With 5 folds and 5 spectra per class, each fold holds one positive and
  # training keeps 4 >= max(2, floor(5 * 4 / 5)) positives.
  testthat::expect_false(anyNA(res$cv_mcc))
})

testthat::test_that("cv_mcc_sd is the spread of the per-fold MCC", {
  # One A spectrum lacks the marker, so one fold scores 2 of 3 positives
  # (MCC 0.7071) and the other is perfect
  mz <- c(
    rep(list(c(150.123, 300.5)), 5L),
    list(300.5),
    rep(list(c(250.234, 300.5)), 6L)
  )
  df <- make_spectra_df(
    skeleton = rep(c("A", "B"), each = 6L),
    mz = mz,
    precursorMz = rep(400, 12L)
  )
  df$GRP <- paste0("g", seq_len(12L))
  res <- spectra_to_queries(
    df,
    export = NULL,
    n_skel_min = 6L,
    n_spec_min = 2L,
    ppm = 0,
    validate = TRUE,
    cv_folds = 2L,
    cv_group = "GRP",
    control = list(n_perm = 1L, n_boot = 2L)
  )
  a <- res[res$skeleton == "A", ]
  testthat::expect_equal(a$cv_mcc_sd, round(stats::sd(c(1, sqrt(0.5))), 4L))
  testthat::expect_equal(a$cv_recall, round(5 / 6, 4L))
  testthat::expect_identical(res$cv_mcc_sd[res$skeleton == "B"], 0)
})

testthat::test_that("cv reports zero hits when a fold learns no rule", {
  df <- make_planted_df(n_per = 5L)
  lib <- prepare_library_spectra(load_input_spectra(df))
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 3L,
    n_skel_min = 5L,
    n_spec_min = 2L,
    mcc_min = 0,
    precision_min = 0,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = FALSE,
    report = "full",
    validate = TRUE,
    has_background = FALSE,
    control = stq_control(list(cv_folds = 2L))
  )
  fit <- fit_queries(lib, NULL, p)
  p$n_skel_min <- 50L
  cv <- with_seed(1L, cross_validate_rules(lib, NULL, fit, p, seq_along(lib)))
  testthat::expect_true(all(cv$cv_mcc == 0))
  testthat::expect_true(all(cv$cv_recall == 0))
  testthat::expect_true(all(is.na(cv$cv_precision)))
})

testthat::test_that("validation_columns fills NA without validation", {
  out <- validation_columns(NULL, c("A", "B"))
  testthat::expect_identical(dim(out), c(2L, 8L))
  testthat::expect_true(all(is.na(out)))
  testthat::expect_identical(nrow(validation_columns(NULL, character(0))), 0L)
})

testthat::test_that("full reports cover formula, range, exhaustive and empty", {
  df <- make_formula_df()
  res <- spectra_to_queries(
    spectra = df,
    export = NULL,
    n_skel_min = 3L,
    n_spec_min = 2L,
    feature_mode = "formula",
    search = "exhaustive",
    precursor_range = TRUE,
    report = "full"
  )
  testthat::expect_true(
    all(
      c("combined_formulas", "prec_lo", "prec_hi", "search_complete") %in%
        colnames(res)
    )
  )
  testthat::expect_true(any(grepl("[C", res$combined_formulas, fixed = TRUE)))
  empty <- spectra_to_queries(
    spectra = df,
    export = NULL,
    n_skel_min = 3L,
    n_spec_min = 50L,
    feature_mode = "formula",
    report = "full",
    validate = TRUE
  )
  testthat::expect_identical(nrow(empty), 0L)
  testthat::expect_true("combined_formulas" %in% colnames(empty))
  testthat::expect_true("cv_mcc" %in% colnames(empty))
  no_ms2 <- spectra_to_queries(
    spectra = make_two_class_df(skeleton = c("", "", NA, NA)),
    export = NULL,
    report = "full"
  )
  testthat::expect_identical(nrow(no_ms2), 0L)
  testthat::expect_true("precision" %in% colnames(no_ms2))
})

testthat::test_that("verbose formula mode reports annotation coverage", {
  msgs <- testthat::capture_messages(
    spectra_to_queries(
      spectra = make_formula_df(),
      export = NULL,
      n_skel_min = 3L,
      n_spec_min = 2L,
      feature_mode = "formula",
      verbose = TRUE
    )
  )
  testthat::expect_true(any(grepl("Formula-annotated 4 of 6 spectra.", msgs)))
})

testthat::test_that("class_col, background inputs, and reserved labels", {
  df <- make_two_class_df()
  df$family <- df$SKELETON
  df$SKELETON <- NULL
  res <- spectra_to_queries(
    spectra = df,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L,
    class_col = "family"
  )
  testthat::expect_identical(sort(res$skeleton), c("A", "B"))
  testthat::expect_error(
    spectra_to_queries(spectra = df, export = NULL, class_col = "nope"),
    class = "stq_input_error"
  )
  reserved <- make_two_class_df(skeleton = rep(background_label(), 4L))
  testthat::expect_error(
    spectra_to_queries(spectra = reserved, export = NULL),
    class = "stq_input_error"
  )
  testthat::expect_error(
    as_spectra_input("does/not/exist.mgf"),
    class = "stq_file_not_found_error"
  )
  sp <- Spectra::Spectra(make_two_class_df())
  testthat::expect_identical(as_spectra_input(sp), sp)
  bg_df <- make_two_class_df()
  bg_df$precursorMz <- c(300, NA_real_, 320, Inf)
  bg_df$PRECURSOR_MZ <- as.character(rep(500, 4L))
  bg <- load_background_data(bg_df, intensity_min = 0)
  testthat::expect_identical(bg$precursor_mz, c(300, 500, 320, 500))
  testthat::expect_identical(length(bg$mz), 4L)
  testthat::expect_identical(
    combine_query_data(list(mz = 1), NULL),
    list(mz = 1)
  )
  mgf <- tempfile(fileext = ".mgf")
  on.exit(unlink(mgf), add = TRUE)
  writeLines(
    c(
      "BEGIN IONS",
      "PEPMASS=300",
      "MSLEVEL=2",
      "100 10",
      "150 100",
      "END IONS"
    ),
    mgf
  )
  bg_mgf <- load_background_data(mgf, intensity_min = 0)
  testthat::expect_identical(bg_mgf$mz, list(c(100, 150)))
})

testthat::test_that("extended arguments are validated", {
  err <- function(...) {
    testthat::expect_error(
      spectra_to_queries(export = NULL, ...),
      class = "stq_input_error"
    )
  }
  err(feature_mode = "x")
  err(feature_mode = c("mz", "formula", "x"))
  err(search = NA_character_)
  err(report = "everything")
  err(class_col = "")
  err(max_clauses = 0L)
  err(precursor_range = NA)
  err(validate = "yes")
  err(background = 1)
  err(control = 1)
  err(control = list(1))
  err(control = list(unknown = 1))
  err(control = list(cv_folds = 1L))
  err(control = list(cv_grouping = "x"))
  err(control = list(prevalence = 2))
  err(control = list(max_nodes = 1.5))
  testthat::expect_identical(stq_control()$n_perm, 99L)
  testthat::expect_identical(stq_control(list(n_perm = 5L))$n_perm, 5L)
  # Documented defaults
  testthat::expect_identical(
    stq_control(),
    list(
      cv_folds = 5L,
      n_perm = 99L,
      n_boot = 200L,
      seed = 1L,
      prevalence = 0.01,
      formula_ppm = 10,
      formula_dalton = 0.002,
      max_nodes = 1e5,
      precursor_margin = 0,
      cv_grouping = "structure"
    )
  )
  testthat::expect_identical(match_choice(c("a", "b"), "x", c("a", "b")), "a")
  testthat::expect_identical(match_choice("b", "x", c("a", "b")), "b")
})

testthat::test_that("report helpers compute ratios and FDR", {
  testthat::expect_identical(safe_ratio(c(1, 2), c(0, 4)), c(NA, 0.5))
  testthat::expect_equal(expected_fdr(0.1, 0.9, 0.5), 0.1 / 1.0)
  testthat::expect_identical(expected_fdr(0, 0, 0.5), NA_real_)
  p <- list(report = "full", feature_mode = "mz", search = "mrmr")
  testthat::expect_identical(nrow(format_report(NULL, p)), 0L)
  testthat::expect_identical(
    colnames(format_report(NULL, list(report = "basic"))),
    c("skeleton", "mcc", "combined_ions", "massql")
  )
})

testthat::test_that("validate checks control$cv_folds and empty CV", {
  df_small <- make_two_class_df()
  testthat::expect_error(
    spectra_to_queries(
      spectra = df_small,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L,
      validate = TRUE,
      control = list(cv_folds = 5L)
    ),
    class = "stq_input_error"
  )
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 3L,
    n_skel_min = 2L,
    n_spec_min = 2L,
    mcc_min = 0,
    precision_min = 0,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = FALSE,
    report = "full",
    validate = TRUE,
    has_background = FALSE,
    control = stq_control(list(cv_folds = 2L, n_boot = 5L))
  )
  empty_fit <- list(
    rules = empty_rule_table(),
    qd = list(mz = list(), precursor_mz = numeric(0), skeleton = character(0))
  )
  cv_empty <- cross_validate_rules(Spectra::Spectra(), NULL, empty_fit, p, NULL)
  testthat::expect_identical(nrow(cv_empty), 0L)
  testthat::expect_identical(
    colnames(cv_empty),
    c(
      "skeleton",
      "cv_mcc",
      "cv_mcc_sd",
      "cv_precision",
      "cv_recall",
      "cv_bg_fpr",
      "fdr_at_prevalence"
    )
  )
  # Bootstrap records NA on 0-positive/all-positive draws and returns NA CI
  # when all draws are degenerate
  deg_fit <- list(
    rules = data.frame(
      skeleton = "A",
      mcc = 0,
      combined_ions = "100_frag",
      massql = "",
      prec_lo = NA_real_,
      prec_hi = NA_real_,
      stringsAsFactors = FALSE
    ),
    qd = list(
      mz = list(c(100), c(100)),
      precursor_mz = c(300, 300),
      skeleton = c("A", "A")
    ),
    hits = list("100_frag" = c(TRUE, TRUE))
  )
  deg_fit$rules$clauses <- list("100_frag")
  boot_deg <- with_seed(1L, bootstrap_rules(deg_fit, p, c(1L, 2L)))
  testthat::expect_true(is.na(boot_deg$mcc_ci_lo))
  testthat::expect_true(is.na(boot_deg$mcc_ci_hi))
  # Non-degenerate bootstrap using precomputed hits
  mixed_fit <- list(
    rules = deg_fit$rules,
    qd = list(
      mz = list(c(100), c(200), c(100), c(200)),
      precursor_mz = rep(300, 4L),
      skeleton = c("A", "B", "A", "B")
    ),
    hits = list("100_frag" = c(TRUE, FALSE, TRUE, FALSE))
  )
  p$control$n_boot <- 20L
  boot_mix <- with_seed(3L, bootstrap_rules(mixed_fit, p, 1:4))
  testthat::expect_identical(boot_mix$mcc_ci_lo, 1)
  testthat::expect_identical(boot_mix$mcc_ci_hi, 1)
  # Resampling is with replacement: an imperfect rule (MCC 1/3) gets an
  # interval around its in-sample value
  noisy_fit <- list(
    rules = deg_fit$rules,
    qd = list(
      mz = as.list(rep(100, 6L)),
      precursor_mz = rep(300, 6L),
      skeleton = rep(c("A", "B"), each = 3L)
    ),
    hits = list("100_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE))
  )
  p$control$n_boot <- 200L
  boot_noisy <- with_seed(1L, bootstrap_rules(noisy_fit, p, 1:6))
  testthat::expect_lt(boot_noisy$mcc_ci_lo, 1 / 3)
  testthat::expect_gt(boot_noisy$mcc_ci_hi, 1 / 3)
})

testthat::test_that("permutation_test_rules excludes failed null searches", {
  fit0 <- list(
    rules = data.frame(
      skeleton = "A",
      mcc = 0,
      combined_ions = "100_frag",
      massql = "",
      prec_lo = NA_real_,
      prec_hi = NA_real_,
      stringsAsFactors = FALSE
    ),
    qd = list(
      mz = rep(list(100), 8L),
      precursor_mz = rep(300, 8L),
      skeleton = c(rep("A", 4L), rep("B", 4L))
    ),
    hits = list(
      "100_frag" = c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE)
    )
  )
  fit0$rules$clauses <- list("100_frag")
  p0 <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 2L,
    n_skel_min = 4L,
    n_spec_min = 1L,
    mcc_min = 0,
    precision_min = 0.5,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = FALSE,
    report = "full",
    validate = TRUE,
    has_background = FALSE,
    control = stq_control(list(n_perm = 20L))
  )
  res <- with_seed(1L, permutation_test_rules(fit0, p0, 1:8))
  testthat::expect_lt(res$perm_p, 1)
})

testthat::test_that("structure_groups handles empty Spectra and union-find", {
  empty_df <- data.frame(
    msLevel = integer(0),
    INCHIKEY = character(0),
    INCHI = character(0),
    SMILES = character(0)
  )
  empty_df$mz <- list()
  empty_df$intensity <- list()
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(empty_df)),
    integer(0)
  )

  # Transitive links plus redundant edge (ru == rv) and reverse index order
  df <- data.frame(
    msLevel = rep(2L, 6L),
    INCHIKEY = c(
      "AAAAAAAAAAAAAA-1111",
      "BBBBBBBBBBBBBB-1111",
      "AAAAAAAAAAAAAA-2222",
      "CCCCCCCCCCCCCC-1111",
      "BBBBBBBBBBBBBB-2222",
      "DDDDDDDDDDDDDD-1111"
    ),
    SMILES = c("S1", "S1", "S2", "S3", "S2", "S4")
  )
  df$mz <- rep(list(c(100)), 6L)
  df$intensity <- rep(list(c(100)), 6L)
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(df)),
    c(1L, 1L, 1L, 2L, 1L, 3L)
  )

  # Force ru < rv branch: row 3 joins row 1 before SMILES links row 3 to row 2
  df_rev <- data.frame(
    msLevel = rep(2L, 3L),
    INCHIKEY = c(
      "AAAAAAAAAAAAAA-1111",
      "BBBBBBBBBBBBBB-1111",
      "AAAAAAAAAAAAAA-2222"
    ),
    SMILES = c(NA_character_, "X", "X")
  )
  df_rev$mz <- rep(list(c(100)), 3L)
  df_rev$intensity <- rep(list(c(100)), 3L)
  testthat::expect_identical(
    structure_groups(Spectra::Spectra(df_rev)),
    c(1L, 1L, 1L)
  )
})

testthat::test_that("exact S_5 conditional permutation oracle matches", {
  # 5 singleton groups: labels A, A, A, B, B -> 5! = 120 permutations
  labels <- c("A", "A", "A", "B", "B")
  groups <- 1:5
  # Enumerate all 120 permutations of 1:5
  perms <- function(x) {
    if (length(x) <= 1L) {
      return(list(x))
    }
    unlist(
      lapply(seq_along(x), function(i) {
        lapply(perms(x[-i]), function(rest) c(x[[i]], rest))
      }),
      recursive = FALSE
    )
  }
  all_p <- perms(seq_len(5L))
  testthat::expect_identical(length(all_p), 120L)

  obs_mcc <- 1.0
  hit_vec <- c(TRUE, TRUE, TRUE, FALSE, FALSE)
  n_elig <- 0L
  n_exc <- 0L
  for (ord in all_p) {
    lab_p <- labels[ord]
    pos_p <- lab_p == "A"
    if (sum(pos_p) >= 2L) {
      n_elig <- n_elig + 1L
      m_p <- calc_mcc_counts_fast(
        as.double(sum(hit_vec & pos_p)),
        as.double(sum(hit_vec & !pos_p)),
        as.double(sum(pos_p)),
        5.0
      )
      if (m_p >= obs_mcc - 1e-12) {
        n_exc <- n_exc + 1L
      }
    }
  }
  # 3! * 2! = 12 exact-matching permutations out of 120 eligible
  testthat::expect_identical(n_elig, 120L)
  testthat::expect_identical(n_exc, 12L)
  testthat::expect_equal(
    (1 + n_exc) / (n_elig + 1),
    13 / 121,
    tolerance = 1e-15
  )
})

testthat::test_that("with_seed restores RNGkind and .Random.seed", {
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(42L)
  seed_before <- .Random.seed
  val <- with_seed(7L, sample.int(100L, 5L))
  testthat::expect_identical(.Random.seed, seed_before)
  testthat::expect_identical(RNGkind()[1L], "L'Ecuyer-CMRG")
  testthat::expect_identical(length(val), 5L)
})

testthat::test_that("BLAS bootstrap matches reference loop bit-for-bit", {
  labels <- c("A", "A", "A", "B", "B", "B")
  groups <- c(2L, 1L, 2L, 3L, 1L, 3L)
  hits <- list("100_frag" = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE))
  rules <- data.frame(
    skeleton = "A",
    mcc = 0.3333,
    combined_ions = "100_frag",
    massql = "",
    prec_lo = NA_real_,
    prec_hi = NA_real_,
    stringsAsFactors = FALSE
  )
  rules$clauses <- list("100_frag")
  fit <- list(
    rules = rules,
    qd = list(
      mz = rep(list(100), 6L),
      precursor_mz = rep(300, 6L),
      skeleton = labels
    ),
    hits = hits
  )
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    control = stq_control(list(n_boot = 50L))
  )
  blas_ci <- with_seed(99L, bootstrap_rules(fit, p, groups))
  # Reference row-resampling loop
  grp_rows <- split(seq_along(labels), groups)
  ref_boot <- with_seed(99L, {
    out <- numeric(50L)
    for (b in seq_len(50L)) {
      rows <- unlist(
        grp_rows[sample.int(length(grp_rows), replace = TRUE)],
        use.names = FALSE
      )
      pos <- labels[rows] == "A"
      n_pos <- sum(pos)
      if (n_pos == 0L || n_pos == length(rows)) {
        out[b] <- NA_real_
      } else {
        h <- hits[["100_frag"]][rows]
        out[b] <- calc_mcc_vec(
          sum(h & pos),
          sum(h & !pos),
          n_pos,
          length(rows)
        )
      }
    }
    stats::quantile(out, probs = c(0.025, 0.975), names = FALSE, na.rm = TRUE)
  })
  testthat::expect_identical(blas_ci$mcc_ci_lo, round(ref_boot[1L], 4L))
  testthat::expect_identical(blas_ci$mcc_ci_hi, round(ref_boot[2L], 4L))
})

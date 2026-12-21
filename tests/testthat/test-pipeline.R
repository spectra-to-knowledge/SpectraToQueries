testthat::test_that("spectra_to_queries validates inputs and synthetic cases", {
  bad_stq_args <- list(
    list(spectra = 123),
    list(spectra = ""),
    list(export = ""),
    list(dalton = -0.01),
    list(ppm = -1),
    list(decimals = -1L),
    list(ions_max = 0L),
    list(n_skel_min = 0L),
    list(n_spec_min = 0L),
    list(precision_min = 1.5),
    list(recall_min = -0.1),
    list(mcc_min = 2.0),
    list(intensity_min = Inf),
    list(intensity_min = -1),
    list(intensity_min = 101),
    list(zero_val = NA_real_),
    list(mrmr_redundancy_weight = -0.1),
    list(mrmr_redundancy_weight = NA_real_),
    list(mrmr_redundancy_weight = Inf),
    list(verbose = NA),
    list(verbose = 1),
    list(verbose = c(TRUE, FALSE)),
    list(ions_max = 2.5),
    list(n_skel_min = 1.5),
    list(n_spec_min = 2.2),
    list(decimals = 3.5),
    list(cv_folds = 1L),
    list(cv_folds = 2.5),
    list(cv_group = ""),
    list(cv_group = 42)
  )
  for (args in bad_stq_args) {
    if (!("export" %in% names(args))) {
      args$export <- NULL
    }
    testthat::expect_error(
      do.call(spectra_to_queries, args),
      class = "stq_input_error"
    )
  }

  testthat::expect_true(validate_stq_inputs(
    spectra = NULL,
    export = NULL,
    dalton = 0,
    decimals = 0L,
    intensity_min = 0,
    ions_max = 1L,
    n_skel_min = 1L,
    n_spec_min = 1L,
    ppm = 0,
    mcc_min = -1,
    precision_min = 0,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0,
    verbose = FALSE
  ))
  testthat::expect_true(validate_stq_inputs(
    spectra = "grouped",
    export = "out.tsv",
    dalton = 0.01,
    decimals = 4L,
    intensity_min = 100,
    ions_max = 2L,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ppm = 30,
    mcc_min = 1,
    precision_min = 1,
    recall_min = 1,
    zero_val = 0,
    mrmr_redundancy_weight = 1.5,
    verbose = TRUE
  ))

  testthat::expect_message(
    .onAttach(NULL, "SpectraToQueries"),
    "To cite SpectraToQueries"
  )

  synth_df <- make_spectra_df(
    c("SkelA", "SkelA", "SkelA", "SkelB", "SkelB", "SkelB"),
    list(
      c(100.0, 120.0),
      c(100.0, 120.0),
      c(100.0, 150.0),
      c(150.0, 160.0),
      c(150.0, 170.0),
      c(180.0, 190.0)
    ),
    rep(list(c(100.0, 80.0)), 6L),
    rtime = seq_len(6L) * 1.0,
    acquisitionNum = seq_len(6L),
    TITLE = paste0("Spec_", seq_len(6L)),
    PRECURSOR_MZ = c(300.0, 400.0, 500.0, 600.0, 700.0, 800.0)
  )

  synth_sp <- Spectra::Spectra(synth_df)
  res_sp <- testthat::expect_no_message(spectra_to_queries(
    spectra = synth_sp,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(nrow(res_sp), 2L)
  testthat::expect_equal(
    res_sp$mcc,
    c(1.0, round(1 / 3, 4L)),
    tolerance = 1e-12
  )

  msgs <- testthat::capture_messages(
    spectra_to_queries(
      spectra = synth_sp,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L,
      verbose = TRUE
    )
  )
  testthat::expect_true(any(grepl(
    "Preprocessing 6 MS2 spectra",
    msgs,
    fixed = TRUE
  )))
  testthat::expect_true(any(grepl(
    "Harmonizing fragment",
    msgs,
    fixed = TRUE
  )))
  testthat::expect_true(any(grepl(
    "Selecting candidate ions",
    msgs,
    fixed = TRUE
  )))
  testthat::expect_true(any(grepl(
    "Searching ion combinations",
    msgs,
    fixed = TRUE
  )))

  tmp_mgf <- tempfile(fileext = ".mgf")
  tmp_empty_tsv <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_mgf, tmp_empty_tsv)), add = TRUE)
  mgf_lines <- unlist(lapply(seq_len(nrow(synth_df)), function(i) {
    c(
      "BEGIN IONS",
      paste0("TITLE=", synth_df$TITLE[i]),
      paste0("PEPMASS=", synth_df$PRECURSOR_MZ[i]),
      paste0("PRECURSOR_MZ=", synth_df$PRECURSOR_MZ[i]),
      "MSLEVEL=2",
      paste0("SKELETON=", synth_df$SKELETON[i]),
      paste(synth_df$mz[[i]], synth_df$intensity[[i]]),
      "END IONS",
      ""
    )
  }))
  writeLines(mgf_lines, tmp_mgf)
  res_mgf <- spectra_to_queries(
    spectra = tmp_mgf,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(res_mgf, res_sp)

  res_zero_filt <- spectra_to_queries(
    spectra = synth_df,
    export = tmp_empty_tsv,
    n_skel_min = 2L,
    n_spec_min = 2L,
    zero_val = 1e6
  )
  testthat::expect_identical(nrow(res_zero_filt), 0L)
  testthat::expect_true(file.exists(tmp_empty_tsv))
})

testthat::test_that("spectra_to_queries handles empty and filtered inputs", {
  sub_df <- load_miadb_df()[1:10, ]
  res_no_skel <- spectra_to_queries(sub_df, export = NULL, n_skel_min = 100L)
  testthat::expect_identical(res_no_skel, empty_query_table())

  df_zero_int <- make_spectra_df(
    c("A", "A"),
    list(c(100.0, 120.0), c(100.0, 120.0)),
    list(c(0.0, 0.0), c(0.0, 0.0)),
    TITLE = c("Z1", "Z2"),
    PRECURSOR_MZ = c(300.0, 400.0)
  )
  res_no_peaks <- spectra_to_queries(
    df_zero_int,
    export = NULL,
    intensity_min = 50,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(res_no_peaks, empty_query_table())
})

testthat::test_that("spectra_to_queries reproduces raw and grouped results", {
  tmp_raw <- tempfile(fileext = ".tsv")
  tmp_grp <- tempfile(fileext = ".tsv")
  on.exit(unlink(c(tmp_raw, tmp_grp)), add = TRUE)

  res_raw <- spectra_to_queries(export = tmp_raw)
  testthat::expect_true(file.exists(tmp_raw))
  testthat::expect_s3_class(res_raw, "data.frame")
  testthat::expect_identical(nrow(res_raw), 21L)
  testthat::expect_identical(
    colnames(res_raw),
    c("skeleton", "mcc", "combined_ions", "massql")
  )
  testthat::expect_identical(res_raw$skeleton[1L], "Cinchona")
  testthat::expect_equal(res_raw$mcc[1L], 1.0)

  res_grp <- spectra_to_queries(spectra = "grouped", export = tmp_grp)
  testthat::expect_true(file.exists(tmp_grp))
  testthat::expect_s3_class(res_grp, "data.frame")
  testthat::expect_identical(nrow(res_grp), 17L)
  testthat::expect_identical(res_grp$skeleton[1L], "Cinchona")
  testthat::expect_equal(res_grp$mcc[1L], 1.0)

  tsv_raw_path <- testthat::test_path(
    "..",
    "..",
    "data",
    "interim",
    "queries.tsv"
  )
  if (file.exists(tsv_raw_path)) {
    tsv_raw <- utils::read.delim(tsv_raw_path, stringsAsFactors = FALSE)
    testthat::expect_equal(res_raw, tsv_raw, tolerance = 1e-12)
  }
  tsv_grp_path <- testthat::test_path(
    "..",
    "..",
    "data",
    "interim",
    "queries-grouped.tsv"
  )
  if (file.exists(tsv_grp_path)) {
    tsv_grp <- utils::read.delim(tsv_grp_path, stringsAsFactors = FALSE)
    testthat::expect_equal(res_grp, tsv_grp, tolerance = 1e-12)
  }
})

testthat::test_that("pipeline handles numeric skeletons, backends, labels", {
  df_num <- make_spectra_df(
    c("Skel_1", "Skel_1", "Skel_1", "Skel_2", "Skel_2", "Skel_2"),
    list(
      c(100.0, 120.0),
      c(100.0, 120.0),
      c(100.0, 150.0),
      c(200.0, 210.0),
      c(200.0, 220.0),
      c(200.0, 230.0)
    ),
    rep(list(c(100.0, 80.0)), 6L),
    rtime = seq_len(6L) * 1.0,
    acquisitionNum = seq_len(6L),
    TITLE = paste0("T", 1:6),
    PRECURSOR_MZ = rep(300.0, 6L)
  )

  res_num <- spectra_to_queries(
    df_num,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_num$skeleton), c("Skel_1", "Skel_2"))
  testthat::expect_equal(res_num$mcc, c(1.0, 1.0), tolerance = 1e-12)

  df_low <- df_num
  names(df_low)[names(df_low) == "SKELETON"] <- "skeleton"
  res_low <- spectra_to_queries(
    df_low,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(res_low, res_num)

  df_no_skel_col <- df_num[, setdiff(names(df_num), "SKELETON"), drop = FALSE]
  testthat::expect_error(
    spectra_to_queries(df_no_skel_col, export = NULL),
    class = "stq_input_error"
  )
  testthat::expect_error(
    spectra_to_queries(
      spectra = file.path(tempdir(), "does_not_exist_12345.mgf"),
      export = NULL
    ),
    class = "stq_file_not_found_error"
  )

  sp_df_backend <- Spectra::Spectra(
    Spectra::backendInitialize(
      Spectra::MsBackendDataFrame(),
      data = df_num
    )
  )
  sp_df_harm <- harmonize_mzs(sp_df_backend, dalton = 0.01, ppm = 30)
  testthat::expect_s4_class(sp_df_harm, "Spectra")
  res_df_backend <- spectra_to_queries(
    sp_df_backend,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(res_df_backend, res_num)

  tmp_dir <- file.path(tempdir(), paste0("stq_noext_", Sys.getpid()), "a.b")
  on.exit(unlink(dirname(tmp_dir), recursive = TRUE), add = TRUE)
  out_noext <- file.path(tmp_dir, "queries_out")
  testthat::expect_message(
    spectra_to_queries(
      df_num,
      export = out_noext,
      n_skel_min = 2L,
      n_spec_min = 2L
    ),
    "Directory .* created\\."
  )
  testthat::expect_true(file.exists(out_noext))
  testthat::expect_false(dir.exists(out_noext))

  df_int <- make_two_class_df(
    mz_a = list(c(100.0, 150.0), c(100.0, 160.0)),
    mz_b = list(c(100.0, 200.0), c(100.0, 200.0)),
    int_a = list(c(100.0, 50.0), c(100.0, 50.0)),
    int_b = list(c(1.0, 100.0), c(1.0, 100.0)),
    TITLE = paste0("I", 1:4)
  )
  res_int <- spectra_to_queries(
    df_int,
    export = NULL,
    intensity_min = 50,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_int$skeleton), c("A", "B"))
  testthat::expect_equal(res_int$mcc, c(1.0, 1.0), tolerance = 1e-12)

  df_mixed <- make_spectra_df(
    c("A", NA_character_, "", "A", "A", "B", "B"),
    list(
      c(100.0, 200.0),
      c(100.0, 200.0),
      c(100.0, 200.0),
      c(100.0, 150.0),
      c(100.0, 160.0),
      c(200.0, 250.0),
      c(200.0, 260.0)
    ),
    rep(list(c(100.0, 80.0)), 7L),
    ms_level = c(1L, 2L, 2L, 2L, 2L, 2L, 2L),
    TITLE = paste0("M", 1:7),
    PRECURSOR_MZ = rep(300.0, 7L)
  )
  res_mixed <- spectra_to_queries(
    df_mixed,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_equal(res_mixed$mcc, c(1.0, 1.0), tolerance = 1e-12)

  out_empty_ms1 <- file.path(tmp_dir, "empty_ms1.tsv")
  res_all_bad <- spectra_to_queries(
    df_mixed[1:3, ],
    export = out_empty_ms1,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(nrow(res_all_bad), 0L)
  testthat::expect_true(file.exists(out_empty_ms1))

  df_col <- df_num
  df_col$SKELETON <- c("A+B", "A+B", "A+B", "A.B", "A.B", "A.B")
  testthat::expect_warning(
    spectra_to_queries(
      df_col,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L
    ),
    "collide"
  )
})

testthat::test_that("pipeline handles NA TITLE, SKELETON spaces, 1-peak", {
  res_no_title <- spectra_to_queries(
    spectra = make_two_class_df(
      skeleton = c("SkelA", "SkelA", "SkelB", "SkelB")
    ),
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(res_no_title$skeleton, c("SkelA", "SkelB"))
  testthat::expect_equal(res_no_title$mcc, c(1.0, 1.0), tolerance = 1e-12)
  testthat::expect_identical(
    res_no_title$combined_ions,
    c("100_frag", "200_frag")
  )

  # Mixed NA TITLE and duplicated non-NA TITLE: NA-TITLE spectrum must enter
  df_mixed_title <- make_two_class_df(
    mz_a = list(c(100.0, 150.0), c(100.0, 160.0)),
    mz_b = list(c(200.0, 250.0), c(200.0, 260.0)),
    TITLE = c("shared_title", NA_character_, "shared_title", NA_character_)
  )
  res_mixed_title <- spectra_to_queries(
    df_mixed_title,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_mixed_title$skeleton), c("A", "B"))
  testthat::expect_equal(res_mixed_title$mcc, c(1.0, 1.0), tolerance = 1e-12)

  # Leading/trailing/tab whitespace in SKELETON trimmed before grouping
  df_ws <- make_spectra_df(
    c("A", "\tA ", "A\n", "B", " B", "B "),
    list(100, 100, 100, 200, 200, 200),
    precursorMz = rep(300.0, 6L)
  )
  res_ws <- spectra_to_queries(
    df_ws,
    export = NULL,
    n_skel_min = 3L,
    n_spec_min = 3L
  )
  testthat::expect_setequal(res_ws$skeleton, c("A", "B"))
  testthat::expect_equal(res_ws$mcc, c(1, 1), tolerance = 1e-12)

  # Single-peak spectra + zero/negative intensities end-to-end
  df_1pk <- make_two_class_df(
    mz_a = list(100.0, 100.0),
    mz_b = list(200.0, 200.0),
    int_a = list(100.0, 50.0),
    int_b = list(100.0, 80.0)
  )
  res_1pk <- spectra_to_queries(
    df_1pk,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_1pk$skeleton), c("A", "B"))
  testthat::expect_equal(res_1pk$mcc, c(1.0, 1.0), tolerance = 1e-12)

  df_zero_neg <- make_two_class_df(
    mz_a = list(c(100.0, 150.0), c(100.0, 160.0)),
    mz_b = list(c(200.0, 250.0), c(200.0, 260.0)),
    int_a = list(c(100.0, -5.0), c(100.0, 0.0)),
    int_b = list(c(100.0, 0.0), c(100.0, -2.0))
  )
  res_zn <- spectra_to_queries(
    df_zero_neg,
    export = NULL,
    intensity_min = 10,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_zn$skeleton), c("A", "B"))
  testthat::expect_equal(res_zn$mcc, c(1.0, 1.0), tolerance = 1e-12)
})

testthat::test_that("feature matrix drops <= 0 ions and scientific fmt", {
  res_zero_tol <- spectra_to_queries(
    make_miadb_subset(),
    export = NULL,
    dalton = 0,
    ppm = 0,
    ions_max = 3L
  )
  testthat::expect_identical(res_zero_tol, empty_query_table())

  res_dec0 <- spectra_to_queries(
    make_two_class_df(
      mz_a = list(c(100.0, 299.8), c(100.0, 299.8)),
      mz_b = list(c(200.0, 250.0), c(200.0, 260.0))
    ),
    export = NULL,
    decimals = 0L,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_dec0$skeleton), c("A", "B"))
  testthat::expect_equal(res_dec0$mcc, c(1, 1), tolerance = 1e-12)
  testthat::expect_false(any(grepl(
    "\\b0_(frag|nl)\\b",
    res_dec0$combined_ions
  )))

  res_zmz <- spectra_to_queries(
    make_two_class_df(
      mz_a = list(c(0.0, 100.0), c(0.0, 100.0)),
      mz_b = list(c(200.0, 250.0), c(200.0, 260.0))
    ),
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_zmz$skeleton), c("A", "B"))
  testthat::expect_equal(res_zmz$mcc, c(1, 1), tolerance = 1e-12)
  testthat::expect_false(any(grepl("\\b0_(frag|nl)\\b", res_zmz$combined_ions)))

  df_sci <- make_spectra_df(
    c("A", "A"),
    list(c(100.0, 299.9999), c(100.0, 299.9999)),
    list(c(80, 100), c(70, 100)),
    precursorMz = rep(300.0, 2L)
  )
  sp_nl <- Spectra::Spectra(df_sci) |>
    Spectra::neutralLoss(Spectra::PrecursorMzParam(
      filterPeaks = "abovePrecursor",
      msLevel = 2L,
      tolerance = 0,
      ppm = 0
    )) |>
    normalize_and_filter_spectra(0)
  mat_nl <- extract_feature_matrix(
    sp_nl,
    suffix = "nl",
    dalton = 0,
    ppm = 0,
    decimals = 4L,
    n_spec_min = 2L
  )
  testthat::expect_identical(colnames(mat_nl), c("0.0001_nl", "200_nl"))
})

testthat::test_that("pipeline handles non-finite precursorMz and peak values", {
  for (bad_prec in c(NA_real_, Inf, NaN)) {
    res_p <- spectra_to_queries(
      make_two_class_df(precursor_mz = c(bad_prec, 300.0, bad_prec, 300.0)),
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L
    )
    testthat::expect_identical(sort(res_p$skeleton), c("A", "B"))
    testthat::expect_equal(res_p$mcc, c(1, 1), tolerance = 1e-12)
    testthat::expect_identical(
      sort(res_p$combined_ions),
      c("100_frag", "200_frag")
    )
  }

  res_all_na <- spectra_to_queries(
    make_two_class_df(precursor_mz = rep(NA_real_, 4L)),
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_all_na$skeleton), c("A", "B"))
  testthat::expect_equal(res_all_na$mcc, c(1, 1), tolerance = 1e-12)

  norm_fn <- normalize_peaks()
  na_int_pks <- cbind(mz = c(100, 150, 200), intensity = c(NA_real_, 25, 50))
  res_norm <- norm_fn(na_int_pks)
  testthat::expect_true(is.na(res_norm[1L, 2L]))
  testthat::expect_equal(res_norm[2L:3L, 2L], c(50, 100), tolerance = 1e-12)

  all_nonfin <- cbind(mz = c(100, 200), intensity = c(NA_real_, Inf))
  testthat::expect_identical(norm_fn(all_nonfin), all_nonfin)

  df_namz <- make_spectra_df(
    c("A", "A"),
    list(c(100.0, NA_real_, 200.0), c(100.002, 200.0)),
    list(c(50.0, 50.0, 100.0), c(50.0, 100.0))
  )
  sp_namz <- harmonize_mzs(Spectra::Spectra(df_namz), dalton = 0.01, ppm = 30)
  mzs_namz <- as.list(Spectra::mz(sp_namz))
  testthat::expect_true(is.na(mzs_namz[[1L]][2L]))
  testthat::expect_equal(
    mzs_namz[[1L]][1L],
    mzs_namz[[2L]][1L],
    tolerance = 1e-12
  )

  df_fast_na <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0), c(100.0, 200.0)),
    list(c(NA_real_, 100.0), c(NA_real_, 50.0))
  )
  mat_fast_na <- create_matrix(Spectra::Spectra(df_fast_na), c("A", "B"))
  testthat::expect_identical(colnames(mat_fast_na), "200")
  testthat::expect_true(all(is.finite(mat_fast_na)))

  df_sparse_na <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, NA_real_, 200.0), c(100.0, 300.0)),
    list(c(NA_real_, 50.0, 100.0), c(40.0, 80.0))
  )
  mat_sparse_na <- create_matrix(Spectra::Spectra(df_sparse_na), c("A", "B"))
  testthat::expect_identical(colnames(mat_sparse_na), c("100", "200", "300"))
  testthat::expect_true(all(is.finite(mat_sparse_na)))

  df_all_nonfin <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, NA_real_), 200.0),
    list(c(NA_real_, 50.0), Inf)
  )
  mat_all_nonfin <- create_matrix(Spectra::Spectra(df_all_nonfin), c("A", "B"))
  testthat::expect_identical(dim(mat_all_nonfin), c(2L, 0L))
  testthat::expect_identical(rownames(mat_all_nonfin), c("A", "B"))

  res_stq_na <- spectra_to_queries(
    make_two_class_df(int_a = list(c(100, NA_real_), c(70, 100))),
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_stq_na$skeleton), c("A", "B"))
  testthat::expect_equal(res_stq_na$mcc, c(1, 1), tolerance = 1e-12)

  res_stq_bad_mz <- spectra_to_queries(
    make_two_class_df(
      mz_a = list(c(150.0, NA_real_, 100.0), c(100.0, NaN, 160.0)),
      int_a = list(c(100.0, 50.0, 80.0), c(70.0, 40.0, 100.0))
    ),
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(sort(res_stq_bad_mz$skeleton), c("A", "B"))
  testthat::expect_equal(res_stq_bad_mz$mcc, c(1, 1), tolerance = 1e-12)
})

testthat::test_that("spectra_to_queries is invariant to spectrum order", {
  sub_df <- make_miadb_subset()
  run <- function(df) {
    spectra_to_queries(df, export = NULL, ions_max = 3L)
  }
  set.seed(7L)
  testthat::expect_identical(run(sub_df[sample(nrow(sub_df)), ]), run(sub_df))
})

testthat::test_that("load_input_spectra logs verbose messages across modes", {
  msgs_null <- testthat::capture_messages(
    testthat::expect_s4_class(
      load_input_spectra(NULL, verbose = TRUE),
      "Spectra"
    )
  )
  testthat::expect_true(any(grepl(
    "No spectra given",
    msgs_null,
    fixed = TRUE
  )))

  msgs_grp <- testthat::capture_messages(
    testthat::expect_s4_class(
      load_input_spectra("grouped", verbose = TRUE),
      "Spectra"
    )
  )
  testthat::expect_true(any(grepl(
    "Loading grouped example spectra",
    msgs_grp,
    fixed = TRUE
  )))

  tmp_mgf <- tempfile(fileext = ".mgf")
  on.exit(unlink(tmp_mgf), add = TRUE)
  writeLines(
    c(
      "BEGIN IONS",
      "TITLE=One",
      "PEPMASS=300.0",
      "MSLEVEL=2",
      "SKELETON=SkelA",
      "100.0 100.0",
      "END IONS"
    ),
    tmp_mgf
  )
  msgs_file <- testthat::capture_messages(
    testthat::expect_s4_class(
      load_input_spectra(tmp_mgf, verbose = TRUE),
      "Spectra"
    )
  )
  testthat::expect_true(any(grepl(
    "Loading spectra from file",
    msgs_file,
    fixed = TRUE
  )))
})

testthat::test_that("pipeline handles 1-spectrum, no-collision, and cutoff", {
  # 1-spectrum input with 1 fragment peak and n_skel_min = 1L, n_spec_min = 1L
  df_1 <- make_spectra_df(
    "Solo",
    list(100.0),
    list(100.0),
    precursorMz = 300.0
  )
  testthat::expect_no_warning({
    res_1 <- spectra_to_queries(
      df_1,
      export = NULL,
      n_skel_min = 1L,
      n_spec_min = 1L
    )
  })
  testthat::expect_identical(nrow(res_1), 1L)
  testthat::expect_identical(res_1$combined_ions, "100_frag")

  # filter_precursor_peaks_finite: 1-peak at exact cutoff & prec_mz = 0
  f_cut <- filter_precursor_peaks_finite(dalton = 1.0, ppm = 0)
  pk_at_cut <- matrix(
    c(99.0, 100.0),
    nrow = 1L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(nrow(f_cut(pk_at_cut, precursorMz = 100.0)), 0L)
  pk_below <- matrix(
    c(98.9, 100.0),
    nrow = 1L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(nrow(f_cut(pk_below, precursorMz = 100.0)), 1L)
  pk_zero <- matrix(
    c(0.0, 100.0),
    nrow = 1L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(nrow(f_cut(pk_zero, precursorMz = 0.0)), 1L)
})

testthat::test_that("load_input_spectra preserves valid precursorMz", {
  df_mix_prec <- make_spectra_df(
    c("A", "A"),
    list(100.0, 120.0),
    precursorMz = c(300.0, NA_real_),
    PRECURSOR_MZ = c(NA_real_, 400.0)
  )
  sp_loaded <- load_input_spectra(df_mix_prec)
  testthat::expect_identical(
    as.numeric(Spectra::precursorMz(sp_loaded)),
    c(300.0, 400.0)
  )
})

testthat::test_that("fit_queries recovers truth and is scale-invariant", {
  p <- list(
    dalton = 0.01,
    ppm = 0.0,
    decimals = 4L,
    intensity_min = 0.0,
    ions_max = 4L,
    n_skel_min = 2L,
    n_spec_min = 2L,
    mcc_min = 0.0,
    precision_min = 0.0,
    recall_min = 0.0,
    zero_val = 0.0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = FALSE,
    report = "basic",
    validate = FALSE,
    has_background = FALSE,
    control = stq_control()
  )
  empty_fit <- testthat::expect_no_message(
    fit_queries(Spectra::Spectra(), NULL, p)
  )
  testthat::expect_identical(empty_fit$rules, empty_rule_table())

  # Planted truth: each class is uniquely separated by a 2-ion conjunction
  # (every single ion alone leaks into a distractor class, so single-ion
  # baseline MCC < 1.0 while the planted conjunction achieves MCC = 1.0):
  #   A: 120_frag & 50_nl   (120_frag leaks to B; 50_nl leaks to C)
  #   B: 120_frag & 180_frag (beats 180_frag & 75_nl on n_frags tie-break)
  #   C: 180_frag & 50_nl   (180_frag leaks to B; 50_nl leaks to A)
  df_planted <- make_spectra_df(
    skeleton = c(rep("A", 3L), rep("B", 3L), rep("C", 3L)),
    mz = list(
      c(120.0, 225.0, 250.0),
      c(120.0, 325.0, 350.0),
      c(120.0, 425.0, 450.0),
      c(120.0, 180.0, 325.0),
      c(120.0, 180.0, 425.0),
      c(120.0, 180.0, 525.0),
      c(180.0, 250.0),
      c(180.0, 350.0),
      c(180.0, 450.0)
    ),
    intensity = c(
      rep(list(c(100.0, 80.0, 80.0)), 6L),
      rep(list(c(100.0, 80.0)), 3L)
    ),
    precursorMz = c(300, 400, 500, 400, 500, 600, 300, 400, 500)
  )
  p$n_skel_min <- 3L
  p$n_spec_min <- 3L
  res_planted <- testthat::expect_no_message(
    fit_queries(Spectra::Spectra(df_planted), NULL, p)$rules
  )
  testthat::expect_equal(res_planted$mcc, c(1.0, 1.0, 1.0), tolerance = 1e-12)
  testthat::expect_setequal(res_planted$skeleton, c("A", "B", "C"))
  planted_map <- stats::setNames(
    res_planted$combined_ions,
    res_planted$skeleton
  )
  testthat::expect_identical(
    planted_map[c("A", "B", "C")],
    c(
      A = "120_frag & 50_nl",
      B = "120_frag & 180_frag",
      C = "180_frag & 50_nl"
    )
  )

  # Positive intensity rescaling invariance
  df_scaled <- df_planted
  df_scaled$intensity <- lapply(df_scaled$intensity, `*`, 1234.5)
  res_scaled <- fit_queries(Spectra::Spectra(df_scaled), NULL, p)$rules
  testthat::expect_identical(res_scaled, res_planted)
})

testthat::test_that("cross-validation prevents group leakage and is exact", {
  # Edge cases for assign_grouped_folds() and compute_cv_mcc()
  testthat::expect_identical(
    assign_grouped_folds(character(0), cv_folds = 3L),
    integer(0)
  )
  testthat::expect_identical(
    compute_cv_mcc(
      mia_spectra = Spectra::Spectra(),
      target_skeletons = character(0),
      cv_folds = 2L,
      cv_group = NULL,
      dalton = 0.01,
      decimals = 4L,
      intensity_min = 0.0,
      ions_max = 4L,
      n_skel_min = 2L,
      n_spec_min = 2L,
      ppm = 0.0,
      mcc_min = 0.0,
      precision_min = 0.0,
      recall_min = 0.0,
      zero_val = 0.0,
      mrmr_redundancy_weight = 0.3
    ),
    numeric(0)
  )

  # Validation errors: missing cv_group column, cv_folds > n_spectra
  df_small <- make_two_class_df(
    mz_a = list(c(100.0, 150.0), c(100.0, 160.0)),
    mz_b = list(c(200.0, 250.0), c(200.0, 260.0))
  )
  testthat::expect_error(
    spectra_to_queries(
      df_small,
      export = NULL,
      cv_folds = 2L,
      cv_group = "NO_SUCH_COL"
    ),
    class = "stq_input_error"
  )
  testthat::expect_error(
    spectra_to_queries(df_small, export = NULL, cv_folds = 5L),
    class = "stq_input_error"
  )

  # Empty MS2 input with cv_folds appends cv_mcc column
  df_ms1 <- df_small
  df_ms1$msLevel <- 1L
  res_empty_cv <- spectra_to_queries(
    df_ms1,
    export = NULL,
    cv_folds = 2L
  )
  testthat::expect_identical(
    colnames(res_empty_cv),
    c("skeleton", "mcc", "combined_ions", "massql", "cv_mcc")
  )
  testthat::expect_identical(nrow(res_empty_cv), 0L)

  # Stereoisomer leakage prevention:
  # Each skeleton has 3 stereoisomer groups (A1..A3, B1..B3), each with 3
  # replicate spectra sharing a group-unique ion (110, 120, 130 / 210, 220,
  # 230). Ungrouped 3-fold CV splits replicates across train/test so train
  # keeps 2 replicates per ion (>= n_spec_min = 2) and leaks onto the held-out
  # replicate (cv_mcc > 0). Grouped 3-fold CV holds out each stereoisomer group
  # completely, yielding zero cv_mcc.
  df_iso <- make_spectra_df(
    skeleton = c(rep("A", 9L), rep("B", 9L)),
    mz = list(
      110.0,
      110.0,
      110.0,
      120.0,
      120.0,
      120.0,
      130.0,
      130.0,
      130.0,
      210.0,
      210.0,
      210.0,
      220.0,
      220.0,
      220.0,
      230.0,
      230.0,
      230.0
    ),
    intensity = rep(list(100.0), 18L),
    precursorMz = rep(400.0, 18L),
    CONN = rep(c("A1", "A2", "A3", "B1", "B2", "B3"), each = 3L)
  )
  f_iso <- assign_grouped_folds(
    df_iso$SKELETON,
    cv_folds = 3L,
    groups = df_iso$CONN
  )
  for (g in unique(df_iso$CONN)) {
    testthat::expect_identical(length(unique(f_iso[df_iso$CONN == g])), 1L)
  }

  # Exact permutation invariance for grouped fold assignment
  set.seed(17L)
  perm <- sample.int(nrow(df_iso))
  f_perm <- assign_grouped_folds(
    df_iso$SKELETON[perm],
    cv_folds = 3L,
    groups = df_iso$CONN[perm]
  )
  testthat::expect_identical(f_perm, f_iso[perm])

  # NA/blank group values are isolated as distinct singletons
  f_na <- assign_grouped_folds(
    c("A", "A", "A", "A", "B", "B"),
    cv_folds = 2L,
    groups = c("G1", "G1", NA_character_, "", "G2", "G2")
  )
  testthat::expect_identical(f_na[1L], f_na[2L])
  testthat::expect_identical(f_na[5L], f_na[6L])

  # Grouped CV blocks stereoisomer leakage that ungrouped CV inflates
  res_ungrouped <- spectra_to_queries(
    df_iso,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L,
    cv_folds = 3L
  )
  testthat::expect_message(
    res_grouped <- spectra_to_queries(
      df_iso,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L,
      cv_folds = 3L,
      cv_group = "CONN",
      verbose = TRUE
    ),
    "grouped by `CONN`"
  )
  testthat::expect_identical(nrow(res_grouped), 2L)
  testthat::expect_true(all(res_grouped$cv_mcc == 0))
  testthat::expect_true(all(res_ungrouped$cv_mcc > res_grouped$cv_mcc))

  # MIADB subset CV returns bounded cv_mcc and exercises verbose + ungrouped
  testthat::expect_message(
    res_sub_cv <- spectra_to_queries(
      make_miadb_subset(),
      export = NULL,
      ions_max = 3L,
      cv_folds = 3L,
      verbose = TRUE
    ),
    "Running 3-fold cross-validation\\."
  )
  testthat::expect_identical(
    colnames(res_sub_cv),
    c("skeleton", "mcc", "combined_ions", "massql", "cv_mcc")
  )
  testthat::expect_identical(nrow(res_sub_cv), 3L)
  testthat::expect_true(all(is.finite(res_sub_cv$cv_mcc)))
  testthat::expect_true(all(res_sub_cv$cv_mcc >= -1 & res_sub_cv$cv_mcc <= 1))

  # Fold skip when test split is empty (fewer groups than cv_folds)
  res_skip <- compute_cv_mcc(
    mia_spectra = Spectra::Spectra(df_iso[1:4, ]),
    target_skeletons = "A",
    cv_folds = 3L,
    cv_group = "CONN",
    dalton = 0.01,
    decimals = 4L,
    intensity_min = 0.0,
    ions_max = 2L,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ppm = 0.0,
    mcc_min = 0.0,
    precision_min = 0.0,
    recall_min = 0.0,
    zero_val = 0.0,
    mrmr_redundancy_weight = 0.3
  )
  testthat::expect_identical(res_skip, 0)

  # Direct ungrouped compute_cv_mcc() delegates to cross_validate_rules()
  res_ug_direct <- compute_cv_mcc(
    mia_spectra = Spectra::Spectra(df_iso),
    target_skeletons = c("A", "B"),
    cv_folds = 3L,
    cv_group = NULL,
    dalton = 0.01,
    decimals = 4L,
    intensity_min = 0.0,
    ions_max = 2L,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ppm = 0.0,
    mcc_min = 0.0,
    precision_min = 0.0,
    recall_min = 0.0,
    zero_val = 0.0,
    mrmr_redundancy_weight = 0.3
  )
  testthat::expect_identical(res_ug_direct, res_ungrouped$cv_mcc)
})

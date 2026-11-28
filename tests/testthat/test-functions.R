testthat::test_that("canonical_ion_conjunction sorts and deduplicates", {
  testthat::expect_identical(canonical_ion_conjunction(character(0)), "")
  testthat::expect_identical(canonical_ion_conjunction(c("", NA)), "")
  testthat::expect_identical(canonical_ion_conjunction("100_frag"), "100_frag")
  testthat::expect_identical(canonical_ion_conjunction("50_nl"), "50_nl")
  # Numeric (not lexicographic) order, fragments before neutral losses
  testthat::expect_identical(
    canonical_ion_conjunction(c(
      "200_frag",
      "50_nl",
      "100_frag",
      "5_frag",
      "20_nl",
      "5_nl",
      "100_frag"
    )),
    "5_frag & 100_frag & 200_frag & 5_nl & 20_nl & 50_nl"
  )
  for (bad in c("100_fragment", "abc_frag", "Inf_nl", "0_frag", "-5_nl")) {
    testthat::expect_error(
      canonical_ion_conjunction(c(bad, "100_frag")),
      class = "stq_input_error"
    )
  }
})

testthat::test_that("to_massql distributes, absorbs, and formats queries", {
  # Absorption A | (A & B) = A
  testthat::expect_identical(
    to_massql(
      "(100_frag & 200_frag) | 100_frag | (100_frag & 300_frag)",
      dalton = 0.01,
      ppm = 0
    ),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01"
  )
  # Strict superset clause absorbed; remaining clauses share a common factor
  testthat::expect_identical(
    to_massql(
      paste(
        "(100_frag & 200_frag) | (100_frag & 300_frag) |",
        "(100_frag & 200_frag & 300_frag)"
      ),
      dalton = 0.01,
      ppm = 0
    ),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01 AND ",
      "MS2PROD=(200 OR 300):TOLERANCEMZ=0.01"
    )
  )
  # Duplicate clauses in different order collapse
  testthat::expect_identical(
    to_massql("(300_frag & 400_frag) | (400_frag & 300_frag)", 0.01, 0),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=300:TOLERANCEMZ=0.01 AND ",
      "MS2PROD=400:TOLERANCEMZ=0.01"
    )
  )

  # to_massql translations, precedence, and tolerance qualifier rules
  testthat::expect_identical(to_massql(character(0)), character(0))
  testthat::expect_identical(
    to_massql("100_frag & 50_nl", dalton = 0.01, ppm = 30, intensity_min = 5),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013:INTENSITYPERCENT=5 AND ",
      "MS2NL=50:TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
    )
  )
  testthat::expect_identical(
    to_massql("100_frag", dalton = 0.01, ppm = 0),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01"
  )
  testthat::expect_identical(
    to_massql("100_frag & 50_nl", dalton = 0, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEPPM=30 AND ",
      "MS2NL=50:TOLERANCEPPM=30"
    )
  )
  testthat::expect_identical(
    to_massql("100_frag", dalton = 0, ppm = 0),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0"
  )
  testthat::expect_identical(
    to_massql(list(c("200_frag", "100_frag")), dalton = 0.02, ppm = 10),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.021 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.022"
    )
  )
  testthat::expect_identical(
    to_massql(list("100_frag & 50_nl"), dalton = 0.01, ppm = 30),
    to_massql(list(c("100_frag", "50_nl")), dalton = 0.01, ppm = 30)
  )
  expected_or_prod <- paste0(
    "QUERY scaninfo(MS2DATA) WHERE ",
    "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
    "MS2PROD=(200 OR 300):TOLERANCEMZ=0.019"
  )
  testthat::expect_identical(
    to_massql("100_frag & (200_frag | 300_frag)", dalton = 0.01, ppm = 30),
    expected_or_prod
  )
  testthat::expect_identical(
    to_massql("(200_frag | 300_frag) & 100_frag", dalton = 0.01, ppm = 30),
    expected_or_prod
  )
  testthat::expect_identical(
    to_massql("100_frag & (50_nl | 60_nl)", dalton = 0.01, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2NL=(50 OR 60):TOLERANCEMZ=0.01"
    )
  )
  testthat::expect_identical(
    to_massql("100_frag & 200_frag | 300_frag", dalton = 0.01, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.016 ; ",
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=300:TOLERANCEMZ=0.019"
    )
  )
  testthat::expect_identical(
    to_massql(
      "(100_frag | 200_frag) & (300_frag | 400_frag)",
      dalton = 0.01,
      ppm = 0
    ),
    paste(
      "QUERY scaninfo(MS2DATA) WHERE",
      c(
        "MS2PROD=100:TOLERANCEMZ=0.01 AND MS2PROD=300:TOLERANCEMZ=0.01",
        "MS2PROD=100:TOLERANCEMZ=0.01 AND MS2PROD=400:TOLERANCEMZ=0.01",
        "MS2PROD=200:TOLERANCEMZ=0.01 AND MS2PROD=300:TOLERANCEMZ=0.01",
        "MS2PROD=200:TOLERANCEMZ=0.01 AND MS2PROD=400:TOLERANCEMZ=0.01"
      ),
      collapse = " ; "
    )
  )
  testthat::expect_identical(
    to_massql(
      "100_frag & ((200_frag & 50_nl) | 300_frag)",
      dalton = 0.01,
      ppm = 30
    ),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.016 AND ",
      "MS2NL=50:TOLERANCEMZ=0.01 ; ",
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2PROD=300:TOLERANCEMZ=0.019"
    )
  )
  testthat::expect_identical(
    to_massql("(100_frag & 200_frag) | 50_nl", dalton = 0.01, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.016 ; ",
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2NL=50:TOLERANCEMZ=0.01"
    )
  )
  bad_massql_args <- list(
    list("100_frag", dalton = -0.01),
    list("100_frag", ppm = -1),
    list("100_frag", intensity_min = -1),
    list("100_frag", intensity_min = 101),
    list("(100_frag")
  )
  for (args in bad_massql_args) {
    testthat::expect_error(
      do.call(to_massql, args),
      class = "stq_input_error"
    )
  }
})

testthat::test_that("create_dir creates target directories", {
  tmp_base <- file.path(tempdir(), paste0("stq_test_", Sys.getpid()))
  on.exit(unlink(tmp_base, recursive = TRUE), add = TRUE)

  dir_target <- file.path(tmp_base, "a.b", "sub")
  testthat::expect_message(
    vis_dir <- withVisible(create_dir(dir_target)),
    "Directory .* created\\."
  )
  testthat::expect_false(vis_dir$visible)
  testthat::expect_identical(vis_dir$value, dir_target)
  testthat::expect_true(dir.exists(dir_target))

  # Second call on existing directory emits no message
  testthat::expect_no_message(
    testthat::expect_no_warning(create_dir(dir_target))
  )
})

testthat::test_that("filter_matrix and normalize_peaks handle boundaries", {
  mat <- matrix(
    c(1, 0, -5, 1, 2, 0, 1, 2, 3),
    nrow = 3L,
    dimnames = list(c("A", "B", "C"), c("100", "200", "300"))
  )
  # Column "100" has only 1 strictly positive value (0 and -5 are not > 0)
  filtered_2 <- filter_matrix(mat, n = 2L)
  testthat::expect_identical(colnames(filtered_2), c("200", "300"))
  testthat::expect_identical(dim(filtered_2), c(3L, 2L))

  filtered_3 <- filter_matrix(mat, n = 3L)
  testthat::expect_identical(colnames(filtered_3), "300")
  testthat::expect_identical(dim(filtered_3), c(3L, 1L))

  filtered_4 <- filter_matrix(mat, n = 4L)
  testthat::expect_identical(dim(filtered_4), c(3L, 0L))
  testthat::expect_identical(rownames(filtered_4), c("A", "B", "C"))

  norm_fn <- normalize_peaks()
  pks <- cbind(mz = c(100, 200), intensity = c(25, 50))
  res <- testthat::expect_no_warning(norm_fn(pks))
  testthat::expect_equal(res[, 1L], c(100, 200), tolerance = 1e-12)
  testthat::expect_equal(res[, 2L], c(50, 100), tolerance = 1e-12)
  # Idempotence: normalizing an already-normalized peak matrix is a no-op
  testthat::expect_identical(norm_fn(res), res)

  empty_pks <- matrix(numeric(0), nrow = 0L, ncol = 2L)
  testthat::expect_no_warning(
    testthat::expect_identical(norm_fn(empty_pks), empty_pks)
  )

  zero_pks <- cbind(mz = c(100, 200), intensity = c(0, 0))
  testthat::expect_identical(norm_fn(zero_pks), zero_pks)

  neg_pks <- cbind(mz = c(100, 200), intensity = c(-10, -5))
  testthat::expect_identical(norm_fn(neg_pks), neg_pks)
})

testthat::test_that("spectra conversion and matrix helpers round-trip", {
  sub_df <- load_miadb_df()[3:12, ]
  sp <- Spectra::Spectra(sub_df)
  rownames(sp@backend@spectraData) <- paste0("custom_", seq_along(sp))
  testthat::expect_s4_class(sp, "Spectra")
  testthat::expect_identical(length(sp), 10L)

  roundtrip_df <- spectra_to_df(sp)
  testthat::expect_identical(nrow(roundtrip_df), 10L)
  testthat::expect_identical(.row_names_info(roundtrip_df, type = 1L), -10L)
  testthat::expect_equal(roundtrip_df$mz, sub_df$mz)
  testthat::expect_equal(roundtrip_df$intensity, sub_df$intensity)

  sp_harm <- harmonize_mzs(sp, dalton = 0.01, ppm = 30)
  testthat::expect_s4_class(sp_harm, "Spectra")

  sp_bin_sparse <- Spectra::bin(sp_harm, binSize = 0.01, zero.rm = TRUE) |>
    Spectra::applyProcessing()
  sp_bin_dense <- Spectra::bin(sp_harm, binSize = 0.01, zero.rm = FALSE) |>
    Spectra::applyProcessing()

  m_sparse <- create_matrix(sp_bin_sparse, name = sp_bin_sparse$SKELETON)
  m_dense <- create_matrix(sp_bin_dense, name = sp_bin_dense$SKELETON)
  testthat::expect_equal(m_sparse, m_dense)

  m_filt <- filter_matrix(m_sparse, n = 2L)
  m_fixed <- refine_feature_mzs(
    m_filt,
    spectra = sp_harm,
    dalton = 0.01,
    ppm = 30,
    decimals = 4L
  )
  testthat::expect_identical(nrow(m_fixed), 10L)
  testthat::expect_true(ncol(m_fixed) <= ncol(m_filt))
})

testthat::test_that("create_matrix handles empty, fast, and sparse paths", {
  # 0 spectra
  mat_0 <- create_matrix(Spectra::Spectra(), name = character(0))
  testthat::expect_identical(dim(mat_0), c(0L, 0L))

  # Spectra with 0 peaks
  df_no_pks <- make_spectra_df(
    c("A", "B"),
    list(numeric(0), numeric(0))
  )
  mat_no_pks <- create_matrix(
    Spectra::Spectra(df_no_pks),
    name = c("A", "B")
  )
  testthat::expect_identical(dim(mat_no_pks), c(2L, 0L))
  testthat::expect_identical(rownames(mat_no_pks), c("A", "B"))

  # Mix of non-empty and empty spectra (all(lens == 0L) vs any(lens == 0L))
  df_one_empty <- make_spectra_df(
    c("A", "B"),
    list(c(100, 200), numeric(0)),
    list(c(10, 20), numeric(0))
  )
  mat_one_empty <- create_matrix(
    Spectra::Spectra(df_one_empty),
    name = c("A", "B")
  )
  testthat::expect_identical(
    mat_one_empty,
    matrix(
      c(10, 0, 20, 0),
      nrow = 2L,
      ncol = 2L,
      dimnames = list(c("A", "B"), c("100", "200"))
    )
  )

  # Fast path (shared sorted m/z grid) drops all-zero columns
  df_same <- make_spectra_df(
    c("S1", "S2"),
    list(c(100, 200), c(100, 200)),
    list(c(0, 10), c(0, 20))
  )
  testthat::expect_identical(
    create_matrix(Spectra::Spectra(df_same), name = c("S1", "S2")),
    matrix(
      c(10, 20),
      nrow = 2L,
      ncol = 1L,
      dimnames = list(c("S1", "S2"), "200")
    )
  )

  # Middle-spectrum grid difference (sparse path)
  df_mid_diff <- make_spectra_df(
    c("S1", "S2", "S3"),
    list(c(100, 200), c(100, 300), c(100, 200)),
    list(c(10, 20), c(30, 40), c(50, 60))
  )
  sp_mid_diff <- Spectra::Spectra(df_mid_diff)

  mat_mid <- create_matrix(
    sp_mid_diff,
    name = df_mid_diff$SKELETON
  )
  expected_mid <- matrix(
    c(
      10,
      30,
      50,
      20,
      0,
      60,
      0,
      40,
      0
    ),
    nrow = 3L,
    ncol = 3L,
    dimnames = list(c("S1", "S2", "S3"), c("100", "200", "300"))
  )
  testthat::expect_identical(mat_mid, expected_mid)
})

testthat::test_that("harmonize_mzs and refine_feature_mzs respect tolerances", {
  # Spectra with 0 peaks across all spectra (n_avg == 0L)
  df_empty_pks <- make_spectra_df(
    c("A", "B"),
    list(numeric(0), numeric(0))
  )
  sp_empty_pks <- Spectra::Spectra(df_empty_pks)
  testthat::expect_identical(
    Spectra::mz(harmonize_mzs(sp_empty_pks, dalton = 0.01, ppm = 30)),
    Spectra::mz(sp_empty_pks)
  )

  # Left vs right neighbor selection and exact binary dalton + ppm boundary
  df_h <- make_spectra_df(
    c("A", "B", "C"),
    list(
      c(50.0, 99.875, 1000.000, 2000.000),
      c(50.0, 100.125, 1000.500, 2000.750),
      numeric(0)
    ),
    list(c(10, 20, 30, 40), c(10, 20, 30, 40), numeric(0))
  )
  sp_h <- harmonize_mzs(Spectra::Spectra(df_h), dalton = 0.25, ppm = 500)
  mzs_h <- as.list(Spectra::mz(sp_h))
  # With dalton = 0.25, ppm = 500:
  # - 99.875 and 100.125 average to 100.0 (diff 0.125 <= 0.30)
  # - 1000.000 and 1000.500 average to 1000.250 (diff 0.25 <= 0.750125)
  # - 2000.000 and 2000.750 average to 2000.375 (diff 0.375 <= 1.2501875)
  testthat::expect_equal(
    mzs_h[[1L]],
    c(50.0, 100.0, 1000.25, 2000.375),
    tolerance = 1e-10
  )
  testthat::expect_equal(
    mzs_h[[2L]],
    c(50.0, 100.0, 1000.25, 2000.375),
    tolerance = 1e-10
  )
  testthat::expect_identical(mzs_h[[3L]], numeric(0))

  # refine_feature_mzs: 0-column input
  mat_0col <- matrix(
    0,
    nrow = 2L,
    ncol = 0L,
    dimnames = list(c("A", "B"), NULL)
  )
  testthat::expect_identical(
    refine_feature_mzs(mat_0col, sp_h, dalton = 0.01, ppm = 30, decimals = 2L),
    mat_0col
  )

  # refine_feature_mzs: fast path + exact binary tolerance boundary
  df_orig <- make_spectra_df(
    "A",
    list(c(100.5, 200.125)),
    list(c(50, 100))
  )
  sp_orig <- Spectra::Spectra(df_orig)

  feat_unique <- matrix(
    c(10, 20, 30, 40),
    nrow = 2L,
    ncol = 2L,
    dimnames = list(c("S1", "S2"), c("100.00", "200.00"))
  )
  fixed_unique <- refine_feature_mzs(
    feat_unique,
    spectra = sp_orig,
    dalton = 0.5,
    ppm = 0,
    decimals = 3L
  )
  testthat::expect_identical(colnames(fixed_unique), c("100.5", "200.125"))
  testthat::expect_identical(as.vector(fixed_unique), c(10, 20, 30, 40))

  # refine_feature_mzs: columns rounding to the same value are merged
  feat_dup <- matrix(
    c(1, 2, 3, 4, 5, 6),
    nrow = 2L,
    ncol = 3L,
    dimnames = list(c("S1", "S2"), c("100.001", "100.004", "300.5"))
  )
  fixed_dup <- refine_feature_mzs(
    feat_dup,
    spectra = sp_orig,
    dalton = 0.01,
    ppm = 0,
    decimals = 2L
  )
  testthat::expect_identical(colnames(fixed_dup), c("100", "300.5"))
  testthat::expect_identical(
    fixed_dup,
    matrix(
      c(4, 6, 5, 6),
      nrow = 2L,
      ncol = 2L,
      dimnames = list(c("S1", "S2"), c("100", "300.5"))
    )
  )
})

testthat::test_that("query matching helpers work across all branches", {
  # prepare_query_data with non-finite m/z values and "+" in SKELETON
  df_qd <- make_spectra_df(
    c("SkelA+SkelB", "SkelC"),
    list(c(100.0, 150.0), c(Inf, 250.0)),
    list(c(50.0, 100.0), c(50.0, 100.0)),
    precursorMz = c(200.0, 300.0)
  )
  sp_qd <- Spectra::Spectra(df_qd)
  prep <- prepare_query_data(sp_qd)
  testthat::expect_identical(prep$mz, list(c(100.0, 150.0), 250.0))
  testthat::expect_identical(prep$precursor_mz, c(200.0, 300.0))
  testthat::expect_identical(prep$skeleton, c("SkelA.SkelB", "SkelC"))

  # prepare_query_data with intensity_min filtering and edge cases
  df_int <- make_spectra_df(
    c("A", "B", "C", "D"),
    list(numeric(0), c(100.0, Inf), c(100.0, 200.0), c(100.0, 200.0)),
    list(numeric(0), c(NaN, 100.0), c(0.0, 0.0), c(10.0, 100.0)),
    precursorMz = c(300.0, 300.0, 300.0, 300.0)
  )
  prep_int <- prepare_query_data(Spectra::Spectra(df_int), intensity_min = 50)
  testthat::expect_identical(
    prep_int$mz,
    list(numeric(0), numeric(0), numeric(0), 200.0)
  )

  # precompute_ion_hits: non-finite precursor, NL bounds, and malformed tokens
  all_mz <- list(c(100.0, 150.0), c(0.0, 100.0, 200.0), c(250.0), numeric(0))
  prec_mz <- c(Inf, 250.0, 300.0, 250.0)
  valid_ps <- is.finite(prec_mz) & (lengths(all_mz) > 0L)
  for (bad in c("bad_ion", "Inf_frag", "100_fragment")) {
    testthat::expect_error(
      precompute_ion_hits(bad, all_mz, prec_mz, valid_ps, 0.01, 10),
      class = "stq_input_error"
    )
  }
  pre <- list(
    hits = precompute_ion_hits(
      unique_ions = c("100_frag", "50_nl", "300_nl", "250_nl"),
      all_mz = all_mz,
      precursor_mz = prec_mz,
      valid_prec_and_spec = valid_ps,
      dalton = 0.01,
      ppm = 10
    )
  )
  testthat::expect_identical(
    names(pre$hits),
    c("100_frag", "50_nl", "300_nl", "250_nl")
  )
  testthat::expect_identical(
    pre$hits[["100_frag"]],
    c(TRUE, TRUE, FALSE, FALSE)
  )
  # 50_nl on spec 2 (250-50=200) & spec 3 (300-50=250); Inf prec skipped
  testthat::expect_identical(
    pre$hits[["50_nl"]],
    c(FALSE, TRUE, TRUE, FALSE)
  )
  # 300_nl > precursor_mz (250) and 250_nl == precursor_mz (0.0 peak) rejected
  testthat::expect_identical(pre$hits[["300_nl"]], rep(FALSE, 4L))
  testthat::expect_identical(pre$hits[["250_nl"]], rep(FALSE, 4L))
})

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
    list(zero_val = NA_real_)
  )
  for (args in bad_stq_args) {
    testthat::expect_error(
      do.call(spectra_to_queries, args),
      class = "stq_input_error"
    )
  }

  # Valid boundary values in validate_stq_inputs must succeed without error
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
    zero_val = 0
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
    zero_val = 0
  ))

  # Startup message coverage
  testthat::expect_message(
    .onAttach(NULL, "SpectraToQueries"),
    "To cite SpectraToQueries"
  )

  # Synthetic 6-spectrum dataset with distinct PRECURSOR_MZ and TITLEs:
  # SkelA: 100_frag (3/3, FP=0 -> MCC = 1.0)
  # SkelB: 150_frag (TP=2, FP=1, FN=1, TN=2) -> MCC = (4-1)/9 = 0.3333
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
  res_sp <- spectra_to_queries(
    spectra = synth_sp,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  )
  testthat::expect_identical(nrow(res_sp), 2L)
  testthat::expect_equal(
    res_sp$mcc,
    c(1.0, round(1 / 3, 4L)),
    tolerance = 1e-12
  )

  # Write synthetic dataset to temporary MGF file and load via file path branch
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

  # All columns filtered by high zero_val + empty export file written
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

testthat::test_that("pipeline functions handle empty and filtered-out inputs", {
  sp_empty <- Spectra::Spectra()
  testthat::expect_s4_class(
    harmonize_mzs(sp_empty, dalton = 0.01, ppm = 30),
    "Spectra"
  )
  mat_one <- matrix(
    1,
    nrow = 1L,
    ncol = 1L,
    dimnames = list("S1", "100.12345")
  )
  fixed_empty <- refine_feature_mzs(
    mat_one,
    spectra = sp_empty,
    dalton = 0.01,
    ppm = 30,
    decimals = 2L
  )
  testthat::expect_identical(colnames(fixed_empty), "100.12")

  sub_df <- load_miadb_df()[1:10, ]
  expected_empty <- data.frame(
    skeleton = character(0),
    mcc = numeric(0),
    combined_ions = character(0),
    massql = character(0),
    stringsAsFactors = FALSE
  )
  res_no_skel <- spectra_to_queries(
    sub_df,
    export = NULL,
    n_skel_min = 100L
  )
  testthat::expect_identical(res_no_skel, expected_empty)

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
  testthat::expect_identical(res_no_peaks, expected_empty)
})

testthat::test_that("extracted pipeline helpers handle boundaries and ties", {
  # parse_query_ions
  parsed <- parse_query_ions(c("100.5_frag", "", NA, "50.25_nl"))
  testthat::expect_identical(parsed$frags, 100.5)
  testthat::expect_identical(parsed$nls, 50.25)
  parsed_empty <- parse_query_ions(character(0))
  testthat::expect_identical(parsed_empty$frags, numeric(0))
  testthat::expect_identical(parsed_empty$nls, numeric(0))

  # extract_candidate_ions:
  # 4 spectra total: 2 in G+1 ("G.1"), 2 in G2
  # - "100_frag": in all 4 spectra -> denom_sq == 0 (tn + fn_ == 0) -> mcc = 0
  #   for G.1: precision = 0.5, recall = 1.0 (diagnostic!)
  # - "200_frag": in 1 G.1 spectrum and 1 G2 spectrum -> precision = 0.5,
  #   recall = 0.5, tp=1, fp=1, fn=1, tn=1 -> mcc = 0.0
  # - "300_frag": in 1 G.1 spectrum and 1 G2 spectrum -> mcc = 0.0
  mat_cand <- matrix(
    c(
      10,
      10,
      10,
      10,
      10,
      0,
      10,
      0,
      0,
      10,
      0,
      10
    ),
    nrow = 4L,
    ncol = 3L,
    dimnames = list(
      c("G+1", "G+1", "G2", "G2"),
      c("100_frag", "200_frag", "300_frag")
    )
  )
  cand <- suppressMessages(extract_candidate_ions(
    merged_mat = mat_cand,
    total_spectra = 4,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ions_max = 1L,
    precision_min = 0.5,
    recall_min = 0.5,
    mcc_min = 0.0
  ))
  # ions_max = 1L slices candidate ions per group to 1 ion
  testthat::expect_identical(lengths(cand), c(G.1 = 1L, G2 = 1L))

  # Strict precision_min / recall_min filtering (> 0.5 drops 0.5)
  cand_filtered <- suppressMessages(extract_candidate_ions(
    merged_mat = mat_cand,
    total_spectra = 4,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ions_max = 5L,
    precision_min = 0.6,
    recall_min = 0.5,
    mcc_min = 0.0
  ))
  testthat::expect_identical(cand_filtered, list())

  # prune_combinations_bnb: empty list, zero spectra, and no FP drop
  bnb_empty <- prune_combinations_bnb(
    ions_list = list(),
    skeleton = c("G1", "G2"),
    hits_lookup = list("100_frag" = c(TRUE, FALSE)),
    max_ions = 2L,
    decimals = 4L
  )
  testthat::expect_identical(bnb_empty$ions, list())

  bnb_res <- prune_combinations_bnb(
    ions_list = list(Empty = character(0), G1 = c("100_frag", "200_frag")),
    skeleton = c("G1", "G1", "G2"),
    hits_lookup = list(
      "100_frag" = c(TRUE, TRUE, TRUE),
      "200_frag" = c(TRUE, TRUE, TRUE)
    ),
    max_ions = 2L,
    decimals = 4L
  )
  testthat::expect_identical(bnb_res$skeleton, c("G1", "G1"))
  testthat::expect_identical(bnb_res$ions, list("100_frag", "200_frag"))
  testthat::expect_equal(bnb_res$tp, c(2, 2))
  testthat::expect_equal(bnb_res$fp, c(1, 1))

  # summarize_best_queries: empty input + minimal best query selection + massql
  empty_sum <- summarize_best_queries(
    candidates = bnb_empty,
    skeleton_counts = table(c("G1", "G2")),
    total_spectra = 2,
    decimals = 4L
  )
  testthat::expect_identical(nrow(empty_sum), 0L)

  cands_in <- list(
    skeleton = c("SkelA", "SkelA", "SkelB"),
    ions = list(
      c("100_frag", "200_frag"),
      c("100_frag", "300_frag"),
      "400_frag"
    ),
    tp = c(2, 2, 0),
    fp = c(0, 0, 0)
  )
  skel_counts <- table(c("SkelA", "SkelA", "SkelB", "SkelB"))
  summary_df <- summarize_best_queries(
    candidates = cands_in,
    skeleton_counts = skel_counts,
    total_spectra = 4,
    decimals = 4L,
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  testthat::expect_identical(summary_df$skeleton, c("SkelA", "SkelB"))
  testthat::expect_equal(summary_df$mcc, c(1.0, 0.0))
  testthat::expect_identical(
    summary_df$combined_ions,
    c("100_frag & 200_frag", "400_frag")
  )
  testthat::expect_identical(
    summary_df$massql,
    to_massql(c("100_frag & 200_frag", "400_frag"))
  )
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
  testthat::expect_identical(res_raw$skeleton[1L], "Lapidilectine")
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

testthat::test_that("pipeline handles numeric skeletons and backends", {
  # 1. Skeletons ending in digits must not be stripped by unlist regex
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
    TITLE = paste0("T", 1:6),
    PRECURSOR_MZ = rep(300.0, 6L)
  )

  res_num <- suppressMessages(spectra_to_queries(
    df_num,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_num$skeleton), c("Skel_1", "Skel_2"))
  testthat::expect_equal(res_num$mcc, c(1.0, 1.0), tolerance = 1e-12)

  # 2. Lowercase skeleton accepted; missing SKELETON/skeleton throws error
  df_low <- df_num
  names(df_low)[names(df_low) == "SKELETON"] <- "skeleton"
  res_low <- suppressMessages(spectra_to_queries(
    df_low,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(res_low, res_num)

  df_no_skel_col <- df_num[, setdiff(names(df_num), "SKELETON"), drop = FALSE]
  testthat::expect_error(
    spectra_to_queries(df_no_skel_col, export = NULL),
    class = "stq_input_error"
  )

  # 3. Missing MGF path raises stq_file_not_found_error
  testthat::expect_error(
    spectra_to_queries(
      spectra = file.path(tempdir(), "does_not_exist_12345.mgf"),
      export = NULL
    ),
    class = "stq_file_not_found_error"
  )

  # 4. MsBackendDataFrame works in harmonize_mzs() and spectra_to_queries()
  sp_df_backend <- Spectra::Spectra(
    Spectra::backendInitialize(
      Spectra::MsBackendDataFrame(),
      data = df_num
    )
  )
  sp_df_harm <- harmonize_mzs(sp_df_backend, dalton = 0.01, ppm = 30)
  testthat::expect_s4_class(sp_df_harm, "Spectra")
  res_df_backend <- suppressMessages(spectra_to_queries(
    sp_df_backend,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(res_df_backend, res_num)

  # 5. Extensionless export path with dotted parent directory writes file
  tmp_dir <- file.path(tempdir(), paste0("stq_noext_", Sys.getpid()), "a.b")
  on.exit(unlink(dirname(tmp_dir), recursive = TRUE), add = TRUE)
  out_noext <- file.path(tmp_dir, "queries_out")
  suppressMessages(spectra_to_queries(
    df_num,
    export = out_noext,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_true(file.exists(out_noext))
  testthat::expect_false(dir.exists(out_noext))

  # 6. intensity_min filters sub-threshold peaks during query evaluation
  df_int <- make_spectra_df(
    c("A", "A", "B", "B"),
    list(
      c(100.0, 150.0),
      c(100.0, 160.0),
      c(100.0, 200.0),
      c(100.0, 200.0)
    ),
    list(c(100.0, 50.0), c(100.0, 50.0), c(1.0, 100.0), c(1.0, 100.0)),
    TITLE = paste0("I", 1:4),
    PRECURSOR_MZ = rep(300.0, 4L)
  )
  res_int <- suppressMessages(spectra_to_queries(
    df_int,
    export = NULL,
    intensity_min = 50,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_int$skeleton), c("A", "B"))
  testthat::expect_equal(res_int$mcc, c(1.0, 1.0), tolerance = 1e-12)

  # 7. msLevel != 2 and NA/empty SKELETON excluded before total_spectra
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
  res_mixed <- suppressMessages(spectra_to_queries(
    df_mixed,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_equal(res_mixed$mcc, c(1.0, 1.0), tolerance = 1e-12)

  # All spectra filtered out by msLevel/SKELETON returns empty result cleanly
  df_all_bad <- df_mixed[1:3, ]
  out_empty_ms1 <- file.path(tmp_dir, "empty_ms1.tsv")
  res_all_bad <- suppressMessages(spectra_to_queries(
    df_all_bad,
    export = out_empty_ms1,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(nrow(res_all_bad), 0L)
  testthat::expect_true(file.exists(out_empty_ms1))

  # Collision warning when '+' -> '.' maps distinct skeletons together
  df_col <- df_num
  df_col$SKELETON <- c("A+B", "A+B", "A+B", "A.B", "A.B", "A.B")
  testthat::expect_warning(
    suppressMessages(spectra_to_queries(
      df_col,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L
    )),
    "collide"
  )

  # 8. create_matrix accumulates duplicate m/z intensities in sparse path
  df_dup_mz <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 100.0, 200.0), c(100.0, 300.0)),
    list(c(10.0, 25.0, 50.0), c(5.0, 10.0))
  )
  mat_dup_mz <- create_matrix(
    Spectra::Spectra(df_dup_mz),
    name = c("A", "B")
  )
  testthat::expect_identical(mat_dup_mz["A", "100"], 35.0)
})

testthat::test_that("spectra_to_queries works when TITLE is absent", {
  df_no_title <- make_spectra_df(
    c("SkelA", "SkelA", "SkelB", "SkelB"),
    list(
      c(100.0, 150.0),
      c(100.0, 160.0),
      c(200.0, 250.0),
      c(200.0, 260.0)
    ),
    list(c(80, 100), c(70, 100), c(90, 100), c(85, 100)),
    precursorMz = c(300.0, 300.0, 300.0, 300.0)
  )
  res <- suppressMessages(spectra_to_queries(
    spectra = df_no_title,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(res$skeleton, c("SkelA", "SkelB"))
  testthat::expect_equal(res$mcc, c(1.0, 1.0), tolerance = 1e-12)
  testthat::expect_identical(res$combined_ions, c("100_frag", "200_frag"))
})

testthat::test_that("preprocess_spectra keeps spectra with missing TITLE", {
  sp <- Spectra::Spectra(make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(100.0, 150.0), c(100.0, 160.0), c(200.0, 250.0), c(200.0, 260.0)),
    TITLE = c("t1", NA, "t1", NA),
    precursorMz = rep(300.0, 4L)
  ))
  out <- preprocess_spectra(sp, dalton = 0.01, ppm = 30, intensity_min = 0)
  # "t1" spectra are merged; each NA-TITLE spectrum stays a separate spectrum
  testthat::expect_identical(length(out), 3L)
  testthat::expect_setequal(out$SKELETON, c("A", "A", "B"))
})

testthat::test_that("to_massql rejects malformed ion tokens", {
  for (q in c("bad_ion", "100_fragment", "100_frag & junk", "abc_frag")) {
    testthat::expect_error(to_massql(q), class = "stq_input_error")
  }
  testthat::expect_error(
    to_massql(list(c("100_frag", "junk"))),
    class = "stq_input_error"
  )
  testthat::expect_identical(to_massql(c("", NA_character_)), c("", ""))
})

testthat::test_that("MS2PROD TOLERANCEMZ contains the internal match window", {
  # 0.01 + 108.0804 * 30 / 1e6 = 0.013242412 Da; 6-decimal emission rounds up
  testthat::expect_identical(
    to_massql("108.0804_frag", dalton = 0.01, ppm = 30),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=108.0804:TOLERANCEMZ=0.013243"
  )
  # Exact 6-decimal windows are emitted unchanged
  testthat::expect_identical(
    to_massql("100_frag", dalton = 0.01, ppm = 30),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.013"
  )
  set.seed(1L)
  mzs <- round(stats::runif(200L, 50, 2000), 4L)
  tols <- vapply(
    mzs,
    function(mz) {
      q <- to_massql(paste0(mz, "_frag"), dalton = 0.01, ppm = 30)
      as.numeric(sub(".*TOLERANCEMZ=", "", q))
    },
    numeric(1L)
  )
  exact <- 0.01 + mzs * 30 / 1e6
  testthat::expect_true(all(tols >= exact - 1e-12))
  testthat::expect_true(all(tols - exact < 1e-6))
})

testthat::test_that("count arguments must be whole numbers", {
  for (args in list(
    list(ions_max = 2.5),
    list(n_skel_min = 1.5),
    list(n_spec_min = 2.2),
    list(decimals = 3.5)
  )) {
    testthat::expect_error(
      do.call(spectra_to_queries, c(list(export = NULL), args)),
      class = "stq_input_error"
    )
  }
})

testthat::test_that("calc_mcc_vec matches hand-computed confusion matrices", {
  # (tp, fp, n_pos, total) -> MCC computed by hand from TP, FP, FN, TN
  # TP=3 FP=0 FN=0 TN=3: (9 - 0) / sqrt(3 * 3 * 3 * 3) = 1
  # TP=2 FP=1 FN=1 TN=2: (4 - 1) / sqrt(3 * 3 * 3 * 3) = 1/3
  # TP=0 FP=3 FN=3 TN=0: (0 - 9) / 9 = -1
  # TP=4 FP=2 FN=1 TN=13: (52 - 2) / sqrt(6 * 5 * 15 * 14) = 50 / sqrt(6300)
  testthat::expect_equal(
    calc_mcc_vec(
      tp = c(3, 2, 0, 4),
      fp = c(0, 1, 3, 2),
      n_pos = c(3, 3, 3, 5),
      total_spectra = c(6, 6, 6, 20)
    ),
    c(1, 1 / 3, -1, 50 / sqrt(6300)),
    tolerance = 1e-12
  )
  # Zero denominator (no predicted positives, or one class only) -> 0
  testthat::expect_identical(calc_mcc_vec(0, 0, 3, 6), 0)
  testthat::expect_identical(calc_mcc_vec(3, 0, 3, 3), 0)
})

testthat::test_that("branch-and-bound selection equals exhaustive search", {
  mcc_oracle <- function(tp, fp, p, n) {
    fn <- p - tp
    tn <- n - p - fp
    d <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if (d == 0) 0 else (tp * tn - fp * fn) / d
  }
  set.seed(42L)
  for (iter in seq_len(150L)) {
    n_spec <- 14L
    m <- sample(2:6, 1L)
    max_ions <- sample(1:4, 1L)
    skeleton <- sample(c("G1", "G2", "G3"), n_spec, replace = TRUE)
    skeleton[1:2] <- "G1"
    ions <- sprintf("%d_frag", seq_len(m) * 100L)
    hits <- stats::setNames(
      lapply(ions, function(i) stats::runif(n_spec) < 0.6),
      ions
    )
    p <- sum(skeleton == "G1")

    best <- c(mcc = -Inf, n_ions = Inf)
    for (k in seq_len(min(m, max_ions))) {
      for (cmb in utils::combn(m, k, simplify = FALSE)) {
        v <- Reduce(`&`, hits[cmb])
        tp <- sum(v & skeleton == "G1")
        if (tp == 0L) {
          next
        }
        mcc <- round(mcc_oracle(tp, sum(v & skeleton != "G1"), p, n_spec), 4L)
        if (
          mcc > best[["mcc"]] || (mcc == best[["mcc"]] && k < best[["n_ions"]])
        ) {
          best <- c(mcc = mcc, n_ions = k)
        }
      }
    }

    cands <- prune_combinations_bnb(
      ions_list = list(G1 = ions),
      skeleton = skeleton,
      hits_lookup = hits,
      max_ions = max_ions,
      decimals = 4L
    )
    res <- summarize_best_queries(
      candidates = cands,
      skeleton_counts = table(skeleton),
      total_spectra = n_spec,
      decimals = 4L,
      dalton = 0.01,
      ppm = 0,
      intensity_min = 0
    )
    if (is.infinite(best[["mcc"]])) {
      testthat::expect_identical(nrow(res), 0L)
      next
    }
    testthat::expect_equal(res$mcc, best[["mcc"]], tolerance = 1e-12)
    testthat::expect_identical(
      length(strsplit(res$combined_ions, " & ", fixed = TRUE)[[1L]]),
      as.integer(best[["n_ions"]])
    )
  }
})

testthat::test_that("spectra_to_queries is invariant to spectrum order", {
  sub_df <- make_miadb_subset()
  run <- function(df) {
    suppressMessages(spectra_to_queries(df, export = NULL, ions_max = 3L))
  }
  set.seed(7L)
  testthat::expect_identical(run(sub_df[sample(nrow(sub_df)), ]), run(sub_df))
})

testthat::test_that("neutral-loss hits use the tolerance emitted to MassQL", {
  # Precursor 300, loss 100 -> fragment target 200
  all_mz <- list(200.0125, 200.008, 200.004, 200.002)
  prec <- rep(300.0, 4L)
  ok <- rep(TRUE, 4L)
  # dalton > 0: MS2NL TOLERANCEMZ=dalton, no ppm term (0.0125 > 0.01)
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0.01, ppm = 30),
    list("100_nl" = c(FALSE, TRUE, TRUE, TRUE))
  )
  # dalton == 0: MS2NL TOLERANCEPPM, applied to the loss (100 * 30e-6 = 0.003)
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0, ppm = 30),
    list("100_nl" = c(FALSE, FALSE, FALSE, TRUE))
  )
  testthat::expect_identical(
    to_massql("100_nl", dalton = 0.01, ppm = 30),
    "QUERY scaninfo(MS2DATA) WHERE MS2NL=100:TOLERANCEMZ=0.01"
  )
})

testthat::test_that("intensity filter matches MassQL INTENSITYPERCENT", {
  # Relative intensities 25, 50, 100 (%)
  sp <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 200.0, 300.0)),
    list(c(25.0, 50.0, 100.0)),
    precursorMz = 400.0
  ))
  # MassQL keeps peaks strictly above the threshold
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 50)$mz,
    list(300.0)
  )
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 25)$mz,
    list(c(200.0, 300.0))
  )
  # MassQL caps INTENSITYPERCENT at 99%, so the base peak always passes
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 100)$mz,
    list(300.0)
  )
})

testthat::test_that("SKELETON labels are trimmed before grouping", {
  df <- make_spectra_df(
    c("A", " A", "A ", "B", "B", "B"),
    list(100, 100, 100, 200, 200, 200),
    precursorMz = rep(300.0, 6L)
  )
  res <- suppressMessages(spectra_to_queries(
    df,
    export = NULL,
    n_skel_min = 3L,
    n_spec_min = 3L
  ))
  testthat::expect_setequal(res$skeleton, c("A", "B"))
  testthat::expect_equal(res$mcc, c(1, 1), tolerance = 1e-12)
})

testthat::test_that("extract_feature_matrix drops non-positive rounded ions and avoids scientific notation", {
  # F-NEW-01: dalton = 0, ppm = 0 retains near-precursor peaks -> 0_nl
  res_zero_tol <- suppressMessages(spectra_to_queries(
    make_miadb_subset(),
    export = NULL,
    dalton = 0,
    ppm = 0,
    ions_max = 3L
  ))
  testthat::expect_identical(res_zero_tol, empty_query_table())

  # decimals = 0L with < 0.5 Da neutral loss rounds to 0 -> must be dropped
  df_dec0 <- make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(100.0, 299.8), c(100.0, 299.8), c(200.0, 250.0), c(200.0, 260.0)),
    list(c(80, 100), c(70, 100), c(90, 100), c(85, 100)),
    precursorMz = rep(300.0, 4L)
  )
  res_dec0 <- suppressMessages(spectra_to_queries(
    df_dec0,
    export = NULL,
    decimals = 0L,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_dec0$skeleton), c("A", "B"))
  testthat::expect_equal(res_dec0$mcc, c(1, 1), tolerance = 1e-12)
  testthat::expect_false(any(grepl(
    "\\b0_(frag|nl)\\b",
    res_dec0$combined_ions
  )))

  # 0.0 m/z peak in input spectrum -> rounded 0_frag must be dropped
  df_zmz <- make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(0.0, 100.0), c(0.0, 100.0), c(200.0, 250.0), c(200.0, 260.0)),
    list(c(80, 100), c(70, 100), c(90, 100), c(85, 100)),
    precursorMz = rep(300.0, 4L)
  )
  res_zmz <- suppressMessages(spectra_to_queries(
    df_zmz,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_zmz$skeleton), c("A", "B"))
  testthat::expect_equal(res_zmz$mcc, c(1, 1), tolerance = 1e-12)
  testthat::expect_false(any(grepl("\\b0_(frag|nl)\\b", res_zmz$combined_ions)))

  # Small positive feature (0.0001 Da) must format as 0.0001_nl, not 1e-04_nl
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
  # Partial NA / Inf / NaN precursorMz still contributes _frag ions (MCC = 1)
  for (bad_prec in c(NA_real_, Inf, NaN)) {
    df_p <- make_spectra_df(
      c("A", "A", "B", "B"),
      list(c(100, 150), c(100, 160), c(200, 250), c(200, 260)),
      list(c(80, 100), c(70, 100), c(90, 100), c(85, 100)),
      precursorMz = c(bad_prec, 300.0, bad_prec, 300.0)
    )
    res_p <- suppressMessages(spectra_to_queries(
      df_p,
      export = NULL,
      n_skel_min = 2L,
      n_spec_min = 2L
    ))
    testthat::expect_identical(sort(res_p$skeleton), c("A", "B"))
    testthat::expect_equal(res_p$mcc, c(1, 1), tolerance = 1e-12)
    testthat::expect_identical(
      sort(res_p$combined_ions),
      c("100_frag", "200_frag")
    )
  }

  # All-NA precursorMz still discovers _frag ions and skips _nl
  df_all_na <- make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(100, 150), c(100, 160), c(200, 250), c(200, 260)),
    list(c(80, 100), c(70, 100), c(90, 100), c(85, 100)),
    precursorMz = rep(NA_real_, 4L)
  )
  res_all_na <- suppressMessages(spectra_to_queries(
    df_all_na,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_all_na$skeleton), c("A", "B"))
  testthat::expect_equal(res_all_na$mcc, c(1, 1), tolerance = 1e-12)

  # normalize_peaks ignores non-finite intensities
  norm_fn <- normalize_peaks()
  na_int_pks <- cbind(mz = c(100, 150, 200), intensity = c(NA_real_, 25, 50))
  res_norm <- norm_fn(na_int_pks)
  testthat::expect_true(is.na(res_norm[1L, 2L]))
  testthat::expect_equal(res_norm[2L:3L, 2L], c(50, 100), tolerance = 1e-12)

  all_nonfin <- cbind(mz = c(100, 200), intensity = c(NA_real_, Inf))
  testthat::expect_identical(norm_fn(all_nonfin), all_nonfin)

  # harmonize_mzs ignores NA peak m/z values without error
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

  # create_matrix drops non-finite entries in both fast and sparse paths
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

  # End-to-end spectra_to_queries with NA intensity in one peak
  df_stq_na <- make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(100, 150), c(100, 160), c(200, 250), c(200, 260)),
    list(c(100, NA_real_), c(70, 100), c(90, 100), c(85, 100)),
    precursorMz = rep(300.0, 4L)
  )
  res_stq_na <- suppressMessages(spectra_to_queries(
    df_stq_na,
    export = NULL,
    n_skel_min = 2L,
    n_spec_min = 2L
  ))
  testthat::expect_identical(sort(res_stq_na$skeleton), c("A", "B"))
  testthat::expect_equal(res_stq_na$mcc, c(1, 1), tolerance = 1e-12)
})

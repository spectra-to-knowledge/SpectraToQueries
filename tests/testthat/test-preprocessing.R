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

  testthat::expect_no_message(
    testthat::expect_no_warning(create_dir(dir_target))
  )

  blocker <- file.path(tmp_base, "blocker")
  writeLines("x", blocker)
  testthat::expect_no_warning(
    testthat::expect_no_message(
      testthat::expect_error(
        create_dir(blocker),
        regexp = "Failed to create directory",
        class = "stq_input_error"
      )
    )
  )
})

testthat::test_that("filter_matrix and normalize_peaks handle boundaries", {
  mat <- matrix(
    c(1, 0, -5, 1, 2, 0, 1, 2, 3),
    nrow = 3L,
    dimnames = list(c("A", "B", "C"), c("100", "200", "300"))
  )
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
  custom_rn <- paste0("custom_", seq_len(nrow(sub_df)))
  rownames(sub_df) <- custom_rn
  sp <- Spectra::Spectra(sub_df)
  testthat::expect_identical(rownames(Spectra::spectraData(sp)), custom_rn)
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

testthat::test_that("create_matrix handles empty, fast, sparse, dup m/z", {
  mat_0 <- create_matrix(Spectra::Spectra(), name = character(0))
  testthat::expect_identical(dim(mat_0), c(0L, 0L))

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

  df_mid_diff <- make_spectra_df(
    c("S1", "S2", "S3"),
    list(c(100, 200), c(100, 300), c(100, 200)),
    list(c(10, 20), c(30, 40), c(50, 60))
  )
  mat_mid <- create_matrix(
    Spectra::Spectra(df_mid_diff),
    name = df_mid_diff$SKELETON
  )
  expected_mid <- matrix(
    c(10, 30, 50, 20, 0, 60, 0, 40, 0),
    nrow = 3L,
    ncol = 3L,
    dimnames = list(c("S1", "S2", "S3"), c("100", "200", "300"))
  )
  testthat::expect_identical(mat_mid, expected_mid)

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

  # Sparse path drops columns whose intensities sum to 0
  df_sparse_zero <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0), c(100.0, 200.0, 300.0)),
    list(c(10.0, 0.0), c(20.0, 0.0, 30.0))
  )
  mat_sparse_zero <- create_matrix(
    Spectra::Spectra(df_sparse_zero),
    name = c("A", "B")
  )
  testthat::expect_identical(colnames(mat_sparse_zero), c("100", "300"))
})

testthat::test_that("harmonize_mzs and refine_feature_mzs respect tolerances", {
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

  df_empty_pks <- make_spectra_df(
    c("A", "B"),
    list(numeric(0), numeric(0))
  )
  sp_empty_pks <- Spectra::Spectra(df_empty_pks)
  testthat::expect_identical(
    Spectra::mz(harmonize_mzs(sp_empty_pks, dalton = 0.01, ppm = 30)),
    Spectra::mz(sp_empty_pks)
  )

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

  sp_orig <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.5, 200.125)),
    list(c(50, 100))
  ))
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

testthat::test_that("refine_feature_mzs clamps negative weights and 1 peak", {
  # Negative and zero intensities both receive weight max(0, I) + 1 = 1
  sp_neg_zero <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 100.2)),
    list(c(-5.0, 0.0))
  ))
  feat_nz <- matrix(10, nrow = 1L, ncol = 1L, dimnames = list("A", "100.1"))
  res_nz <- refine_feature_mzs(
    feat_nz,
    spectra = sp_neg_zero,
    dalton = 0.25,
    ppm = 0,
    decimals = 4L
  )
  testthat::expect_identical(colnames(res_nz), "100.1")

  # Zero intensity (weight 1) + intensity 3 (weight 4): (100*1 + 100.2*4)/5
  sp_w <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 100.2)),
    list(c(0.0, 3.0))
  ))
  res_w <- refine_feature_mzs(
    feat_nz,
    spectra = sp_w,
    dalton = 0.25,
    ppm = 0,
    decimals = 4L
  )
  testthat::expect_identical(colnames(res_w), "100.16")

  # Single-peak spectra through harmonize_mzs, create_matrix, refine_feature_mzs
  sp_single <- Spectra::Spectra(make_spectra_df(
    c("A", "B"),
    list(150.1234, 150.1236),
    list(100, 100)
  ))
  sp_single_h <- harmonize_mzs(sp_single, dalton = 0.01, ppm = 30)
  m_single <- create_matrix(sp_single_h, name = sp_single_h$SKELETON)
  m_single_r <- refine_feature_mzs(
    m_single,
    spectra = sp_single_h,
    dalton = 0.01,
    ppm = 30,
    decimals = 4L
  )
  testthat::expect_identical(dim(m_single_r), c(2L, 1L))
  testthat::expect_identical(colnames(m_single_r), "150.1235")
})

testthat::test_that("preprocess_spectra keeps NA TITLE and trims labels", {
  # Within-skeleton duplicate TITLE merges; cross-skeleton/NA/blank do not
  sp <- Spectra::Spectra(make_spectra_df(
    c("A", "A", "A", "B", "B"),
    list(
      c(100.0, 150.0),
      c(100.0, 160.0),
      c(100.0, 170.0),
      c(200.0, 250.0),
      c(200.0, 260.0)
    ),
    TITLE = c("t1", "t1", NA, "t1", NA),
    precursorMz = rep(300.0, 5L)
  ))
  out <- preprocess_spectra(sp, dalton = 0.01, ppm = 30, intensity_min = 0)
  testthat::expect_identical(length(out), 4L)
  testthat::expect_setequal(out$SKELETON, c("A", "A", "B", "B"))
  testthat::expect_identical(sum(out$SKELETON == "A"), 2L)
  testthat::expect_identical(sum(out$SKELETON == "B"), 2L)

  sp_blank <- Spectra::Spectra(make_spectra_df(
    c("A", "B"),
    list(100.0, 200.0),
    TITLE = c("", "  "),
    precursorMz = c(300.0, 400.0)
  ))
  out_blank <- preprocess_spectra(
    sp_blank,
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  testthat::expect_identical(length(out_blank), 2L)

  sp_no_skel <- Spectra::Spectra(data.frame(
    msLevel = c(2L, 2L),
    TITLE = c("dup", "dup"),
    precursorMz = c(300.0, 300.0),
    mz = I(list(100.0, 150.0)),
    intensity = I(list(100.0, 100.0)),
    stringsAsFactors = FALSE
  ))
  out_no_skel <- preprocess_spectra(
    sp_no_skel,
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  testthat::expect_identical(length(out_no_skel), 1L)

  sp_fac <- Spectra::Spectra(make_spectra_df(
    c("A", "A", "B", "B"),
    list(c(100.0, 150.0), c(100.0, 160.0), c(200.0, 250.0), c(200.0, 260.0)),
    TITLE = factor(c("t1", NA, "t1", NA)),
    precursorMz = rep(300.0, 4L)
  ))
  out_fac <- testthat::expect_no_warning(
    preprocess_spectra(sp_fac, dalton = 0.01, ppm = 30, intensity_min = 0)
  )
  testthat::expect_identical(length(out_fac), 4L)
  testthat::expect_setequal(out_fac$SKELETON, c("A", "A", "B", "B"))

  for (sentinel_title in c("NA:1", "\r1")) {
    sp_col <- Spectra::Spectra(make_spectra_df(
      c("A", "A", "B", "B"),
      list(
        c(100.0, 150.0),
        c(100.0, 160.0),
        c(200.0, 250.0),
        c(200.0, 260.0)
      ),
      TITLE = c(NA, sentinel_title, "dup", "dup"),
      precursorMz = rep(300.0, 4L)
    ))
    out_col <- preprocess_spectra(
      sp_col,
      dalton = 0.01,
      ppm = 30,
      intensity_min = 0
    )
    testthat::expect_identical(length(out_col), 3L)
  }

  testthat::expect_identical(
    normalize_skeleton_labels(c("  A+B ", "\tC\n", NA_character_)),
    c("A.B", "C", NA_character_)
  )
})

testthat::test_that("collapse_feature_cols matches rowsum transpose", {
  # All-zero matrix with duplicate group labels (length(nz) == 0L)
  m_zero <- matrix(
    0.0,
    nrow = 2L,
    ncol = 3L,
    dimnames = list(c("S1", "S2"), c("100.01", "100.02", "200.01"))
  )
  g_dup <- c(100, 100, 200)
  testthat::expect_identical(
    collapse_feature_cols(m_zero, g_dup),
    t(rowsum(t(m_zero), g_dup, reorder = FALSE))
  )

  # Disjoint nonzeros across duplicate columns (anyDuplicated(lin_idx) == 0L)
  m_disjoint <- matrix(
    c(10, 0, 0, 20, 30, 0),
    nrow = 2L,
    ncol = 3L,
    dimnames = list(c("S1", "S2"), c("100.01", "100.02", "200.01"))
  )
  testthat::expect_identical(
    collapse_feature_cols(m_disjoint, g_dup),
    t(rowsum(t(m_disjoint), g_dup, reorder = FALSE))
  )

  # Colliding nonzeros in the same row with both named and NULL rownames
  m_collide <- matrix(
    c(10, 5, 15, 25, 30, 0),
    nrow = 2L,
    ncol = 3L,
    dimnames = list(c("S1", "S2"), c("100.01", "100.02", "200.01"))
  )
  testthat::expect_identical(
    collapse_feature_cols(m_collide, g_dup),
    t(rowsum(t(m_collide), g_dup, reorder = FALSE))
  )

  m_noname <- unname(m_collide)
  testthat::expect_identical(
    collapse_feature_cols(m_noname, g_dup),
    t(rowsum(t(m_noname), g_dup, reorder = FALSE))
  )

  # 3-row matrix with single nonzero and colliding columns kills ((nz-1)%%nr)
  m_single_nz <- matrix(
    c(0, 42, 0, 0, 0, 0),
    nrow = 3L,
    ncol = 2L,
    dimnames = list(c("R1", "R2", "R3"), c("100.01", "100.02"))
  )
  testthat::expect_identical(
    collapse_feature_cols(m_single_nz, c(100, 100)),
    matrix(
      c(0, 42, 0),
      nrow = 3L,
      ncol = 1L,
      dimnames = list(c("R1", "R2", "R3"), "100")
    )
  )

  m_3row <- matrix(
    c(1, 2, 3, 4, 5, 6),
    nrow = 3L,
    ncol = 2L,
    dimnames = list(c("R1", "R2", "R3"), c("100.01", "100.02"))
  )
  testthat::expect_identical(
    collapse_feature_cols(m_3row, c(100, 100)),
    matrix(
      c(5, 7, 9),
      nrow = 3L,
      ncol = 1L,
      dimnames = list(c("R1", "R2", "R3"), "100")
    )
  )
})

testthat::test_that("normalize_peaks and refine_feature_mzs edge boundaries", {
  norm_fn <- normalize_peaks()
  pk1 <- matrix(
    c(100.0, 50.0),
    nrow = 1L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  res1 <- norm_fn(pk1)
  testthat::expect_identical(unname(res1[, "intensity"]), 100.0)

  # 2-peak consensus (hi > lo) + exact closed tolerance boundary (<= vs <)
  sp2 <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 100.4)),
    list(c(100.0, 100.0))
  ))
  feat_bnd <- matrix(
    c(1, 2),
    nrow = 1L,
    ncol = 2L,
    dimnames = list("A", c("100.25", "100.650001"))
  )
  ref_bnd <- refine_feature_mzs(
    feat_bnd,
    spectra = sp2,
    dalton = 0.25,
    ppm = 0,
    decimals = 6L
  )
  testthat::expect_identical(colnames(ref_bnd), c("100.2", "100.650001"))

  # Exact binary-float boundaries at all_mzs[k] - tol and all_mzs[k] + tol
  sp_nd <- Spectra::Spectra(make_spectra_df("A", list(100.125), list(100.0)))
  feat_nd <- matrix(
    c(1, 2),
    nrow = 1L,
    ncol = 2L,
    dimnames = list("A", c("99.875", "100.375"))
  )
  ref_nd <- refine_feature_mzs(
    feat_nd,
    spectra = sp_nd,
    dalton = 0.25,
    ppm = 0,
    decimals = 4L
  )
  testthat::expect_identical(colnames(ref_nd), "100.125")
})

testthat::test_that("deisotoping guards trailing-peak OOB and edge matrices", {
  pad_fn <- pad_deisotope_sentinels(dalton = 0.01, ppm = 30)
  strip_fn <- strip_deisotope_sentinels()

  pk_empty <- matrix(
    numeric(0),
    nrow = 0L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(pad_fn(pk_empty), pk_empty)
  testthat::expect_identical(strip_fn(pk_empty), pk_empty)

  pk_one <- matrix(
    c(100.0, 50.0),
    nrow = 1L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  pk_one_pad <- pad_fn(pk_one)
  testthat::expect_identical(nrow(pk_one_pad), 3L)
  testthat::expect_true(all(pk_one_pad[2L:3L, "mz"] >= 1e5))
  testthat::expect_identical(strip_fn(pk_one), pk_one)
  testthat::expect_identical(strip_fn(pk_one_pad), pk_one)

  pk_inf_1 <- matrix(
    c(Inf, 50.0),
    nrow = 1L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(pad_fn(pk_inf_1), pk_inf_1)
  testthat::expect_identical(strip_fn(pk_inf_1), pk_inf_1)

  pk_inf_2 <- matrix(
    c(100.0, Inf, 50.0, 25.0),
    nrow = 2L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(pad_fn(pk_inf_2), pk_inf_2)
  testthat::expect_identical(strip_fn(pk_inf_2), pk_inf_2)

  pk_two <- matrix(
    c(100.0, 200.0, 50.0, 80.0, 1.0, 2.0),
    nrow = 2L,
    ncol = 3L,
    dimnames = list(NULL, c("mz", "intensity", "extra"))
  )
  pk_two_pad <- pad_fn(pk_two)
  testthat::expect_identical(nrow(pk_two_pad), 4L)
  testthat::expect_identical(strip_fn(pk_two_pad), pk_two)

  # Regression: Vincosamide.mgf 4-peak trailing [13]C1 isotope after seeding
  # and freeing 4-Vcell slots with trailing NA_real_
  sp_vinc <- Spectra::Spectra(make_spectra_df(
    skeleton = "Arboricininan+Antirhinan+Vallesiachotaman",
    mz = list(c(337.170489721, 337.328947696, 337.385098080, 338.173226858)),
    intensity = list(c(
      0.122392079216,
      0.002942337927,
      0.001822463822,
      0.006665595570
    )),
    precursorMz = 499.2101
  ))
  pool <- lapply(seq_len(20000L), function(i) c(1.0, 2.0, 3.0, NA_real_))
  rm(pool)
  invisible(gc())
  sp_prep <- preprocess_spectra(
    sp_vinc,
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  mzs_out <- Spectra::peaksData(sp_prep)[[1L]][, "mz"]
  testthat::expect_identical(length(mzs_out), 3L)
  testthat::expect_false(any(abs(mzs_out - 338.173226858) < 1e-4))

  # Large dalton keeps sentinel gap > tolerance so s2 stays unmerged
  pad_huge <- pad_deisotope_sentinels(dalton = 1e5, ppm = 0)(pk_one)
  testthat::expect_true(pad_huge[3L, "mz"] - pad_huge[2L, "mz"] >= 1e5 + 1000)
  sp_huge_tol <- Spectra::Spectra(make_spectra_df(
    "A",
    list(100.0),
    list(100.0),
    precursorMz = 5e5
  )) |>
    Spectra::addProcessing(pad_deisotope_sentinels(dalton = 1e5, ppm = 0)) |>
    Spectra::deisotopeSpectra(tolerance = 1e5, ppm = 0) |>
    Spectra::addProcessing(strip_deisotope_sentinels()) |>
    Spectra::applyProcessing()
  testthat::expect_identical(
    unname(Spectra::peaksData(sp_huge_tol)[[1L]][, "mz"]),
    100.0
  )

  # Overflow guard: near-double.xmax m/z must not attach Inf sentinels
  pk_xmax <- cbind(mz = 1.7976e308, intensity = 100.0)
  testthat::expect_identical(pad_fn(pk_xmax), pk_xmax)
  testthat::expect_identical(strip_fn(pad_fn(pk_xmax)), pk_xmax)
})

testthat::test_that("normalize_peaks preserves exact integers and scales", {
  norm_fn <- normalize_peaks()
  for (pct in c(29, 57, 58)) {
    for (sc in c(1e-6, 0.37, 1.0, 1e6)) {
      pk <- cbind(mz = c(100.0, 200.0), intensity = c(pct * sc, 100 * sc))
      res <- norm_fn(pk)
      testthat::expect_true(unname(res[1L, 2L]) >= pct)
      testthat::expect_equal(unname(res[1L, 2L]), pct, tolerance = 1e-12)
      testthat::expect_equal(unname(res[2L, 2L]), 100.0, tolerance = 1e-12)
    }
  }

  # Canceling signed intensities must not drop positive-peak column
  df_signed <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0), c(100.0, 200.0)),
    list(c(-10.0, 10.0), c(10.0, 10.0))
  )
  mat_signed <- create_matrix(Spectra::Spectra(df_signed), c("A", "B"))
  testthat::expect_identical(colnames(mat_signed), c("100", "200"))

  df_signed_sparse <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0), c(100.0, 200.0, 300.0)),
    list(c(-10.0, 10.0), c(10.0, 10.0, 5.0))
  )
  mat_signed_sp <- create_matrix(
    Spectra::Spectra(df_signed_sparse),
    c("A", "B")
  )
  testthat::expect_identical(colnames(mat_signed_sp), c("100", "200", "300"))
})

testthat::test_that("filter_finite_mz and preprocess_spectra clean bad m/z", {
  fmz_fn <- filter_finite_mz()

  pk_empty <- matrix(
    numeric(0),
    nrow = 0L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(fmz_fn(pk_empty), pk_empty)

  pk_clean <- matrix(
    c(100.0, 200.0, 50.0, 80.0),
    nrow = 2L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(fmz_fn(pk_clean), pk_clean)

  pk_bad <- matrix(
    c(
      200.0,
      NA_real_,
      100.0,
      Inf,
      -Inf,
      NaN,
      80.0,
      10.0,
      50.0,
      20.0,
      30.0,
      40.0
    ),
    nrow = 6L,
    ncol = 2L,
    dimnames = list(NULL, c("mz", "intensity"))
  )
  testthat::expect_identical(
    fmz_fn(pk_bad),
    matrix(
      c(100.0, 200.0, 50.0, 80.0),
      nrow = 2L,
      ncol = 2L,
      dimnames = list(NULL, c("mz", "intensity"))
    )
  )

  sp_bad <- Spectra::Spectra(make_spectra_df(
    c("A", "A", "A"),
    list(
      c(NA_real_, NaN, -Inf, Inf),
      c(200.0, NA_real_, 100.0),
      c(150.0, Inf, 100.0, NaN)
    ),
    list(
      c(50.0, 60.0, 70.0, 80.0),
      c(80.0, 10.0, 100.0),
      c(90.0, 50.0, 100.0, 20.0)
    ),
    precursorMz = rep(500.0, 3L)
  ))
  sp_clean <- preprocess_spectra(
    sp_bad,
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  testthat::expect_identical(length(sp_clean), 2L)
  pks_clean <- Spectra::peaksData(sp_clean)
  testthat::expect_identical(unname(pks_clean[[1L]][, "mz"]), c(100.0, 200.0))
  testthat::expect_identical(unname(pks_clean[[2L]][, "mz"]), c(100.0, 150.0))
})

testthat::test_that("bounded-diameter consensus aligns 100% of MIADB peaks", {
  # Single-peak edge case and exact duplicate aggregation
  sp_1 <- Spectra::Spectra(make_spectra_df("A", list(123.456), list(50.0)))
  cp_1 <- compute_consensus_peaks(sp_1, dalton = 0.01, ppm = 30)
  testthat::expect_equal(unname(cp_1[, "mz"]), 123.456, tolerance = 1e-12)
  testthat::expect_equal(unname(cp_1[, "intensity"]), 50.0, tolerance = 1e-12)

  # Separated clusters: harmonize_mzs is strictly idempotent
  df_sep <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0, 300.0), c(100.004, 200.002, 300.006)),
    list(c(10, 50, 100), c(30, 50, 100))
  )
  sp_sep_1 <- harmonize_mzs(Spectra::Spectra(df_sep), dalton = 0.01, ppm = 30)
  sp_sep_2 <- harmonize_mzs(sp_sep_1, dalton = 0.01, ppm = 30)
  testthat::expect_identical(
    as.list(Spectra::mz(sp_sep_2)),
    as.list(Spectra::mz(sp_sep_1))
  )

  # MIADB: 0% unaligned peaks, every shift <= tol(centroid), perm-invariant
  sp_mia <- preprocess_spectra(
    Spectra::Spectra(load_miadb_df()),
    dalton = 0.01,
    ppm = 30,
    intensity_min = 0
  )
  cp_mia <- compute_consensus_peaks(sp_mia, dalton = 0.01, ppm = 30)
  sp_mia_h <- harmonize_mzs(sp_mia, dalton = 0.01, ppm = 30)
  raw_mzs <- unlist(as.list(Spectra::mz(sp_mia)), use.names = FALSE)
  aligned_mzs <- unlist(as.list(Spectra::mz(sp_mia_h)), use.names = FALSE)
  testthat::expect_true(all(aligned_mzs %in% cp_mia[, "mz"]))
  testthat::expect_true(
    all(abs(aligned_mzs - raw_mzs) <= mz_tolerance(aligned_mzs, 0.01, 30))
  )

  set.seed(19L)
  perm <- sample.int(length(sp_mia))
  cp_perm <- compute_consensus_peaks(sp_mia[perm], dalton = 0.01, ppm = 30)
  testthat::expect_equal(cp_perm, cp_mia, tolerance = 1e-12)
})

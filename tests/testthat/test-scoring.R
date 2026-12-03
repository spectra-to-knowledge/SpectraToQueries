testthat::test_that("query matching helpers work across all branches", {
  df_qd <- make_spectra_df(
    c("SkelA+SkelB", "SkelC"),
    list(c(100.0, 150.0), c(Inf, 250.0)),
    list(c(50.0, 100.0), c(50.0, 100.0)),
    precursorMz = c(200.0, 300.0)
  )
  prep <- prepare_query_data(Spectra::Spectra(df_qd))
  testthat::expect_identical(prep$mz, list(c(100.0, 150.0), 250.0))
  testthat::expect_identical(prep$precursor_mz, c(200.0, 300.0))
  testthat::expect_identical(prep$skeleton, c("SkelA.SkelB", "SkelC"))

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

  all_mz <- list(c(100.0, 150.0), c(0.0, 100.0, 200.0), c(250.0), numeric(0))
  prec_mz <- c(Inf, 250.0, 300.0, 250.0)
  valid_ps <- is.finite(prec_mz) & (lengths(all_mz) > 0L)
  for (bad in c("bad_ion", "Inf_frag", "100_fragment")) {
    testthat::expect_error(
      precompute_ion_hits(bad, all_mz, prec_mz, valid_ps, 0.01, 10),
      class = "stq_input_error"
    )
  }
  hits <- precompute_ion_hits(
    unique_ions = c("100_frag", "50_nl", "300_nl", "250_nl"),
    all_mz = all_mz,
    precursor_mz = prec_mz,
    valid_prec_and_spec = valid_ps,
    dalton = 0.01,
    ppm = 10
  )
  testthat::expect_identical(
    names(hits),
    c("100_frag", "50_nl", "300_nl", "250_nl")
  )
  testthat::expect_identical(hits[["100_frag"]], c(TRUE, TRUE, FALSE, FALSE))
  testthat::expect_identical(hits[["50_nl"]], c(FALSE, TRUE, TRUE, FALSE))
  testthat::expect_identical(hits[["300_nl"]], rep(FALSE, 4L))
  testthat::expect_identical(hits[["250_nl"]], rep(FALSE, 4L))
})

testthat::test_that("parse_query_ions validates strictly without warnings", {
  parsed <- testthat::expect_no_warning(
    parse_query_ions(c("100.5_frag", "", NA, "50.25_nl", "1e2_frag"))
  )
  testthat::expect_identical(parsed$frags, c(100.5, 100.0))
  testthat::expect_identical(parsed$nls, 50.25)

  parsed_empty <- parse_query_ions(character(0))
  testthat::expect_identical(parsed_empty$frags, numeric(0))
  testthat::expect_identical(parsed_empty$nls, numeric(0))

  for (bad in c("1e500_frag", "NaN_frag", "abc_frag", "-1_frag", "0_nl")) {
    testthat::expect_no_warning(
      testthat::expect_error(parse_query_ions(bad), class = "stq_input_error")
    )
  }
})

testthat::test_that("compute_abs_phi and mrmr_redundancy_weight work", {
  mat_0col <- matrix(logical(0), nrow = 3L, ncol = 0L)
  testthat::expect_identical(
    compute_abs_phi(mat_0col),
    matrix(0.0, nrow = 0L, ncol = 0L)
  )

  mat_1row <- matrix(c(TRUE, FALSE), nrow = 1L, ncol = 2L)
  testthat::expect_identical(
    compute_abs_phi(mat_1row),
    matrix(0.0, nrow = 2L, ncol = 2L)
  )

  mat_mixed <- matrix(
    c(
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      FALSE
    ),
    nrow = 4L,
    ncol = 5L
  )
  phi <- testthat::expect_no_warning(compute_abs_phi(mat_mixed))
  testthat::expect_equal(phi[1:2, ], matrix(0.0, nrow = 2L, ncol = 5L))
  testthat::expect_equal(phi[, 1:2], matrix(0.0, nrow = 5L, ncol = 2L))
  testthat::expect_equal(
    phi[3:5, 3:5],
    abs(stats::cor(mat_mixed[, 3:5])),
    tolerance = 1e-12
  )

  mat_1var <- mat_mixed[, c(1L, 3L), drop = FALSE]
  phi_1var <- testthat::expect_no_warning(compute_abs_phi(mat_1var))
  testthat::expect_equal(
    phi_1var,
    matrix(c(0, 0, 0, 1), nrow = 2L, ncol = 2L)
  )

  # Redundancy penalty swaps preference from redundant 200_frag to 300_frag:
  # 100_frag has highest single MCC (0.6708, recall = 1); 200_frag has higher
  # MCC than 300_frag (0.5417 vs 0.5164) but |phi| = 0.6547 with 100_frag on
  # negatives, whereas 300_frag has |phi| = 0.
  sub_mat <- cbind(
    "100_frag" = c(
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    ),
    "200_frag" = c(
      TRUE,
      TRUE,
      FALSE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    ),
    "300_frag" = c(
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    )
  )
  is_grp <- c(rep(TRUE, 3L), rep(FALSE, 8L))
  tp_v <- colSums(sub_mat[is_grp, ])
  fp_v <- colSums(sub_mat[!is_grp, ])
  mcc_v <- calc_mcc_vec(tp_v, fp_v, 3, 11)
  rec_v <- tp_v / 3

  sel_no_pen <- select_mrmr_ions(
    colnames(sub_mat),
    mcc_v,
    rec_v,
    sub_mat,
    is_grp,
    ions_max = 2L,
    mrmr_redundancy_weight = 0
  )
  sel_hi_pen <- select_mrmr_ions(
    colnames(sub_mat),
    mcc_v,
    rec_v,
    sub_mat,
    is_grp,
    ions_max = 2L,
    mrmr_redundancy_weight = 0.3
  )
  testthat::expect_identical(sel_no_pen, c("100_frag", "200_frag"))
  testthat::expect_identical(sel_hi_pen, c("100_frag", "300_frag"))
})

testthat::test_that("extracted pipeline helpers handle boundaries and ties", {
  mat_cand <- matrix(
    c(10, 10, 10, 10, 10, 0, 10, 0, 0, 10, 0, 10),
    nrow = 4L,
    ncol = 3L,
    dimnames = list(
      c("G+1", "G+1", "G2", "G2"),
      c("100_frag", "200_frag", "300_frag")
    )
  )
  cand <- extract_candidate_ions(
    merged_mat = mat_cand,
    total_spectra = 4,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ions_max = 1L,
    precision_min = 0.5,
    recall_min = 0.5,
    mcc_min = 0.0
  )
  testthat::expect_identical(lengths(cand), c(G.1 = 1L, G2 = 1L))

  cand_filtered <- extract_candidate_ions(
    merged_mat = mat_cand,
    total_spectra = 4,
    n_skel_min = 2L,
    n_spec_min = 2L,
    ions_max = 5L,
    precision_min = 0.6,
    recall_min = 0.5,
    mcc_min = 0.0
  )
  testthat::expect_identical(cand_filtered, list())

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

  bnb_zero_tp <- prune_combinations_bnb(
    ions_list = list(G1 = c("100_frag", "200_frag")),
    skeleton = c("G1", "G2", "G3"),
    hits_lookup = list(
      "100_frag" = c(TRUE, TRUE, FALSE),
      "200_frag" = c(FALSE, FALSE, TRUE)
    ),
    max_ions = 2L,
    decimals = 4L
  )
  testthat::expect_identical(bnb_zero_tp$ions, list("100_frag", "200_frag"))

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
  summary_df <- summarize_best_queries(
    candidates = cands_in,
    skeleton_counts = table(c("SkelA", "SkelA", "SkelB", "SkelB")),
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

testthat::test_that("calc_mcc_vec matches hand-computed confusion matrices", {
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

testthat::test_that("neutral-loss hits use the tolerance emitted to MassQL", {
  all_mz <- list(200.0125, 200.008, 200.004, 200.002)
  prec <- rep(300.0, 4L)
  ok <- rep(TRUE, 4L)
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0.01, ppm = 30),
    list("100_nl" = c(FALSE, TRUE, TRUE, TRUE))
  )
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
  sp <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 200.0, 300.0)),
    list(c(25.0, 50.0, 100.0)),
    precursorMz = 400.0
  ))
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 50)$mz,
    list(300.0)
  )
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 25)$mz,
    list(c(200.0, 300.0))
  )
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 100)$mz,
    list(300.0)
  )

  # Raw precursor base peak vs strict > INTENSITYPERCENT boundary (exact 10%)
  sp_prec <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 150.0, 300.0)),
    list(c(100.0, 101.0, 1000.0)),
    precursorMz = 300.0
  ))
  testthat::expect_identical(
    prepare_query_data(sp_prec, intensity_min = 10)$mz,
    list(c(150.0, 300.0))
  )
})

testthat::test_that("dedup_binary_cols matches duplicated(..., MARGIN = 2L)", {
  expect_dedup_eq <- function(m) {
    testthat::expect_identical(
      dedup_binary_cols(m),
      as.logical(!duplicated(m, MARGIN = 2L))
    )
  }

  expect_dedup_eq(matrix(logical(0), nrow = 3L, ncol = 0L))
  expect_dedup_eq(matrix(c(TRUE, FALSE, TRUE), nrow = 3L, ncol = 1L))
  testthat::expect_identical(
    dedup_binary_cols(matrix(logical(0), nrow = 0L, ncol = 3L)),
    c(TRUE, FALSE, FALSE)
  )
  expect_dedup_eq(matrix(c(TRUE, FALSE, TRUE, FALSE), nrow = 1L, ncol = 4L))

  # Distinct colSums fast path (!any(dup_cs))
  m_distinct_cs <- cbind(
    c(FALSE, FALSE, FALSE),
    c(TRUE, FALSE, FALSE),
    c(TRUE, TRUE, FALSE),
    c(TRUE, TRUE, TRUE)
  )
  expect_dedup_eq(m_distinct_cs)

  # Duplicate all-FALSE and all-TRUE mixed with non-trivial duplicates
  m_mixed <- cbind(
    c(FALSE, FALSE, FALSE, FALSE),
    c(TRUE, TRUE, TRUE, TRUE),
    c(FALSE, FALSE, FALSE, FALSE),
    c(TRUE, FALSE, TRUE, FALSE),
    c(TRUE, TRUE, TRUE, TRUE),
    c(TRUE, FALSE, TRUE, FALSE)
  )
  expect_dedup_eq(m_mixed)

  # Early exit during word refinement (!any(in_dup)): same colSums, distinct in first 32 rows
  m_early <- matrix(FALSE, nrow = 40L, ncol = 2L)
  m_early[1L, 1L] <- TRUE
  m_early[2L, 2L] <- TRUE
  expect_dedup_eq(m_early)

  # Bit-32-only (0x80000000 -> NA_integer_ from packBits) duplicates + distinct bit-31
  m_bit32 <- matrix(FALSE, nrow = 32L, ncol = 3L)
  m_bit32[32L, 1L] <- TRUE
  m_bit32[32L, 2L] <- TRUE
  m_bit32[31L, 3L] <- TRUE
  expect_dedup_eq(m_bit32)

  # Randomized edge-case matrices across non-multiples and multiples of 8/32
  set.seed(2026L)
  for (nr in c(1L, 7L, 8L, 9L, 31L, 32L, 33L, 65L)) {
    for (nc in c(0L, 1L, 2L, 15L, 40L)) {
      if (nc <= 2L) {
        m <- matrix(stats::runif(nr * nc) < 0.5, nrow = nr, ncol = nc)
      } else {
        base_n <- max(1L, nc %/% 3L)
        base_m <- matrix(
          stats::runif(nr * base_n) < 0.3,
          nrow = nr,
          ncol = base_n
        )
        m <- base_m[, sample.int(base_n, nc, replace = TRUE), drop = FALSE]
        m[, 1L] <- FALSE
        m[, nc] <- TRUE
      }
      expect_dedup_eq(m)
    }
  }
})

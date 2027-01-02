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

  all_mz <- list(c(100.0, 150.0), c(0.0, 100.0, 200.0), 250.0, numeric(0))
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
  testthat::expect_identical(
    safe_ratio(c(1, 2, 3), c(2, 0, NA_real_)),
    c(0.5, NA_real_, NA_real_)
  )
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

testthat::test_that("compute_abs_phi_to_cols and mrmr_redundancy_weight work", {
  mat_0col <- matrix(logical(0), nrow = 3L, ncol = 0L)
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_0col, integer(0)),
    matrix(0.0, nrow = 0L, ncol = 0L)
  )

  mat_0row <- matrix(logical(0), nrow = 0L, ncol = 2L)
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_0row, 1:2),
    matrix(0.0, nrow = 2L, ncol = 2L)
  )

  mat_1row <- matrix(c(TRUE, FALSE), nrow = 1L, ncol = 2L)
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_1row, 1:2),
    matrix(0.0, nrow = 2L, ncol = 2L)
  )

  mat_const <- cbind(c(FALSE, FALSE, FALSE, FALSE), c(TRUE, TRUE, TRUE, TRUE))
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_const, 1:2),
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
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_mixed, integer(0)),
    matrix(0.0, nrow = 5L, ncol = 0L)
  )

  phi <- testthat::expect_no_warning(
    compute_abs_phi_to_cols(mat_mixed, seq_len(5L))
  )
  testthat::expect_equal(phi[1:2, ], matrix(0.0, nrow = 2L, ncol = 5L))
  testthat::expect_equal(phi[, 1:2], matrix(0.0, nrow = 5L, ncol = 2L))
  testthat::expect_equal(
    phi[3:5, 3:5],
    abs(stats::cor(mat_mixed[, 3:5])),
    tolerance = 1e-12
  )
  testthat::expect_equal(
    compute_abs_phi_to_cols(mat_mixed, c(1L, 4L)),
    phi[, c(1L, 4L)],
    tolerance = 1e-12
  )

  mat_1var <- mat_mixed[, c(1L, 3L), drop = FALSE]
  phi_1var <- testthat::expect_no_warning(
    compute_abs_phi_to_cols(mat_1var, 1:2)
  )
  testthat::expect_equal(
    phi_1var,
    matrix(c(0, 0, 0, 1), nrow = 2L, ncol = 2L)
  )

  # Clamp IEEE-754 phi > 1.0 (e.g., n = 4, k = 1 gives phi = 1 + 2.22e-16)
  mat_clamp <- cbind(
    c(TRUE, FALSE, FALSE, FALSE),
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(
    compute_abs_phi_to_cols(mat_clamp, 1L)[2L, 1L],
    1.0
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

  # Pure-R oracle using independent MCC, suffix, hitting-set, and stats::cor()
  oracle_mcc <- function(tp, fp, n_pos, n_tot) {
    fn <- n_pos - tp
    tn <- n_tot - n_pos - fp
    d <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    if (d == 0) 0 else (tp * tn - fp * fn) / d
  }
  oracle_select_mrmr <- function(
    cand_ions,
    cand_mcc,
    cand_recall,
    nz_mat,
    is_group,
    ions_max,
    weight
  ) {
    is_frag <- endsWith(cand_ions, "_frag")
    ion_prefix <- substr(
      cand_ions,
      1L,
      nchar(cand_ions) - ifelse(is_frag, 5L, 3L)
    )
    ion_num <- suppressWarnings(as.numeric(ion_prefix))
    ord <- order(-cand_mcc, -cand_recall, !is_frag, ion_num, cand_ions)
    cand_ions <- cand_ions[ord]
    cand_mcc <- cand_mcc[ord]
    cand_recall <- cand_recall[ord]
    sub_m <- nz_mat[, cand_ions, drop = FALSE]
    keep <- !duplicated(sub_m, MARGIN = 2L)
    cand_ions <- cand_ions[keep]
    cand_mcc <- cand_mcc[keep]
    cand_recall <- cand_recall[keep]
    sub_m <- sub_m[, keep, drop = FALSE]
    neg_m <- sub_m[!is_group, , drop = FALSE]
    p_n <- ncol(neg_m)
    phi_m <- matrix(0.0, nrow = p_n, ncol = p_n)
    if (nrow(neg_m) > 1L) {
      cs <- colSums(neg_m)
      v <- which(cs > 0L & cs < nrow(neg_m))
      if (length(v) == 1L) {
        phi_m[v, v] <- 1.0
      } else if (length(v) >= 2L) {
        phi_m[v, v] <- abs(stats::cor(neg_m[, v, drop = FALSE]))
      }
    }
    sel <- 1L
    diag_pool <- which(cand_recall == 1)
    if (length(diag_pool) > 0L) {
      d_first <- diag_pool[1L]
      if (d_first != 1L && ions_max > 1L) {
        sel <- c(1L, d_first)
      }
      fp_vec <- neg_m[, d_first]
      rem_d <- setdiff(diag_pool, sel)
      while (length(rem_d) > 0L && any(fp_vec) && length(sel) < ions_max) {
        fp_after <- colSums(fp_vec & neg_m[, rem_d, drop = FALSE])
        mp <- which.min(fp_after)
        if (fp_after[mp] < sum(fp_vec)) {
          sel <- c(sel, rem_d[mp])
          fp_vec <- fp_vec & neg_m[, rem_d[mp]]
          rem_d <- rem_d[-mp]
        } else {
          break
        }
      }
    }
    rem <- setdiff(seq_len(p_n), sel)
    n_pos <- sum(is_group)
    n_tot <- nrow(sub_m)
    active <- lapply(sel, function(i) sub_m[, i])
    active_mcc <- cand_mcc[sel]
    while (length(sel) < ions_max && length(rem) > 0L) {
      red <- rowMeans(phi_m[rem, sel, drop = FALSE])
      best_c <- cand_mcc[rem]
      best_k_vec <- integer(length(rem))
      for (r_i in seq_along(rem)) {
        c_vec <- sub_m[, rem[r_i]]
        mccs_k <- vapply(
          active,
          function(a) {
            comb <- a & c_vec
            oracle_mcc(
              sum(comb[is_group]),
              sum(comb[!is_group]),
              n_pos,
              n_tot
            )
          },
          numeric(1L)
        )
        valid_k <- which(mccs_k > active_mcc)
        if (length(valid_k) > 0L) {
          bk <- valid_k[which.max(mccs_k[valid_k])]
          if (mccs_k[bk] > cand_mcc[rem[r_i]]) {
            best_c[r_i] <- mccs_k[bk]
            best_k_vec[r_i] <- bk
          }
        }
      }
      bp <- which.max(best_c - weight * red)
      ch <- rem[bp]
      sel <- c(sel, ch)
      rem <- rem[-bp]
      active <- c(active, list(sub_m[, ch]))
      active_mcc <- c(active_mcc, cand_mcc[ch])
      if (best_c[bp] > cand_mcc[ch]) {
        active <- c(active, list(active[[best_k_vec[bp]]] & sub_m[, ch]))
        active_mcc <- c(active_mcc, best_c[bp])
      }
    }
    cand_ions[sel]
  }

  for (seed in 1:10) {
    set.seed(seed)
    mat_big <- matrix(stats::runif(20L * 9L) < 0.45, nrow = 20L, ncol = 9L)
    colnames(mat_big) <- c(
      sprintf("%d_frag", seq_len(5L) * 100L),
      sprintf("%d_nl", seq_len(4L) * 50L)
    )
    grp_big <- c(rep(TRUE, 6L), rep(FALSE, 14L))
    # Force constant-FALSE and constant-TRUE negative columns
    mat_big[!grp_big, 7L] <- FALSE
    mat_big[!grp_big, 8L] <- TRUE
    mat_big[grp_big, 7L] <- c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
    mat_big[grp_big, 8L] <- c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
    tp_b <- colSums(mat_big[grp_big, ])
    fp_b <- colSums(mat_big[!grp_big, ])
    mcc_b <- vapply(
      seq_len(9L),
      function(j) oracle_mcc(tp_b[j], fp_b[j], 6, 20),
      numeric(1L)
    )
    rec_b <- tp_b / 6

    for (w in c(0, 0.3, 0.5)) {
      testthat::expect_identical(
        select_mrmr_ions(
          colnames(mat_big),
          mcc_b,
          rec_b,
          mat_big,
          grp_big,
          ions_max = 4L,
          mrmr_redundancy_weight = w
        ),
        oracle_select_mrmr(
          colnames(mat_big),
          mcc_b,
          rec_b,
          mat_big,
          grp_big,
          ions_max = 4L,
          weight = w
        )
      )
    }
  }

  # Counterexample where MCC(1&3) > MCC(2&3) yet MCC(1&3) < MCC(1),
  # and MCC(2&3) > MCC(4) > max(MCC(2), MCC(3)): non-improving 1&3 must NOT
  # shadow strictly improving 2&3 in the incremental conjunction cache.
  mat_ce <- matrix(FALSE, nrow = 20L, ncol = 4L)
  mat_ce[c(1:8, 9), 1L] <- TRUE
  mat_ce[c(1:4, 10:13), 2L] <- TRUE
  mat_ce[c(1:6, 9, 14:17), 3L] <- TRUE
  mat_ce[1:3, 4L] <- TRUE
  colnames(mat_ce) <- sprintf("%d_frag", 1:4 * 100L)
  grp_ce <- c(rep(TRUE, 8L), rep(FALSE, 12L))
  tp_ce <- colSums(mat_ce[grp_ce, ])
  fp_ce <- colSums(mat_ce[!grp_ce, ])
  mcc_ce <- vapply(
    seq_len(4L),
    function(j) oracle_mcc(tp_ce[j], fp_ce[j], 8, 20),
    numeric(1L)
  )
  rec_ce <- tp_ce / 8
  mcc_13 <- oracle_mcc(
    sum((mat_ce[, 1L] & mat_ce[, 3L])[grp_ce]),
    sum((mat_ce[, 1L] & mat_ce[, 3L])[!grp_ce]),
    8,
    20
  )
  mcc_23 <- oracle_mcc(
    sum((mat_ce[, 2L] & mat_ce[, 3L])[grp_ce]),
    sum((mat_ce[, 2L] & mat_ce[, 3L])[!grp_ce]),
    8,
    20
  )
  testthat::expect_true(mcc_13 > mcc_23 && mcc_13 < mcc_ce[1L])
  testthat::expect_true(
    mcc_23 > mcc_ce[4L] && mcc_ce[4L] > max(mcc_ce[2L], mcc_ce[3L])
  )
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = c(1L, 2L),
      cand_mcc = mcc_ce,
      sub_mat = mat_ce,
      neg_mat = mat_ce[!grp_ce, , drop = FALSE],
      is_group = grp_ce,
      ions_max = 3L,
      mrmr_redundancy_weight = 0
    ),
    c(1L, 2L, 3L)
  )
  testthat::expect_identical(
    select_mrmr_ions(
      colnames(mat_ce),
      mcc_ce,
      rec_ce,
      mat_ce,
      grp_ce,
      ions_max = 3L,
      mrmr_redundancy_weight = 0
    ),
    oracle_select_mrmr(
      colnames(mat_ce),
      mcc_ce,
      rec_ce,
      mat_ce,
      grp_ce,
      ions_max = 3L,
      weight = 0
    )
  )

  # 0-row and 1-row neg_mat parity in select_mrmr_ions
  for (n_neg in c(0L, 1L)) {
    n_tot <- 4L + n_neg
    m_edge <- matrix(
      c(
        TRUE,
        TRUE,
        FALSE,
        FALSE,
        rep(TRUE, n_neg),
        TRUE,
        FALSE,
        TRUE,
        FALSE,
        rep(FALSE, n_neg),
        FALSE,
        TRUE,
        TRUE,
        FALSE,
        rep(TRUE, n_neg),
        FALSE,
        FALSE,
        TRUE,
        TRUE,
        rep(FALSE, n_neg)
      ),
      nrow = n_tot,
      ncol = 4L
    )
    colnames(m_edge) <- sprintf("%d_frag", 1:4 * 100L)
    g_edge <- c(rep(TRUE, 4L), rep(FALSE, n_neg))
    tp_e <- colSums(m_edge[g_edge, , drop = FALSE])
    fp_e <- colSums(m_edge[!g_edge, , drop = FALSE])
    mcc_e <- calc_mcc_vec(tp_e, fp_e, 4, n_tot)
    rec_e <- tp_e / 4
    testthat::expect_identical(
      select_mrmr_ions(
        colnames(m_edge),
        mcc_e,
        rec_e,
        m_edge,
        g_edge,
        ions_max = 3L,
        mrmr_redundancy_weight = 0.3
      ),
      oracle_select_mrmr(
        colnames(m_edge),
        mcc_e,
        rec_e,
        m_edge,
        g_edge,
        ions_max = 3L,
        weight = 0.3
      )
    )
  }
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
    c(
      paste0(
        "QUERY scaninfo(MS2DATA) WHERE ",
        "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
        "MS2PROD=200:TOLERANCEMZ=0.016"
      ),
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=400:TOLERANCEMZ=0.022"
    )
  )
})

testthat::test_that("select_hitting_set_ions covers false positives greedily", {
  neg_4 <- cbind(
    c(TRUE, TRUE, TRUE, TRUE),
    c(FALSE, FALSE, TRUE, TRUE),
    c(TRUE, FALSE, TRUE, FALSE),
    c(TRUE, FALSE, FALSE, TRUE)
  )
  # No 100%-recall ion
  testthat::expect_identical(
    select_hitting_set_ions(c(0.8, 0.5, 0.5, 0.5), neg_4, ions_max = 4L),
    1L
  )
  # Single 100%-recall ion at index > 1
  testthat::expect_identical(
    select_hitting_set_ions(c(0.8, 1.0, 0.5, 0.5), neg_4, ions_max = 4L),
    c(1L, 2L)
  )
  # Greedy minimum-FP cover stops when no remaining ion reduces FP further
  # Col 2 leaves neg rows 3,4; Col 3 leaves row 3 (1 FP); Col 4 hits rows 1,3,4
  # so intersecting with remaining FP still yields 1 FP -> else break.
  neg_4b <- cbind(
    c(TRUE, TRUE, TRUE, TRUE),
    c(FALSE, FALSE, TRUE, TRUE),
    c(TRUE, FALSE, TRUE, FALSE),
    c(TRUE, FALSE, TRUE, TRUE)
  )
  testthat::expect_identical(
    select_hitting_set_ions(c(0.8, 1.0, 1.0, 1.0), neg_4b, ions_max = 4L),
    c(1L, 2L, 3L)
  )
  # ions_max = 1L cap prevents adding d_first
  testthat::expect_identical(
    select_hitting_set_ions(c(0.8, 1.0, 1.0, 1.0), neg_4, ions_max = 1L),
    1L
  )
  # 0-row neg_mat exits immediately without looping
  neg_0 <- matrix(logical(0), nrow = 0L, ncol = 3L)
  testthat::expect_identical(
    select_hitting_set_ions(c(1.0, 1.0, 1.0), neg_0, ions_max = 3L),
    1L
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

  # Symmetry: swapping classes preserves MCC; inverting predictions flips sign
  testthat::expect_equal(
    calc_mcc_vec(tp = 4, fp = 2, n_pos = 5, total_spectra = 20),
    calc_mcc_vec(tp = 13, fp = 1, n_pos = 15, total_spectra = 20),
    tolerance = 1e-12
  )
  testthat::expect_equal(
    calc_mcc_vec(tp = 1, fp = 13, n_pos = 5, total_spectra = 20),
    -calc_mcc_vec(tp = 4, fp = 2, n_pos = 5, total_spectra = 20),
    tolerance = 1e-12
  )

  # Overflow-safe denominator and invalid-count NA guard (no warnings)
  testthat::expect_equal(
    calc_mcc_vec(1e100, 0, 1e100, 2e100),
    1.0,
    tolerance = 1e-12
  )
  testthat::expect_equal(
    calc_mcc_vec(3e80, 1e80, 4e80, 8e80),
    calc_mcc_vec(3, 1, 4, 8),
    tolerance = 1e-12
  )
  testthat::expect_no_warning(
    testthat::expect_identical(
      calc_mcc_vec(
        tp = c(5, -1, 1, 1),
        fp = c(0, 0, -1, 5),
        n_pos = c(3, 3, 3, 3),
        total_spectra = c(6, 6, 6, 6)
      ),
      rep(NA_real_, 4L)
    )
  )
})

testthat::test_that("forward mRMR, intensity bounds, and tie-breaks hold", {
  # Regression: active_1 (MCC 0.1667), col 2 (0.5833), col 3 (0.4082)
  # MCC(1&2) = 0.3563 > active_1 yet < col 2; must NOT downgrade col 2.
  sub_dg <- cbind(
    "100_frag" = c(
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    ),
    "200_frag" = c(
      TRUE,
      TRUE,
      TRUE,
      FALSE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    ),
    "300_frag" = c(
      FALSE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      FALSE,
      FALSE
    )
  )
  g_dg <- c(rep(TRUE, 4L), rep(FALSE, 6L))
  mcc_dg <- calc_mcc_vec(
    colSums(sub_dg[g_dg, ]),
    colSums(sub_dg[!g_dg, ]),
    4,
    10
  )
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = 1L,
      cand_mcc = mcc_dg,
      sub_mat = sub_dg,
      neg_mat = sub_dg[!g_dg, , drop = FALSE],
      is_group = g_dg,
      ions_max = 2L,
      mrmr_redundancy_weight = 0
    ),
    c(1L, 2L)
  )

  # Exact integer percentage bounds (29%, 57%, 58%) and scaling invariance
  for (pct in c(29, 57, 58)) {
    for (sc in c(1e-4, 1.0, 1e6)) {
      sp_pct <- Spectra::Spectra(make_spectra_df(
        "A",
        list(c(100.0, 200.0)),
        list(c(pct * sc, 100 * sc)),
        precursorMz = 300.0
      ))
      testthat::expect_identical(
        prepare_query_data(sp_pct, intensity_min = pct)$mz[[1L]],
        c(100.0, 200.0)
      )
    }
  }

  # At intensity_min = 0, drop NA/NaN/Inf/negative/zero intensities
  sp_bad_int <- Spectra::Spectra(make_spectra_df(
    c("A", "B"),
    list(c(100.0, 120.0, 140.0, 160.0, 180.0, 200.0), c(100.0, 200.0)),
    list(c(NA_real_, NaN, Inf, -5.0, 0.0, 100.0), c(-1.0, 100.0)),
    precursorMz = c(300.0, 300.0)
  ))
  testthat::expect_identical(
    prepare_query_data(sp_bad_int, intensity_min = 0.0)$mz,
    list(200.0, 200.0)
  )

  # extract_candidate_ions ignores NA entries in merged_mat
  mat_na <- matrix(
    c(TRUE, TRUE, NA, FALSE, FALSE, FALSE, TRUE, TRUE),
    nrow = 4L,
    ncol = 2L,
    dimnames = list(c("A", "A", "B", "B"), c("100_frag", "200_frag"))
  )
  res_na <- extract_candidate_ions(mat_na, 4L, 2L, 2L, 2L, 0, 0, 0)
  testthat::expect_identical(res_na, list(A = "100_frag", B = "200_frag"))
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
    ions <- ifelse(
      seq_len(m) %% 2L == 1L,
      sprintf("%d_frag", seq_len(m) * 100L),
      sprintf("%d_nl", seq_len(m) * 50L)
    )
    hits <- stats::setNames(
      lapply(ions, function(i) stats::runif(n_spec) < 0.6),
      ions
    )
    p <- sum(skeleton == "G1")

    best <- NULL
    for (k in seq_len(min(m, max_ions))) {
      for (cmb in utils::combn(m, k, simplify = FALSE)) {
        v <- Reduce(`&`, hits[cmb])
        tp <- sum(v & skeleton == "G1")
        if (tp == 0L) {
          next
        }
        fp <- sum(v & skeleton != "G1")
        mcc_raw <- mcc_oracle(tp, fp, p, n_spec)
        mcc <- round(mcc_raw, 4L)
        prec <- tp / (tp + fp)
        n_frags <- sum(endsWith(ions[cmb], "_frag"))
        key <- c(mcc, -k, mcc_raw, prec, n_frags)
        better <- is.null(best)
        if (!better) {
          for (idx in seq_along(key)) {
            if (key[idx] != best$key[idx]) {
              better <- key[idx] > best$key[idx]
              break
            }
          }
        }
        if (better) {
          best <- list(key = key, ions = ions[cmb], mcc = mcc, n_ions = k)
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
    if (is.null(best)) {
      testthat::expect_identical(nrow(res), 0L)
      next
    }
    testthat::expect_equal(res$mcc, best$mcc, tolerance = 1e-12)
    testthat::expect_identical(
      length(strsplit(res$combined_ions, " & ", fixed = TRUE)[[1L]]),
      as.integer(best$n_ions)
    )
    res_toks <- strsplit(res$combined_ions, " & ", fixed = TRUE)[[1L]]
    testthat::expect_identical(
      sum(endsWith(res_toks, "_frag")),
      as.integer(best$key[5L])
    )
  }

  # Deterministic 5-key tie-breaker check:
  # All 4 candidates tie at rounded MCC, n_ions=1, unrounded MCC, precision,
  # while fragment beats neutral loss on key 5 (n_frags: 1 > 0).
  hits_tie <- list(
    "50_nl" = c(TRUE, TRUE, FALSE, FALSE),
    "100_frag" = c(TRUE, TRUE, FALSE, FALSE)
  )
  cands_tie <- prune_combinations_bnb(
    ions_list = list(G1 = c("50_nl", "100_frag")),
    skeleton = c("G1", "G1", "G2", "G2"),
    hits_lookup = hits_tie,
    max_ions = 2L,
    decimals = 4L
  )
  res_tie <- summarize_best_queries(
    candidates = cands_tie,
    skeleton_counts = table(c("G1", "G1", "G2", "G2")),
    total_spectra = 4L,
    decimals = 4L,
    dalton = 0.01,
    ppm = 0,
    intensity_min = 0
  )
  testthat::expect_identical(res_tie$combined_ions, "100_frag")
})

testthat::test_that("neutral-loss hits use the tolerance emitted to MassQL", {
  all_mz <- list(200.0125, 200.008, 200.004, 200.002)
  prec <- rep(300.0, 4L)
  ok <- rep(TRUE, 4L)
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0.01, ppm = 30),
    list("100_nl" = c(TRUE, TRUE, TRUE, TRUE))
  )
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0.01, ppm = 0),
    list("100_nl" = c(FALSE, TRUE, TRUE, TRUE))
  )
  testthat::expect_identical(
    precompute_ion_hits("100_nl", all_mz, prec, ok, dalton = 0, ppm = 30),
    list("100_nl" = c(FALSE, FALSE, FALSE, TRUE))
  )
  testthat::expect_identical(
    to_massql("100_nl", dalton = 0.01, ppm = 30),
    "QUERY scaninfo(MS2DATA) WHERE MS2NL=100:TOLERANCEMZ=0.013"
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
    list(c(200.0, 300.0))
  )
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 25)$mz,
    list(c(100.0, 200.0, 300.0))
  )
  testthat::expect_identical(
    prepare_query_data(sp, intensity_min = 100)$mz,
    list(300.0)
  )

  # No 99% cap: 99.5% peak is excluded at intensity_min = 100, kept at 99.5
  sp_hi <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 200.0)),
    list(c(99.5, 100.0)),
    precursorMz = 400.0
  ))
  testthat::expect_identical(
    prepare_query_data(sp_hi, intensity_min = 100)$mz,
    list(200.0)
  )
  testthat::expect_identical(
    prepare_query_data(sp_hi, intensity_min = 99.5)$mz,
    list(c(100.0, 200.0))
  )

  # Raw precursor base peak vs closed >= INTENSITYPERCENT boundary (exact 10%)
  sp_prec <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 150.0, 300.0)),
    list(c(100.0, 99.9, 1000.0)),
    precursorMz = 300.0
  ))
  testthat::expect_identical(
    prepare_query_data(sp_prec, intensity_min = 10)$mz,
    list(c(100.0, 300.0))
  )

  # IEEE-754 large intensities do not overflow 100 * int_v before division
  sp_huge <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 200.0)),
    list(c(5e306, 1e307)),
    precursorMz = 400.0
  ))
  testthat::expect_identical(
    prepare_query_data(sp_huge, intensity_min = 100)$mz,
    list(200.0)
  )
  norm_fn <- normalize_peaks()
  norm_huge <- norm_fn(cbind(mz = c(100.0, 200.0), intensity = c(5e306, 1e307)))
  testthat::expect_equal(
    unname(norm_huge[, "intensity"]),
    c(50.0, 100.0),
    tolerance = 1e-12
  )

  # Discovery-superset theorem: removing precursor peaks cannot increase the
  # base peak, so non-precursor peaks kept by evaluation are also kept by
  # preprocess_spectra().
  sp_sup <- Spectra::Spectra(make_spectra_df(
    "A",
    list(c(100.0, 150.0, 300.0)),
    list(c(20.0, 15.0, 100.0)),
    precursorMz = 300.0
  ))
  disc_mzs <- Spectra::mz(
    preprocess_spectra(sp_sup, dalton = 0.01, ppm = 30, intensity_min = 20)
  )[[1L]]
  eval_mzs <- prepare_query_data(sp_sup, intensity_min = 20)$mz[[1L]]
  eval_non_prec <- eval_mzs[eval_mzs < 300.0 - 0.02]
  testthat::expect_true(all(eval_non_prec %in% disc_mzs))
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

  # Early exit during word refinement (!any(in_dup)): distinct in rows 1..32
  m_early <- matrix(FALSE, nrow = 40L, ncol = 2L)
  m_early[1L, 1L] <- TRUE
  m_early[2L, 2L] <- TRUE
  expect_dedup_eq(m_early)

  # Bit-32-only (0x80000000 -> NA_integer_ from packBits) + distinct bit-31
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

testthat::test_that("scoring and deduplication handle edge boundaries", {
  # prepare_query_data: 0-intensity is no peak; 1-peak kept when > 0
  df_q <- make_spectra_df(
    c("A", "B"),
    list(c(100.0, 200.0), 150.0),
    list(c(0.0, 100.0), 10.0),
    precursorMz = c(300.0, 300.0)
  )
  sp_q <- Spectra::Spectra(df_q)
  testthat::expect_identical(
    prepare_query_data(sp_q, 0.0)$mz[[1L]],
    200.0
  )
  testthat::expect_identical(
    unname(prepare_query_data(sp_q, 50.0)$mz[[2L]]),
    150.0
  )

  # match_fragment_hits single isolated peak (hi == lo)
  testthat::expect_identical(
    match_fragment_hits(
      100.0,
      list(100.0, 200.0),
      dalton = 0.01,
      ppm = 0,
      n_spec = 2L
    ),
    list(c(TRUE, FALSE))
  )

  # precompute_ion_hits with 1 valid precursor spectrum and empty ion token
  hits_1v <- precompute_ion_hits(
    c("100_frag", ""),
    all_mz = list(c(100.0, 200.0), 100.0),
    precursor_mz = c(300.0, NA_real_),
    valid_prec_and_spec = c(TRUE, FALSE),
    dalton = 0.01,
    ppm = 0
  )
  testthat::expect_identical(hits_1v[["100_frag"]], c(TRUE, TRUE))
  testthat::expect_identical(hits_1v[[2L]], c(FALSE, FALSE))

  hits_1nl <- precompute_ion_hits(
    "100_nl",
    all_mz = list(200.0, 200.0),
    precursor_mz = c(300.0, NA_real_),
    valid_prec_and_spec = c(TRUE, FALSE),
    dalton = 0.01,
    ppm = 0
  )
  testthat::expect_identical(hits_1nl[["100_nl"]], c(TRUE, FALSE))

  # dedup_binary_cols 4-col 35-row matrix where gid*(m-1)+w_id would collide
  # (m = 4; col 2: gid=2, w_id=1 -> 7; col 4: gid=1, w_id=4 -> 7)
  m_coll <- matrix(FALSE, nrow = 35L, ncol = 4L)
  m_coll[2L, 1L] <- TRUE
  m_coll[33L, 1L] <- TRUE
  m_coll[1L, 2L] <- TRUE
  m_coll[33L, 2L] <- TRUE
  m_coll[1L, 3L] <- TRUE
  m_coll[35L, 3L] <- TRUE
  m_coll[2L, 4L] <- TRUE
  m_coll[34L, 4L] <- TRUE
  testthat::expect_identical(
    dedup_binary_cols(m_coll),
    c(TRUE, TRUE, TRUE, TRUE)
  )

  # select_mrmr_ions deduplicates when > ions_max and duplicates exist
  nz_dup <- matrix(
    c(
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      TRUE,
      TRUE,
      FALSE,
      FALSE,
      TRUE,
      FALSE,
      TRUE,
      FALSE,
      FALSE,
      TRUE,
      FALSE,
      TRUE
    ),
    nrow = 4L,
    ncol = 4L,
    dimnames = list(
      c("A", "A", "B", "B"),
      c("10_frag", "20_frag", "30_frag", "40_frag")
    )
  )
  sel_dup <- select_mrmr_ions(
    cand_ions = c("10_frag", "20_frag", "30_frag", "40_frag"),
    cand_mcc = c(1, 1, 0, 0),
    cand_recall = c(1, 1, 0.5, 0.5),
    nz_mat = nz_dup,
    is_group = c(TRUE, TRUE, FALSE, FALSE),
    ions_max = 2L
  )
  testthat::expect_identical(sel_dup, c("10_frag", "30_frag"))

  # select_forward_mrmr_ions consumes single remaining col when n_sel < ions_max
  sub_1 <- matrix(
    c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
    nrow = 4L,
    ncol = 2L
  )
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = 1L,
      cand_mcc = c(0.5, 0.5),
      sub_mat = sub_1,
      neg_mat = sub_1[3:4, , drop = FALSE],
      is_group = c(TRUE, TRUE, FALSE, FALSE),
      ions_max = 2L
    ),
    1:2
  )

  # extract_candidate_ions: 1x1 matrix + exact recall_min boundary
  m_1x1 <- matrix(1, nrow = 1L, ncol = 1L, dimnames = list("A", "100_frag"))
  testthat::expect_identical(
    extract_candidate_ions(
      m_1x1,
      1L,
      n_skel_min = 1L,
      n_spec_min = 1L,
      ions_max = 1L,
      0,
      0,
      0
    ),
    list(A = "100_frag")
  )
  m_rec <- matrix(
    c(1, 0, 0, 0),
    nrow = 4L,
    ncol = 1L,
    dimnames = list(c("A", "A", "B", "B"), "100_frag")
  )
  testthat::expect_identical(
    extract_candidate_ions(m_rec, 4L, 2L, 1L, 2L, 0, recall_min = 0.5, 0),
    list(A = "100_frag")
  )

  # prune_skeleton_bnb reaching k = 3 (n_act > 0 in level 2)
  hits_3 <- list(
    a = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
    b = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
    c = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE)
  )
  skel_3 <- c(rep("Pos", 3L), rep("Neg", 5L))
  bnb_3 <- prune_skeleton_bnb(
    "Pos",
    c("a", "b", "c"),
    skel_3,
    hits_3,
    max_ions = 3L,
    decimals = 4L,
    total_spectra = 8L
  )
  testthat::expect_true(any(lengths(bnb_3$ions) == 3L))

  # select_forward_mrmr_ions returns early when selected already meets ions_max
  sub_early <- cbind(sub_1, sub_1)
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = 1:2,
      cand_mcc = c(0.5, 0.5, 0.2, 0.2),
      sub_mat = sub_early,
      neg_mat = sub_early[3:4, , drop = FALSE],
      is_group = c(TRUE, TRUE, FALSE, FALSE),
      ions_max = 2L
    ),
    1:2
  )

  # BnB prunes child nodes whose zero-FP upper bound cannot beat best_mcc
  hits_ub <- list(
    a = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE),
    b = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
    c = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE)
  )
  skel_ub <- c(rep("Pos", 4L), rep("Neg", 4L))
  bnb_ub <- prune_skeleton_bnb(
    "Pos",
    c("a", "b", "c"),
    skel_ub,
    hits_ub,
    max_ions = 3L,
    decimals = 4L,
    total_spectra = 8L
  )
  testthat::expect_false(any(lengths(bnb_ub$ions) == 3L))
  testthat::expect_true(any(vapply(
    bnb_ub$ions,
    identical,
    logical(1L),
    c("a", "b")
  )))
})

testthat::test_that("tie-breaking is invariant to ion and candidate order", {
  # Column-permutation invariance for select_mrmr_ions() under exact ties
  nz_tie <- cbind(
    "10_frag" = c(TRUE, TRUE, FALSE, FALSE),
    "100_frag" = c(TRUE, TRUE, FALSE, FALSE),
    "20_nl" = c(TRUE, TRUE, FALSE, FALSE),
    "2_nl" = c(TRUE, TRUE, FALSE, FALSE),
    "30_frag" = c(TRUE, FALSE, TRUE, FALSE),
    "40_frag" = c(TRUE, FALSE, FALSE, TRUE)
  )
  grp_tie <- c(TRUE, TRUE, FALSE, FALSE)
  tp_tie <- colSums(nz_tie[grp_tie, , drop = FALSE])
  fp_tie <- colSums(nz_tie[!grp_tie, , drop = FALSE])
  mcc_tie <- calc_mcc_vec(tp_tie, fp_tie, 2, 4)
  rec_tie <- tp_tie / 2

  base_sel <- select_mrmr_ions(
    cand_ions = colnames(nz_tie),
    cand_mcc = mcc_tie,
    cand_recall = rec_tie,
    nz_mat = nz_tie,
    is_group = grp_tie,
    ions_max = 3L
  )
  testthat::expect_identical(base_sel[1L], "10_frag")

  set.seed(123L)
  for (i in seq_len(10L)) {
    p <- sample.int(ncol(nz_tie))
    nz_perm <- nz_tie[, p, drop = FALSE]
    perm_sel <- select_mrmr_ions(
      cand_ions = colnames(nz_perm),
      cand_mcc = mcc_tie[p],
      cand_recall = rec_tie[p],
      nz_mat = nz_perm,
      is_group = grp_tie,
      ions_max = 3L
    )
    testthat::expect_identical(perm_sel, base_sel)
  }

  # Candidate-order invariance for summarize_best_queries() under exact ties
  cands_ord <- list(
    skeleton = c("SkelB", "SkelA", "SkelA", "SkelB", "SkelA"),
    ions = list(
      c("200_frag", "100_frag"),
      c("300_frag", "100_frag"),
      c("100_frag", "200_frag"),
      c("100_frag", "150_frag"),
      c("200_frag", "100_frag")
    ),
    tp = c(2, 2, 2, 2, 2),
    fp = c(0, 0, 0, 0, 0)
  )
  skel_counts <- table(c("SkelA", "SkelA", "SkelB", "SkelB"))
  base_sum <- summarize_best_queries(
    candidates = cands_ord,
    skeleton_counts = skel_counts,
    total_spectra = 4,
    decimals = 4L,
    dalton = 0.01,
    ppm = 0,
    intensity_min = 0
  )
  testthat::expect_identical(base_sum$skeleton, c("SkelB", "SkelA"))
  testthat::expect_identical(
    base_sum$combined_ions,
    c("100_frag & 150_frag", "100_frag & 200_frag")
  )

  for (i in seq_len(10L)) {
    p <- sample.int(length(cands_ord$ions))
    cands_perm <- list(
      skeleton = cands_ord$skeleton[p],
      ions = cands_ord$ions[p],
      tp = cands_ord$tp[p],
      fp = cands_ord$fp[p]
    )
    perm_sum <- summarize_best_queries(
      candidates = cands_perm,
      skeleton_counts = skel_counts,
      total_spectra = 4,
      decimals = 4L,
      dalton = 0.01,
      ppm = 0,
      intensity_min = 0
    )
    testthat::expect_identical(perm_sum, base_sum)
  }
})

testthat::test_that("MCC handles extreme imbalance and double.xmax crossover", {
  # Extreme imbalance: P = 1, N = 1e7
  n_tot <- 1 + 1e7
  testthat::expect_equal(
    calc_mcc_vec(1.0, 0.0, 1.0, n_tot),
    1.0,
    tolerance = 1e-15
  )
  testthat::expect_equal(
    calc_mcc_vec(1.0, 1.0, 1.0, n_tot),
    sqrt(0.5 * (1e7 - 1) / 1e7),
    tolerance = 1e-14
  )
  testthat::expect_identical(calc_mcc_vec(0.0, 0.0, 1.0, n_tot), 0.0)

  # Denominator-only overflow (count ~ 1e80 > double.xmax^(1/4))
  c80 <- 1e80
  testthat::expect_equal(
    calc_mcc_counts_fast(c80, 0.0, c80, 2 * c80),
    1.0,
    tolerance = 1e-15
  )
  testthat::expect_equal(
    calc_mcc_counts_fast(0.0, c80, c80, 2 * c80),
    -1.0,
    tolerance = 1e-15
  )

  # Full numerator + denominator overflow (count ~ 1e155 and 1e307)
  for (sc in c(1e155, 1e307)) {
    testthat::expect_equal(
      calc_mcc_counts_fast(sc, 0.0, sc, 2 * sc),
      1.0,
      tolerance = 1e-15
    )
    testthat::expect_equal(
      calc_mcc_counts_fast(0.0, sc, sc, 2 * sc),
      -1.0,
      tolerance = 1e-15
    )
    half_sc <- sc / 2
    testthat::expect_equal(
      calc_mcc_counts_fast(half_sc, half_sc, sc, 2 * sc),
      0.0,
      tolerance = 1e-15
    )
  }

  # Equal-length finite-double fast path matches general path
  tp_d <- c(0, 1, 3, 4)
  fp_d <- c(0, 2, 1, 0)
  testthat::expect_identical(
    calc_mcc_vec(tp_d, fp_d, c(4, 4, 4, 4), c(10, 10, 10, 10)),
    calc_mcc_counts_fast(tp_d, fp_d, c(4, 4, 4, 4), c(10, 10, 10, 10))
  )
})

testthat::test_that("BnB zero-FP bound is admissible across N <= 12 grid", {
  # Exhaustive check over all (N, P, tp, fp) with N <= 12 and MCC(tp, fp) >= 0
  for (n_tot in 2L:12L) {
    for (p_cnt in seq_len(n_tot - 1L)) {
      neg_cnt <- n_tot - p_cnt
      for (tp in 0L:p_cnt) {
        ub <- round(
          calc_mcc_counts_fast(
            as.double(tp),
            0.0,
            as.double(p_cnt),
            as.double(n_tot)
          ),
          4L
        )
        for (tp_sub in 0L:tp) {
          for (fp_sub in 0L:neg_cnt) {
            val <- round(
              calc_mcc_counts_fast(
                as.double(tp_sub),
                as.double(fp_sub),
                as.double(p_cnt),
                as.double(n_tot)
              ),
              4L
            )
            testthat::expect_true(ub >= val)
          }
        }
      }
    }
  }
})

testthat::test_that("domain contracts and analytical tolerance edge paths", {
  testthat::expect_error(
    check_query_data_contract(list(mz = list(1), precursor_mz = c(1, 2))),
    class = "stq_input_error"
  )
  testthat::expect_identical(
    mz_tolerance_upper_bound(c(100, 200), 0.01, 1e6),
    c(Inf, Inf)
  )
  # refine_feature_mzs() fallback path when ppm >= 1e6
  df <- data.frame(
    msLevel = c(2L, 2L),
    SKELETON = c("A", "A"),
    precursorMz = c(300, 300)
  )
  df$mz <- list(c(100.0, 150.0), c(100.1, 150.0))
  df$intensity <- list(c(100, 50), c(100, 50))
  sp <- Spectra::Spectra(df)
  mat <- create_matrix(sp, name = sp$SKELETON)
  ref <- refine_feature_mzs(mat, sp, dalton = 0.01, ppm = 1.5e6, decimals = 4L)
  testthat::expect_identical(nrow(ref), 2L)

  # compute_abs_phi_to_cols() when target column is constant but others vary
  neg_m <- cbind(
    c(TRUE, FALSE, TRUE, FALSE),
    c(TRUE, TRUE, TRUE, TRUE),
    c(FALSE, TRUE, TRUE, FALSE)
  )
  testthat::expect_identical(
    compute_abs_phi_to_cols(neg_m, 2L),
    matrix(0.0, nrow = 3L, ncol = 1L)
  )
})

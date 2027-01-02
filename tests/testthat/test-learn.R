learn_params <- function(...) {
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 3L,
    n_skel_min = 2L,
    n_spec_min = 1L,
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
    report = "basic",
    validate = FALSE,
    has_background = FALSE,
    control = stq_control()
  )
  utils::modifyList(p, list(...))
}

testthat::test_that("search_best_conjunction matches brute force", {
  set.seed(42L)
  for (rep_i in seq_len(20L)) {
    n <- 14L
    labels <- sample(c("G1", "G2", "G3"), n, replace = TRUE)
    labels[1:3] <- "G1"
    ions <- sprintf("%d_frag", 100L + seq_len(6L))
    hits <- stats::setNames(
      lapply(ions, function(i) stats::runif(n) < 0.5),
      ions
    )
    res <- search_best_conjunction("G1", ions, labels, hits, 3L, 4L)
    testthat::expect_true(res$complete)
    best <- -Inf
    is_pos <- labels == "G1"
    for (k in 1:3) {
      for (cmb in utils::combn(6L, k, simplify = FALSE)) {
        h <- Reduce(`&`, hits[ions[cmb]])
        mcc <- round(
          calc_mcc_vec(sum(h & is_pos), sum(h & !is_pos), sum(is_pos), n),
          4L
        )
        best <- max(best, mcc)
      }
    }
    got <- round(calc_mcc_vec(res$tp, res$fp, sum(is_pos), n), 4L)
    testthat::expect_true(all(got == best))
  }
})

testthat::test_that("search_best_conjunction respects base hits and budget", {
  labels <- c("A", "A", "A", "B", "B", "B")
  hits <- list(
    "1_frag" = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    "2_frag" = c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE),
    "3_frag" = c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE)
  )
  base <- hits[["1_frag"]]
  res <- search_best_conjunction(
    "A",
    names(hits),
    labels,
    hits,
    2L,
    4L,
    base_hits = base
  )
  testthat::expect_true(list(c("2_frag", "3_frag")) %in% res$ions)
  testthat::expect_true(all(res$tp == 3))
  testthat::expect_true(all(res$fp == 0))
  set.seed(7L)
  big_labels <- rep(c("A", "B"), each = 20L)
  big_hits <- stats::setNames(
    lapply(1:12, function(i) stats::runif(40L) < 0.6),
    sprintf("%d_frag", 1:12)
  )
  capped <- search_best_conjunction(
    "A",
    names(big_hits),
    big_labels,
    big_hits,
    4L,
    4L,
    max_nodes = 1L
  )
  testthat::expect_false(capped$complete)
  single <- search_best_conjunction("A", "2_frag", labels, hits, 1L, 4L)
  testthat::expect_identical(single$ions, list("2_frag"))
})

testthat::test_that("rule_hits and precursor masks evaluate DNF rules", {
  qd <- list(
    mz = list(c(100, 200), c(100), c(200, 300), numeric(0)),
    precursor_mz = c(400, 250, NA, 400)
  )
  testthat::expect_identical(rule_hits(list(), NULL, qd, 0.01, 0), logical(4L))
  testthat::expect_identical(
    rule_hits(list(c("100_frag", "200_frag"), "300_frag"), NULL, qd, 0.01, 0),
    c(TRUE, FALSE, TRUE, FALSE)
  )
  testthat::expect_identical(
    rule_hits(list("100_frag"), c(300, 500), qd, 0.01, 0),
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(
    precursor_range_mask(qd$precursor_mz, c(NA, NA)),
    rep(TRUE, 4L)
  )
  # Both ends of the range are included
  testthat::expect_identical(
    precursor_range_mask(c(99.9999, 100, 200, 200.0001), c(100, 200)),
    c(FALSE, TRUE, TRUE, FALSE)
  )
  testthat::expect_identical(
    learn_precursor_range(c(NA, 300), c(TRUE, FALSE), 0.01, 0, 0),
    c(NA_real_, NA_real_)
  )
  testthat::expect_identical(
    learn_precursor_range(c(300.00001, 310), c(TRUE, TRUE), 0.01, 0, 1),
    c(298.99, 311.01)
  )
  testthat::expect_equal(
    learn_precursor_range(0.001, TRUE, 0.01, 0, 0),
    c(0, 0.011)
  )
  # A precursor m/z of 0 means unknown
  testthat::expect_identical(
    learn_precursor_range(c(0, 300, 310), rep(TRUE, 3L), 0.25, 0, 0),
    c(299.75, 310.25)
  )
})

testthat::test_that("expression and clause helpers round-trip", {
  testthat::expect_identical(expression_clauses(NA_character_), list())
  testthat::expect_identical(expression_clauses(""), list())
  cl <- expression_clauses("1_frag & 2_nl | 3_frag")
  testthat::expect_identical(cl, list(c("1_frag", "2_nl"), "3_frag"))
  testthat::expect_identical(
    clauses_expression(cl),
    "1_frag & 2_nl | 3_frag"
  )
})

make_learn_fixture <- function() {
  labels <- c(rep("A", 4L), rep("B", 4L), "C")
  hits <- list(
    "100_frag" = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    "110_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
    "120_frag" = c(FALSE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE),
    "130_frag" = c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE),
    "200_frag" = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE)
  )
  prec <- c(300, 302, 304, 306, 500, 302, 502, 504, 400)
  list(labels = labels, hits = hits, prec = prec)
}

testthat::test_that("learn_rules supports mrmr, exhaustive, DNF and ranges", {
  fx <- make_learn_fixture()
  base <- learn_rules(fx$hits, fx$labels, fx$prec, learn_params())
  testthat::expect_identical(sort(base$skeleton), c("A", "B"))
  testthat::expect_true(all(is.na(base$prec_lo)))
  testthat::expect_true(all(base$search_complete))

  exh <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(search = "exhaustive")
  )
  testthat::expect_true(all(
    exh$mcc >= base$mcc[match(exh$skeleton, base$skeleton)]
  ))

  dnf <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(max_clauses = 3L, ions_max = 5L)
  )
  a <- dnf[dnf$skeleton == "A", ]
  testthat::expect_identical(a$mcc, 1)
  testthat::expect_identical(length(a$clauses[[1L]]), 2L)
  testthat::expect_identical(
    a$combined_ions,
    "100_frag & 110_frag | 120_frag & 130_frag"
  )
  testthat::expect_match(a$massql, " ||| ", fixed = TRUE)

  rng <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(precursor_range = TRUE)
  )
  b <- rng[rng$skeleton == "B", ]
  testthat::expect_identical(c(b$prec_lo, b$prec_hi), c(301.99, 504.01))
  testthat::expect_match(
    b$massql,
    "MS2PREC=403:TOLERANCEMZ=101.010001",
    fixed = TRUE
  )
  a_rng <- rng[rng$skeleton == "A", ]
  testthat::expect_identical(a_rng$combined_ions, "100_frag")
  testthat::expect_identical(a_rng$mcc, base$mcc[base$skeleton == "A"])

  rng_dnf <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(precursor_range = TRUE, max_clauses = 2L, ions_max = 5L)
  )
  testthat::expect_identical(rng_dnf$mcc[rng_dnf$skeleton == "A"], 1)

  none <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(n_skel_min = 10L)
  )
  testthat::expect_identical(nrow(none), 0L)
  none_rng <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(n_skel_min = 10L, precursor_range = TRUE)
  )
  testthat::expect_identical(nrow(none_rng), 0L)
  testthat::expect_identical(
    colnames(none_rng),
    c(
      "skeleton",
      "mcc",
      "combined_ions",
      "massql",
      "clauses",
      "prec_lo",
      "prec_hi",
      "search_complete"
    )
  )
})

testthat::test_that("extend_rule_dnf stops without strict improvement", {
  fx <- make_learn_fixture()
  p <- learn_params(max_clauses = 3L)
  mask <- rep(TRUE, length(fx$labels))
  full <- extend_rule_dnf(
    "A",
    list(c("100_frag", "110_frag"), c("120_frag", "130_frag")),
    names(fx$hits),
    fx$labels,
    fx$hits,
    mask,
    p
  )
  testthat::expect_identical(length(full$clauses), 2L)
  none <- extend_rule_dnf(
    "A",
    list("100_frag"),
    "100_frag",
    fx$labels,
    fx$hits,
    mask,
    p
  )
  testthat::expect_identical(none$clauses, list("100_frag"))
  # A clause that adds one true and one false positive does not improve MCC
  labels <- rep(c("A", "B"), each = 4L)
  hits <- list(
    "100_frag" = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
    "200_frag" = c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)
  )
  flat <- extend_rule_dnf(
    "A",
    list("100_frag"),
    "200_frag",
    labels,
    hits,
    rep(TRUE, 8L),
    p
  )
  testthat::expect_identical(flat$clauses, list("100_frag"))
  testthat::expect_equal(flat$mcc, 0.2582)
  # Unlabeled spectra matched by the rule are not false positives
  labels_na <- c(labels, NA, NA)
  hits_na <- list(
    "100_frag" = c(TRUE, TRUE, rep(FALSE, 6L), TRUE, TRUE),
    "200_frag" = c(FALSE, FALSE, TRUE, FALSE, TRUE, rep(FALSE, 5L))
  )
  unlabeled <- extend_rule_dnf(
    "A",
    list("100_frag"),
    "200_frag",
    labels_na,
    hits_na,
    rep(TRUE, 10L),
    p
  )
  testthat::expect_identical(unlabeled$clauses, list("100_frag"))
  testthat::expect_equal(unlabeled$mcc, 0.5774)
})

testthat::test_that("learn_conjunctions drops background and filters groups", {
  fx <- make_learn_fixture()
  labels <- fx$labels
  labels[9L] <- background_label()
  out <- learn_conjunctions(fx$hits, labels, learn_params(n_skel_min = 1L))
  testthat::expect_false(background_label() %in% out$table$skeleton)
  only <- learn_conjunctions(fx$hits, labels, learn_params(), only_groups = "B")
  testthat::expect_identical(only$table$skeleton, "B")
})

testthat::test_that("to_massql emits precursor ranges", {
  q <- c("100_frag", "100_frag & (200_frag | 300_frag)", "1_frag | 2_nl")
  out <- to_massql(q, ppm = 0, precursor_range = c(250, 300.5))
  testthat::expect_identical(
    out[[1L]],
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01",
      " AND MS2PREC=275.25:TOLERANCEMZ=25.250001"
    )
  )
  testthat::expect_match(out[[2L]], "MS2PROD=(200 OR 300)", fixed = TRUE)
  testthat::expect_true(endsWith(out[[2L]], "TOLERANCEMZ=25.250001"))
  testthat::expect_identical(
    lengths(regmatches(out[[3L]], gregexpr("MS2PREC=", out[[3L]]))),
    2L
  )
  per_query <- to_massql(
    q[1:2],
    ppm = 0,
    precursor_range = rbind(c(1, 2), c(NA, NA))
  )
  testthat::expect_match(
    per_query[[1L]],
    "MS2PREC=1.5:TOLERANCEMZ=0.500001",
    fixed = TRUE
  )
  testthat::expect_false(grepl("MS2PREC", per_query[[2L]], fixed = TRUE))
  as_list <- to_massql(
    q[[3L]],
    ppm = 0,
    precursor_range = c(1, 2),
    query_sep = NULL
  )
  testthat::expect_identical(length(as_list[[1L]]), 2L)
  testthat::expect_error(
    to_massql(q, precursor_range = c(1, 2, 3)),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(q, precursor_range = rbind(c(1, 2), c(1, 2))),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(q, precursor_range = "a"),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(q, precursor_range = c(5, 1)),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(q, precursor_range = c(-1, 1)),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(q, precursor_range = c(1, Inf)),
    class = "stq_input_error"
  )
})

testthat::test_that("search_best_conjunction handles empty cands and ties", {
  empty <- search_best_conjunction(
    "A",
    character(0),
    c("A", "B"),
    list(),
    2L,
    4L
  )
  testthat::expect_identical(empty$ions, list())
  testthat::expect_true(empty$complete)

  # Equal-MCC 2-ion conjunctions are all retained when ub == st$best at depth 2
  labels <- c("A", "A", "B", "B", "B", "B")
  hits <- list(
    "10_nl" = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
    "20_frag" = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
    "30_frag" = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
    "40_frag" = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE)
  )
  res <- search_best_conjunction("A", names(hits), labels, hits, 3L, 4L)
  canon <- vapply(res$ions, canonical_ion_conjunction, character(1L))
  testthat::expect_true("20_frag & 40_frag" %in% canon)
  testthat::expect_true("20_frag & 10_nl" %in% canon)
  testthat::expect_true("40_frag & 10_nl" %in% canon)
})

testthat::test_that("extend_rule_dnf tracks completeness and ties", {
  labels <- c("A", "A", "A", "B", "B", "B")
  hits <- list(
    "10_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    "20_frag" = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
    "30_nl" = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
    "40_frag" = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  )
  mask <- rep(TRUE, length(labels))
  p <- learn_params(max_clauses = 2L, ions_max = 3L)
  # Canonical tie-break picks "20_frag" over "30_nl" and "40_frag"
  ext <- extend_rule_dnf(
    "A",
    list("10_frag"),
    names(hits),
    labels,
    hits,
    mask,
    p
  )
  testthat::expect_identical(ext$clauses, list("10_frag", "20_frag"))
  testthat::expect_true(ext$complete)
  # Empty cands exits cleanly
  no_cands <- extend_rule_dnf(
    "A",
    list("10_frag"),
    character(0),
    labels,
    hits,
    mask,
    p
  )
  testthat::expect_identical(no_cands$clauses, list("10_frag"))
  testthat::expect_true(no_cands$complete)
  # Fragment tie-break when only 20_frag vs 30_nl improve MCC equally
  ext_tie <- extend_rule_dnf(
    "A",
    list("10_frag"),
    c("30_nl", "20_frag"),
    labels,
    hits,
    mask,
    p
  )
  testthat::expect_identical(ext_tie$clauses, list("10_frag", "20_frag"))
  # Absorption drops superset clause
  ext_abs <- extend_rule_dnf(
    "A",
    list(c("10_frag", "20_frag")),
    "10_frag",
    labels,
    hits,
    mask,
    p
  )
  testthat::expect_identical(ext_abs$clauses, list("10_frag"))
  # Completeness propagates FALSE when max_nodes stops search
  set.seed(1L)
  big_labels <- rep(c("A", "B"), each = 10L)
  big_hits <- stats::setNames(
    lapply(1:10, function(i) stats::runif(20L) < 0.6),
    sprintf("%d_frag", 1:10)
  )
  p_cap <- learn_params(
    max_clauses = 2L,
    ions_max = 4L,
    search = "exhaustive",
    control = stq_control(list(max_nodes = 1L))
  )
  ext_cap <- extend_rule_dnf(
    "A",
    list("1_frag"),
    names(big_hits),
    big_labels,
    big_hits,
    rep(TRUE, 20L),
    p_cap
  )
  testthat::expect_false(ext_cap$complete)
  # NA labels handled in learn_rules(precursor_range = TRUE)
  fx <- make_learn_fixture()
  fx$labels[9L] <- NA_character_
  r_na <- learn_rules(
    fx$hits,
    fx$labels,
    fx$prec,
    learn_params(precursor_range = TRUE, max_clauses = 2L)
  )
  testthat::expect_true(all(r_na$search_complete))
})

testthat::test_that("learn_rules checks n_spec_min before precursor mask", {
  # Ion 10_frag appears in 3 spectra total (2 in class A inside prec range,
  # 1 in class B outside prec range). With n_spec_min = 3L, global support is
  # 3 >= 3 even though only 2 hits fall inside class A's precursor window.
  labels <- c("A", "A", "B", "B", "C", "C")
  prec <- c(200, 200, 200, 500, 500, 500)
  hits <- list(
    "10_frag" = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
    "20_frag" = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE)
  )
  p <- learn_params(
    n_skel_min = 2L,
    n_spec_min = 3L,
    precursor_range = TRUE,
    precision_min = 0.5,
    recall_min = 0.5,
    mcc_min = 0.5
  )
  res <- learn_rules(hits, labels, prec, p)
  testthat::expect_true("A" %in% res$skeleton)
  testthat::expect_identical(res$combined_ions[res$skeleton == "A"], "10_frag")
})

testthat::test_that("learn_rules ignores NA labels consistently across modes", {
  fx <- make_learn_fixture()
  fx_na <- fx
  fx_na$labels[9L] <- NA_character_
  fx_sub <- list(
    labels = fx$labels[1:8],
    hits = lapply(fx$hits, `[`, 1:8),
    prec = fx$prec[1:8]
  )

  p1 <- learn_params(ions_max = 1L)
  r1_na <- learn_rules(fx_na$hits, fx_na$labels, fx_na$prec, p1)
  r1_sub <- learn_rules(fx_sub$hits, fx_sub$labels, fx_sub$prec, p1)
  testthat::expect_identical(r1_na, r1_sub)
  testthat::expect_true(
    r1_na$combined_ions[r1_na$skeleton == "A"] %in% c("110_frag", "130_frag")
  )
  testthat::expect_equal(r1_na$mcc[r1_na$skeleton == "A"], 0.5774)

  for (opts in list(
    list(max_clauses = 2L),
    list(precursor_range = TRUE),
    list(n_spec_min = 3L),
    list(precursor_range = TRUE, n_spec_min = 3L)
  )) {
    p_opt <- do.call(learn_params, opts)
    testthat::expect_identical(
      learn_rules(fx_na$hits, fx_na$labels, fx_na$prec, p_opt),
      learn_rules(fx_sub$hits, fx_sub$labels, fx_sub$prec, p_opt)
    )
  }

  p_rng <- learn_params(precursor_range = TRUE)
  testthat::expect_identical(
    learn_rules(
      list("100_frag" = rep(TRUE, 3L)),
      rep(NA_character_, 3L),
      rep(300, 3L),
      p_rng
    ),
    empty_rule_table()
  )
  testthat::expect_identical(
    learn_rules(
      list("100_frag" = logical(0)),
      character(0),
      numeric(0),
      p_rng
    ),
    empty_rule_table()
  )
})

testthat::test_that("DFS, BFS, and brute force agree on 6-key tie-break", {
  labels <- c("A", "A", "A", "B", "B", "B")
  hits <- list(
    "100_frag" = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
    "101_nl" = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
    "200_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    "201_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    "300_nl" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
  )
  cands <- names(hits)
  dfs_res <- search_best_conjunction("A", cands, labels, hits, 3L, 4L)
  dfs_tab <- summarize_best_queries(
    candidates = dfs_res,
    skeleton_counts = table(labels),
    total_spectra = length(labels),
    decimals = 4L,
    dalton = 0.01,
    ppm = 0,
    intensity_min = 0,
    emit_massql = FALSE
  )
  bfs_res <- prune_skeleton_bnb("A", cands, labels, hits, 3L, 4L, 6L)
  bfs_tab <- summarize_best_queries(
    candidates = bfs_res,
    skeleton_counts = table(labels),
    total_spectra = length(labels),
    decimals = 4L,
    dalton = 0.01,
    ppm = 0,
    intensity_min = 0,
    emit_massql = FALSE
  )
  # Brute-force oracle over all non-empty subsets of size <= 3
  all_subsets <- unlist(
    lapply(1:3, function(k) utils::combn(cands, k, simplify = FALSE)),
    recursive = FALSE
  )
  bf_tp <- vapply(
    all_subsets,
    function(cl) sum(Reduce(`&`, hits[cl]) & labels == "A"),
    numeric(1L)
  )
  bf_fp <- vapply(
    all_subsets,
    function(cl) sum(Reduce(`&`, hits[cl]) & labels != "A"),
    numeric(1L)
  )
  bf_tab <- summarize_best_queries(
    candidates = list(
      skeleton = rep("A", length(all_subsets)),
      ions = all_subsets,
      tp = bf_tp,
      fp = bf_fp
    ),
    skeleton_counts = table(labels),
    total_spectra = length(labels),
    decimals = 4L,
    dalton = 0.01,
    ppm = 0,
    intensity_min = 0,
    emit_massql = FALSE
  )
  testthat::expect_identical(dfs_tab, bfs_tab)
  testthat::expect_identical(dfs_tab, bf_tab)
  testthat::expect_identical(dfs_tab$combined_ions, "200_frag")
  testthat::expect_identical(dfs_tab$massql, "")
})

testthat::test_that("2-clause greedy DNF matches brute-force second clause", {
  labels <- c(rep("A", 4L), rep("B", 4L))
  hits <- list(
    "10_frag" = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
    "20_frag" = c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    "30_frag" = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    "40_nl" = c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  )
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 2L,
    n_skel_min = 2L,
    n_spec_min = 1L,
    mcc_min = 0,
    precision_min = 0,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "exhaustive",
    max_clauses = 2L,
    precursor_range = FALSE,
    report = "full",
    validate = FALSE,
    has_background = FALSE,
    control = stq_control(list(max_nodes = 1e4))
  )
  ext <- extend_rule_dnf(
    s = "A",
    clauses = list("10_frag"),
    cands = names(hits),
    labels = labels,
    hits = hits,
    mask = rep(TRUE, length(labels)),
    p = p
  )
  testthat::expect_identical(ext$mcc, 1.0)
  testthat::expect_identical(
    clauses_expression(ext$clauses),
    "10_frag | 20_frag"
  )
})

testthat::test_that("search_best_conjunction grows buffer past 16 ties", {
  labels <- c("A", "A", "B", "B")
  hits <- stats::setNames(
    rep(list(c(TRUE, FALSE, FALSE, FALSE)), 20L),
    sprintf("%d_frag", 101:120)
  )
  res <- search_best_conjunction("A", names(hits), labels, hits, 2L, 4L)
  testthat::expect_identical(length(res$ions), 20L)
  testthat::expect_true(res$complete)
})

testthat::test_that("learn_rules supports hoisted matrix and precursor_range", {
  labels <- c("A", "A", "B", "B")
  hits <- list(
    "100_frag" = c(TRUE, TRUE, FALSE, FALSE),
    "200_frag" = c(FALSE, FALSE, TRUE, TRUE)
  )
  mat <- matrix(
    unlist(hits, use.names = FALSE),
    nrow = 4L,
    ncol = 2L,
    dimnames = list(labels, names(hits))
  )
  p <- list(
    dalton = 0.01,
    ppm = 0,
    decimals = 4L,
    intensity_min = 0,
    ions_max = 2L,
    n_skel_min = 2L,
    n_spec_min = 1L,
    mcc_min = 0,
    precision_min = 0,
    recall_min = 0,
    zero_val = 0,
    mrmr_redundancy_weight = 0.3,
    verbose = FALSE,
    feature_mode = "mz",
    search = "mrmr",
    max_clauses = 1L,
    precursor_range = TRUE,
    report = "full",
    validate = FALSE,
    has_background = FALSE,
    control = stq_control(list())
  )
  r_default <- learn_rules(hits, labels, c(300, 300, 400, 400), p)
  r_hoist <- learn_rules(
    hits,
    labels,
    c(300, 300, 400, 400),
    p,
    base_hit_mat = mat,
    emit_massql = FALSE
  )
  testthat::expect_identical(r_hoist$combined_ions, r_default$combined_ions)
  testthat::expect_identical(r_hoist$mcc, r_default$mcc)
  testthat::expect_identical(r_hoist$massql, character(nrow(r_hoist)))
})

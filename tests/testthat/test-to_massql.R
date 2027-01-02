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
  # 3-level absorption chain skips already-absorbed intermediate clause
  testthat::expect_identical(
    drop_superset_clauses(list(
      "100_frag",
      c("100_frag", "200_frag"),
      c("100_frag", "200_frag", "300_frag")
    )),
    list("100_frag")
  )
  testthat::expect_identical(
    to_massql(
      "100_frag | (100_frag & 200_frag) | (100_frag & 200_frag & 300_frag)",
      dalton = 0.01,
      ppm = 0
    ),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01"
  )
  # Multiple max-length clauses break early while preserving original order
  testthat::expect_identical(
    to_massql(
      "(100_frag & 200_frag) | (100_frag & 300_frag) | 400_frag",
      dalton = 0.01,
      ppm = 0
    ),
    paste(
      "QUERY scaninfo(MS2DATA) WHERE",
      c(
        "MS2PROD=100:TOLERANCEMZ=0.01 AND MS2PROD=200:TOLERANCEMZ=0.01",
        "MS2PROD=100:TOLERANCEMZ=0.01 AND MS2PROD=300:TOLERANCEMZ=0.01",
        "MS2PROD=400:TOLERANCEMZ=0.01"
      ),
      collapse = " ||| "
    )
  )
  # Equal-length clauses return early without absorption
  testthat::expect_identical(
    to_massql("(100_frag & 200_frag) | (300_frag & 400_frag)", 0.01, 0),
    paste(
      "QUERY scaninfo(MS2DATA) WHERE",
      c(
        "MS2PROD=100:TOLERANCEMZ=0.01 AND MS2PROD=200:TOLERANCEMZ=0.01",
        "MS2PROD=300:TOLERANCEMZ=0.01 AND MS2PROD=400:TOLERANCEMZ=0.01"
      ),
      collapse = " ||| "
    )
  )

  testthat::expect_identical(to_massql(character(0)), character(0))
  testthat::expect_identical(
    to_massql("100_frag & 50_nl", dalton = 0.01, ppm = 30, intensity_min = 5),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013:INTENSITYPERCENT=5 AND ",
      "MS2NL=50:TOLERANCEMZ=0.0115:INTENSITYPERCENT=5"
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
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.000001"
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
  # Alternatives with different windows cannot share one OR condition
  expected_or_prod <- paste0(
    "QUERY scaninfo(MS2DATA) WHERE ",
    "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
    "MS2PROD=200:TOLERANCEMZ=0.016 ||| ",
    "QUERY scaninfo(MS2DATA) WHERE ",
    "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
    "MS2PROD=300:TOLERANCEMZ=0.019"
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
    to_massql("100_frag & (50_nl | 60_nl)", dalton = 0, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEPPM=30 AND ",
      "MS2NL=(50 OR 60):TOLERANCEPPM=30"
    )
  )
  testthat::expect_identical(
    to_massql("100_frag & 200_frag | 300_frag", dalton = 0.01, ppm = 30),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.013 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.016 ||| ",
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
      collapse = " ||| "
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
      "MS2NL=50:TOLERANCEMZ=0.0115 ||| ",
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
      "MS2PROD=200:TOLERANCEMZ=0.016 ||| ",
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2NL=50:TOLERANCEMZ=0.0115"
    )
  )

  bad_massql_args <- list(
    list("100_frag", dalton = -0.01),
    list("100_frag", ppm = -1),
    list("100_frag", intensity_min = -1),
    list("100_frag", intensity_min = 101),
    list("(100_frag"),
    list("100_frag", query_sep = ""),
    list("100_frag", query_sep = NA_character_),
    list("100_frag", query_sep = 123),
    list("100_frag", query_sep = c("a", "b"))
  )
  for (args in bad_massql_args) {
    testthat::expect_error(
      do.call(to_massql, args),
      class = "stq_input_error"
    )
  }
})

testthat::test_that("to_massql supports query_sep and NULL list return", {
  testthat::expect_identical(
    to_massql(
      "100_frag & 200_frag | 300_frag",
      dalton = 0.01,
      ppm = 0,
      query_sep = "\n"
    ),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=100:TOLERANCEMZ=0.01 AND ",
      "MS2PROD=200:TOLERANCEMZ=0.01\n",
      "QUERY scaninfo(MS2DATA) WHERE ",
      "MS2PROD=300:TOLERANCEMZ=0.01"
    )
  )

  testthat::expect_identical(
    to_massql(character(0), query_sep = NULL),
    list()
  )
  testthat::expect_identical(
    to_massql(c("", NA_character_), query_sep = NULL),
    list(character(0), character(0))
  )

  structured <- to_massql(
    c(
      "100_frag & 50_nl",
      "100_frag & (200_frag | 300_frag)",
      "100_frag & 200_frag | 300_frag"
    ),
    dalton = 0.01,
    ppm = 0,
    intensity_min = 5,
    query_sep = NULL
  )
  testthat::expect_identical(
    structured,
    list(
      paste0(
        "QUERY scaninfo(MS2DATA) WHERE ",
        "MS2PROD=100:TOLERANCEMZ=0.01:INTENSITYPERCENT=5 AND ",
        "MS2NL=50:TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
      ),
      paste0(
        "QUERY scaninfo(MS2DATA) WHERE ",
        "MS2PROD=100:TOLERANCEMZ=0.01:INTENSITYPERCENT=5 AND ",
        "MS2PROD=(200 OR 300):TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
      ),
      c(
        paste0(
          "QUERY scaninfo(MS2DATA) WHERE ",
          "MS2PROD=100:TOLERANCEMZ=0.01:INTENSITYPERCENT=5 AND ",
          "MS2PROD=200:TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
        ),
        paste0(
          "QUERY scaninfo(MS2DATA) WHERE ",
          "MS2PROD=300:TOLERANCEMZ=0.01:INTENSITYPERCENT=5"
        )
      )
    )
  )
})

testthat::test_that("to_massql rejects malformed tokens and matches grammar", {
  for (q in c("bad_ion", "100_fragment", "100_frag & junk", "abc_frag")) {
    testthat::expect_error(to_massql(q), class = "stq_input_error")
  }
  testthat::expect_error(
    to_massql(list(c("100_frag", "junk"))),
    class = "stq_input_error"
  )
  testthat::expect_identical(to_massql(c("", NA_character_)), c("", ""))

  cond_pat <- paste0(
    "(MS2PROD|MS2NL)=([0-9.]+|\\([0-9.]+( OR [0-9.]+)+\\)):",
    "(TOLERANCEMZ=[0-9.]+|TOLERANCEPPM=[0-9.]+)",
    "(:INTENSITYPERCENT=[0-9.]+)?"
  )
  massql_pat <- paste0(
    "^QUERY scaninfo\\(MS2DATA\\) WHERE ",
    cond_pat,
    "( AND ",
    cond_pat,
    ")*$"
  )

  queries_out <- unlist(to_massql(
    c(
      "0.0001_nl & 108.0804_frag",
      "100_frag & (200_frag | 300_frag)",
      "(100_frag & 200_frag) | 50_nl"
    ),
    dalton = 0.01,
    ppm = 30,
    intensity_min = 5,
    query_sep = NULL
  ))
  testthat::expect_true(all(grepl(massql_pat, queries_out)))
  testthat::expect_false(any(grepl("[eE][+-]?[0-9]+", queries_out)))
  testthat::expect_false(any(grepl(" ; ", queries_out, fixed = TRUE)))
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
  # Positive dalton < 1e-12 rounds up to 1e-6 Da, never TOLERANCEMZ=0
  testthat::expect_identical(
    to_massql("100_frag", dalton = 1e-13, ppm = 0),
    "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.000001"
  )
  # Boundary case that round(..., 6L) previously rounded down below exact
  mz_edge <- 100.00000001
  exact_edge <- 0.01 + mz_edge * 30 / 1e6
  q_edge <- to_massql(
    paste0(format(mz_edge, digits = 15L), "_frag"),
    dalton = 0.01,
    ppm = 30
  )
  tol_edge <- as.numeric(sub(".*TOLERANCEMZ=", "", q_edge))
  testthat::expect_true(tol_edge >= exact_edge)
  testthat::expect_true(tol_edge - exact_edge < 1e-6)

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
  testthat::expect_true(all(tols >= exact))
  testthat::expect_true(all(tols - exact < 1e-6))
})

testthat::test_that("to_massql validates precursor_range edge cases", {
  testthat::expect_identical(
    to_massql(character(0), precursor_range = c(1, 2)),
    character(0)
  )
  testthat::expect_error(
    to_massql(character(0), precursor_range = c(5, 1)),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql("100_frag", precursor_range = c(1, NA_real_)),
    class = "stq_input_error"
  )
  testthat::expect_error(
    to_massql(
      c("100_frag", "200_frag"),
      precursor_range = rbind(c(1, 2), c(NA_real_, 3))
    ),
    class = "stq_input_error"
  )
})

testthat::test_that("format_massql_tolerance ULP snap boundary is exact", {
  step <- massql_tol_step_da
  target_steps <- 10000
  base_tol <- target_steps * step
  eps <- .Machine$double.eps
  for (d in seq(-80L, 128L, by = 8L)) {
    tol_val <- base_tol * (1 + d * eps)
    scaled <- tol_val / step
    out <- format_massql_tolerance(100, dalton = tol_val, ppm = 0, int_mod = "")
    near_exact <- abs(scaled - target_steps) <=
      massql_tol_eps_ulps * eps * max(1, abs(scaled))
    expected_steps <- if (near_exact || scaled < target_steps) {
      target_steps
    } else {
      target_steps + 1
    }
    expected_tol <- fmt_num(expected_steps * step)
    testthat::expect_identical(
      out,
      sprintf(":TOLERANCEMZ=%s", expected_tol)
    )
  }
})

testthat::test_that("4-variable Boolean AST matches absorbed DNF truth table", {
  vars <- c("10_frag", "20_frag", "30_nl", "40_nl")
  expr <- paste(
    "(10_frag | 20_frag) & (30_nl | (10_frag & 40_nl))",
    "| (20_frag & 30_nl)"
  )
  clauses <- parse_massql_dnf(expr)
  grid <- expand.grid(
    a = c(FALSE, TRUE),
    b = c(FALSE, TRUE),
    c = c(FALSE, TRUE),
    d = c(FALSE, TRUE)
  )
  for (r in seq_len(nrow(grid))) {
    env <- stats::setNames(as.logical(grid[r, ]), vars)
    a <- env[["10_frag"]]
    b <- env[["20_frag"]]
    c_v <- env[["30_nl"]]
    d <- env[["40_nl"]]
    ast_val <- ((a | b) & (c_v | (a & d))) | (b & c_v)
    dnf_val <- any(vapply(
      clauses,
      function(cl) all(env[cl]),
      logical(1L)
    ))
    testthat::expect_identical(dnf_val, ast_val)
  }
})

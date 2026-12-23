testthat::test_that("golden MIADB raw and grouped tables match in tarball", {
  raw_res <- spectra_to_queries(export = NULL)
  expected_raw <- data.frame(
    skeleton = c(
      "Cinchona",
      "Lapidilectine",
      "Ajmalicinespiro",
      "Corynantheanspiro",
      "Chanofruticosinate",
      "Kopsane",
      "Vobasine",
      "Akuammiline",
      "Macroline",
      "Sarpagine",
      "Eburna",
      "Strychnidine",
      "Akuammicine",
      "Iboga",
      "Aspidosperma",
      "Ajmalicine",
      "Aspidofractane",
      "Ervatamia",
      "Ajmaline",
      "Yohimbinoid",
      "Corynanthean"
    ),
    mcc = c(
      1,
      1,
      0.9559,
      0.9114,
      0.9114,
      0.893,
      0.7577,
      0.7327,
      0.7038,
      0.652,
      0.6508,
      0.6264,
      0.6026,
      0.5963,
      0.5681,
      0.5681,
      0.5681,
      0.5303,
      0.5156,
      0.5144,
      0.3288
    ),
    combined_ions = c(
      "129.047_frag & 134.0957_frag",
      "129.0686_frag & 155.0727_frag & 253.0902_nl",
      "124.0426_frag & 227.1165_nl",
      "108.0802_frag & 129.047_frag & 241.1309_nl",
      "210.091_frag & 251.1195_frag & 60.0221_nl & 261.0989_nl",
      "145.0797_nl & 158.0495_nl",
      "110.0603_frag & 238.1363_nl",
      "191.0968_frag & 195.091_nl",
      "129.0686_frag & 144.1059_frag & 209.14_nl",
      paste(
        "108.0802_frag & 131.0697_frag & 134.0597_frag &",
        "136.0755_frag & 143.0728_frag"
      ),
      "77.0839_nl & 185.1068_nl",
      "210.091_frag & 294.1121_frag & 144.1034_nl",
      "196.1103_frag & 17.0069_nl",
      "121.0888_frag & 72.0831_nl",
      "168.1938_frag",
      "159.0675_frag & 172.0751_frag & 230.1189_frag",
      "317.1174_frag & 150.0531_nl & 209.1024_nl",
      "140.108_frag & 226.1119_nl",
      "455.2174_nl",
      "212.1303_frag & 212.1272_nl",
      "171.1588_nl"
    ),
    massql = c(
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=129.047:TOLERANCEMZ=0.013872 AND",
        "MS2PROD=134.0957:TOLERANCEMZ=0.014023"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=129.0686:TOLERANCEMZ=0.013873 AND",
        "MS2PROD=155.0727:TOLERANCEMZ=0.014653 AND",
        "MS2NL=253.0902:TOLERANCEMZ=0.017593"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=124.0426:TOLERANCEMZ=0.013722 AND",
        "MS2NL=227.1165:TOLERANCEMZ=0.016814"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=108.0802:TOLERANCEMZ=0.013243 AND",
        "MS2PROD=129.047:TOLERANCEMZ=0.013872 AND",
        "MS2NL=241.1309:TOLERANCEMZ=0.017234"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=210.091:TOLERANCEMZ=0.016303 AND",
        "MS2PROD=251.1195:TOLERANCEMZ=0.017534 AND",
        "MS2NL=60.0221:TOLERANCEMZ=0.011801 AND",
        "MS2NL=261.0989:TOLERANCEMZ=0.017833"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2NL=145.0797:TOLERANCEMZ=0.014353 AND",
        "MS2NL=158.0495:TOLERANCEMZ=0.014742"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=110.0603:TOLERANCEMZ=0.013302 AND",
        "MS2NL=238.1363:TOLERANCEMZ=0.017145"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=191.0968:TOLERANCEMZ=0.015733 AND",
        "MS2NL=195.091:TOLERANCEMZ=0.015853"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=129.0686:TOLERANCEMZ=0.013873 AND",
        "MS2PROD=144.1059:TOLERANCEMZ=0.014324 AND",
        "MS2NL=209.14:TOLERANCEMZ=0.016275"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=108.0802:TOLERANCEMZ=0.013243 AND",
        "MS2PROD=131.0697:TOLERANCEMZ=0.013933 AND",
        "MS2PROD=134.0597:TOLERANCEMZ=0.014022 AND",
        "MS2PROD=136.0755:TOLERANCEMZ=0.014083 AND",
        "MS2PROD=143.0728:TOLERANCEMZ=0.014293"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2NL=77.0839:TOLERANCEMZ=0.012313 AND",
        "MS2NL=185.1068:TOLERANCEMZ=0.015554"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=210.091:TOLERANCEMZ=0.016303 AND",
        "MS2PROD=294.1121:TOLERANCEMZ=0.018824 AND",
        "MS2NL=144.1034:TOLERANCEMZ=0.014324"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=196.1103:TOLERANCEMZ=0.015884 AND",
        "MS2NL=17.0069:TOLERANCEMZ=0.010511"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=121.0888:TOLERANCEMZ=0.013633 AND",
        "MS2NL=72.0831:TOLERANCEMZ=0.012163"
      ),
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=168.1938:TOLERANCEMZ=0.015046",
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=159.0675:TOLERANCEMZ=0.014773 AND",
        "MS2PROD=172.0751:TOLERANCEMZ=0.015163 AND",
        "MS2PROD=230.1189:TOLERANCEMZ=0.016904"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=317.1174:TOLERANCEMZ=0.019514 AND",
        "MS2NL=150.0531:TOLERANCEMZ=0.014502 AND",
        "MS2NL=209.1024:TOLERANCEMZ=0.016274"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=140.108:TOLERANCEMZ=0.014204 AND",
        "MS2NL=226.1119:TOLERANCEMZ=0.016784"
      ),
      "QUERY scaninfo(MS2DATA) WHERE MS2NL=455.2174:TOLERANCEMZ=0.023657",
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=212.1303:TOLERANCEMZ=0.016364 AND",
        "MS2NL=212.1272:TOLERANCEMZ=0.016364"
      ),
      "QUERY scaninfo(MS2DATA) WHERE MS2NL=171.1588:TOLERANCEMZ=0.015135"
    ),
    stringsAsFactors = FALSE
  )
  testthat::expect_equal(raw_res, expected_raw, tolerance = 1e-12)

  grp_res <- spectra_to_queries(
    spectra = "grouped",
    export = NULL
  )
  expected_grp <- data.frame(
    skeleton = c(
      "Cinchona",
      "Lapidilectine.Lunduran",
      "Chanofruticosinate",
      "Kopsane",
      "Ajmalicinespiro.Corynantheanspiro",
      "Akagerane.Macroline",
      "Eburna",
      "Akuammiline.Vincorinan",
      "Sarpagine.Vobasine",
      "Strychnidine",
      "Quebrachamine.Andranginan.Iboga",
      "Akuammicine.Condylocarpan",
      "Arboricininan.Antirhinan.Vallesiachotaman",
      "Ervatamia.Indolocinchona",
      "Ajmaline.Apogeissoschizane",
      "Leuconoxane.Secoaspidosperma.Aspidofractane.Aspidosperma",
      "Yohimbinoid.Arboricinan.Corynanthean.Ajmalicine.Arbophyllininan"
    ),
    mcc = c(
      1,
      1,
      0.9114,
      0.893,
      0.8234,
      0.7523,
      0.6508,
      0.6508,
      0.6394,
      0.6264,
      0.6105,
      0.5502,
      0.5303,
      0.4953,
      0.4929,
      0.4044,
      0.3435
    ),
    combined_ions = c(
      "129.047_frag & 134.0957_frag",
      "240.1014_frag & 199.0907_nl & 223.098_nl",
      "210.091_frag & 251.1195_frag & 60.0221_nl & 261.0989_nl",
      "145.0797_nl & 158.0495_nl",
      "132.0446_frag & 142.0647_frag & 253.1312_nl",
      "169.0882_frag & 185.1405_nl & 198.1198_nl",
      "77.0839_nl & 185.1068_nl",
      "122.0962_frag & 194.0605_frag & 216.0891_frag & 167.0932_nl",
      "108.0802_frag & 164.068_frag & 217.1089_nl",
      "210.091_frag & 294.1121_frag & 144.1034_nl",
      "121.0888_frag & 188.1055_frag & 196.0759_frag",
      "196.1103_frag & 17.0069_nl",
      "117.0631_frag & 384.1529_nl",
      "140.108_frag & 226.1119_nl",
      "455.2174_nl",
      "110.0962_frag & 196.0759_frag & 88.0511_nl",
      "143.0722_nl & 239.1505_nl"
    ),
    massql = c(
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=129.047:TOLERANCEMZ=0.013872 AND",
        "MS2PROD=134.0957:TOLERANCEMZ=0.014023"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=240.1014:TOLERANCEMZ=0.017204 AND",
        "MS2NL=199.0907:TOLERANCEMZ=0.015973 AND",
        "MS2NL=223.098:TOLERANCEMZ=0.016693"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=210.091:TOLERANCEMZ=0.016303 AND",
        "MS2PROD=251.1195:TOLERANCEMZ=0.017534 AND",
        "MS2NL=60.0221:TOLERANCEMZ=0.011801 AND",
        "MS2NL=261.0989:TOLERANCEMZ=0.017833"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2NL=145.0797:TOLERANCEMZ=0.014353 AND",
        "MS2NL=158.0495:TOLERANCEMZ=0.014742"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=132.0446:TOLERANCEMZ=0.013962 AND",
        "MS2PROD=142.0647:TOLERANCEMZ=0.014262 AND",
        "MS2NL=253.1312:TOLERANCEMZ=0.017594"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=169.0882:TOLERANCEMZ=0.015073 AND",
        "MS2NL=185.1405:TOLERANCEMZ=0.015555 AND",
        "MS2NL=198.1198:TOLERANCEMZ=0.015944"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2NL=77.0839:TOLERANCEMZ=0.012313 AND",
        "MS2NL=185.1068:TOLERANCEMZ=0.015554"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=122.0962:TOLERANCEMZ=0.013663 AND",
        "MS2PROD=194.0605:TOLERANCEMZ=0.015822 AND",
        "MS2PROD=216.0891:TOLERANCEMZ=0.016483 AND",
        "MS2NL=167.0932:TOLERANCEMZ=0.015013"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=108.0802:TOLERANCEMZ=0.013243 AND",
        "MS2PROD=164.068:TOLERANCEMZ=0.014923 AND",
        "MS2NL=217.1089:TOLERANCEMZ=0.016514"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=210.091:TOLERANCEMZ=0.016303 AND",
        "MS2PROD=294.1121:TOLERANCEMZ=0.018824 AND",
        "MS2NL=144.1034:TOLERANCEMZ=0.014324"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=121.0888:TOLERANCEMZ=0.013633 AND",
        "MS2PROD=188.1055:TOLERANCEMZ=0.015644 AND",
        "MS2PROD=196.0759:TOLERANCEMZ=0.015883"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=196.1103:TOLERANCEMZ=0.015884 AND",
        "MS2NL=17.0069:TOLERANCEMZ=0.010511"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=117.0631:TOLERANCEMZ=0.013512 AND",
        "MS2NL=384.1529:TOLERANCEMZ=0.021525"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=140.108:TOLERANCEMZ=0.014204 AND",
        "MS2NL=226.1119:TOLERANCEMZ=0.016784"
      ),
      "QUERY scaninfo(MS2DATA) WHERE MS2NL=455.2174:TOLERANCEMZ=0.023657",
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2PROD=110.0962:TOLERANCEMZ=0.013303 AND",
        "MS2PROD=196.0759:TOLERANCEMZ=0.015883 AND",
        "MS2NL=88.0511:TOLERANCEMZ=0.012642"
      ),
      paste(
        "QUERY scaninfo(MS2DATA) WHERE",
        "MS2NL=143.0722:TOLERANCEMZ=0.014293 AND",
        "MS2NL=239.1505:TOLERANCEMZ=0.017175"
      )
    ),
    stringsAsFactors = FALSE
  )
  testthat::expect_equal(grp_res, expected_grp, tolerance = 1e-12)
})

testthat::test_that("golden subset pins ppm-only, da-only, intensity_min", {
  sub <- make_miadb_subset()

  res_ppm <- spectra_to_queries(
    sub,
    export = NULL,
    ions_max = 4L,
    dalton = 0,
    ppm = 30
  )
  testthat::expect_equal(
    res_ppm,
    data.frame(
      skeleton = c("Aspidosperma", "Iboga", "Corynanthean"),
      mcc = c(0.6576, 0.6216, 0.5471),
      combined_ions = c(
        "167.096_nl",
        "195.0966_frag",
        "115.0538_frag & 117.0688_frag & 130.0646_frag"
      ),
      massql = c(
        "QUERY scaninfo(MS2DATA) WHERE MS2NL=167.096:TOLERANCEPPM=30",
        "QUERY scaninfo(MS2DATA) WHERE MS2PROD=195.0966:TOLERANCEPPM=30",
        paste(
          "QUERY scaninfo(MS2DATA) WHERE",
          "MS2PROD=115.0538:TOLERANCEPPM=30 AND",
          "MS2PROD=117.0688:TOLERANCEPPM=30 AND",
          "MS2PROD=130.0646:TOLERANCEPPM=30"
        )
      ),
      stringsAsFactors = FALSE
    ),
    tolerance = 1e-12
  )

  res_da <- spectra_to_queries(
    sub,
    export = NULL,
    ions_max = 4L,
    dalton = 0.01,
    ppm = 0
  )
  testthat::expect_equal(
    res_da,
    data.frame(
      skeleton = c("Aspidosperma", "Iboga", "Corynanthean"),
      mcc = c(0.6947, 0.6896, 0.5021),
      combined_ions = c(
        "134.0951_frag & 199.1217_nl",
        "121.0935_frag & 224.1045_frag",
        "116.0562_frag & 143.0731_nl"
      ),
      massql = c(
        paste(
          "QUERY scaninfo(MS2DATA) WHERE",
          "MS2PROD=134.0951:TOLERANCEMZ=0.01 AND",
          "MS2NL=199.1217:TOLERANCEMZ=0.01"
        ),
        paste(
          "QUERY scaninfo(MS2DATA) WHERE",
          "MS2PROD=121.0935:TOLERANCEMZ=0.01 AND",
          "MS2PROD=224.1045:TOLERANCEMZ=0.01"
        ),
        paste(
          "QUERY scaninfo(MS2DATA) WHERE",
          "MS2PROD=116.0562:TOLERANCEMZ=0.01 AND",
          "MS2NL=143.0731:TOLERANCEMZ=0.01"
        )
      ),
      stringsAsFactors = FALSE
    ),
    tolerance = 1e-12
  )

  res_int <- spectra_to_queries(
    sub,
    export = NULL,
    ions_max = 4L,
    intensity_min = 10
  )
  testthat::expect_equal(
    res_int,
    data.frame(
      skeleton = c("Iboga", "Corynanthean", "Aspidosperma"),
      mcc = c(0.7347, 0.6796, 0.6425),
      combined_ions = c("122.0964_frag", "115.0536_frag", "156.0792_frag"),
      massql = c(
        paste0(
          "QUERY scaninfo(MS2DATA) WHERE ",
          "MS2PROD=122.0964:TOLERANCEMZ=0.013663:INTENSITYPERCENT=10"
        ),
        paste0(
          "QUERY scaninfo(MS2DATA) WHERE ",
          "MS2PROD=115.0536:TOLERANCEMZ=0.013452:INTENSITYPERCENT=10"
        ),
        paste0(
          "QUERY scaninfo(MS2DATA) WHERE ",
          "MS2PROD=156.0792:TOLERANCEMZ=0.014683:INTENSITYPERCENT=10"
        )
      ),
      stringsAsFactors = FALSE
    ),
    tolerance = 1e-12
  )
})

testthat::test_that("precompute_ion_hits pins closed tolerance boundaries", {
  # Binary-exact values: 1953.125 / 1e6 == 2^-9, so 128 * 2^-9 == 0.25 exact
  ppm_exact <- 1953.125
  prec <- rep(384.0, 4L)
  ok <- rep(TRUE, 4L)

  # dalton = 0.25, ppm = 1953.125 -> frag tol = nl tol = 0.50
  all_mz_both <- list(128.5, 128.5 + 1e-9, 256.5, 256.5 + 1e-9)
  hits_both <- precompute_ion_hits(
    c("128_frag", "128_nl"),
    all_mz_both,
    prec,
    ok,
    dalton = 0.25,
    ppm = ppm_exact
  )
  testthat::expect_identical(
    hits_both[["128_frag"]],
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(
    hits_both[["128_nl"]],
    c(FALSE, FALSE, TRUE, FALSE)
  )

  # dalton = 0, ppm = 1953.125 -> frag tol = 0.25; nl tol = 0.25
  all_mz_quarter <- list(128.25, 128.25 + 1e-9, 256.25, 256.25 + 1e-9)
  hits_ppm <- precompute_ion_hits(
    c("128_frag", "128_nl"),
    all_mz_quarter,
    prec,
    ok,
    dalton = 0,
    ppm = ppm_exact
  )
  testthat::expect_identical(
    hits_ppm[["128_frag"]],
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(hits_ppm[["128_nl"]], c(FALSE, FALSE, TRUE, FALSE))

  # dalton = 0.25, ppm = 0 -> tol = 0.25 for both
  hits_da <- precompute_ion_hits(
    c("128_frag", "128_nl"),
    all_mz_quarter,
    prec,
    ok,
    dalton = 0.25,
    ppm = 0
  )
  testthat::expect_identical(
    hits_da[["128_frag"]],
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(hits_da[["128_nl"]], c(FALSE, FALSE, TRUE, FALSE))

  # dalton = 0, ppm = 0 -> exact match only
  all_mz_zero <- list(128.0, 128.0 + 1e-9, 256.0, 256.0 + 1e-9)
  hits_zero <- precompute_ion_hits(
    c("128_frag", "128_nl"),
    all_mz_zero,
    prec,
    ok,
    dalton = 0,
    ppm = 0
  )
  testthat::expect_identical(
    hits_zero[["128_frag"]],
    c(TRUE, FALSE, FALSE, FALSE)
  )
  testthat::expect_identical(
    hits_zero[["128_nl"]],
    c(FALSE, FALSE, TRUE, FALSE)
  )
})

testthat::test_that("round-trip, idempotence, permutation, monotonicity hold", {
  # Round-trip spectra_to_df strips dataOrigin directory prefixes
  df_rt <- make_spectra_df(
    c("A", "B"),
    list(c(100.5, 200.25), c(150.0, 250.5)),
    list(c(40, 100), c(80, 100)),
    dataOrigin = c("/tmp/dir/a.mgf", NA_character_)
  )
  rt <- spectra_to_df(Spectra::Spectra(df_rt))
  testthat::expect_identical(rt$dataOrigin, c("a.mgf", NA_character_))
  testthat::expect_equal(rt$mz, df_rt$mz)
  testthat::expect_equal(rt$intensity, df_rt$intensity)

  # Idempotence of canonical_ion_conjunction, absorb_dnf_clauses, to_massql
  ions <- c("200_frag", "50_nl", "100_frag", "25_nl")
  c1 <- canonical_ion_conjunction(ions)
  toks <- strsplit(c1, " & ", fixed = TRUE)[[1L]]
  testthat::expect_identical(canonical_ion_conjunction(toks), c1)

  clauses <- list(c("200_frag", "100_frag"), c("100_frag", "200_frag", "50_nl"))
  testthat::expect_identical(
    absorb_dnf_clauses(absorb_dnf_clauses(clauses)),
    absorb_dnf_clauses(clauses)
  )
  expr <- "100_frag & (200_frag | 300_frag)"
  testthat::expect_identical(
    to_massql(paste0("(", expr, ") | (", expr, ")")),
    to_massql(expr)
  )

  # Permutation invariance
  set.seed(11L)
  for (i in seq_len(10L)) {
    testthat::expect_identical(canonical_ion_conjunction(sample(ions)), c1)
  }

  # Permutation invariance of precompute_ion_hits & extract_candidate_ions
  sub_df <- make_miadb_subset()
  perm <- sample(nrow(sub_df))
  qd_orig <- prepare_query_data(Spectra::Spectra(sub_df), 0)
  qd_perm <- prepare_query_data(Spectra::Spectra(sub_df[perm, ]), 0)
  test_ions <- c("122.0964_frag", "144.0807_frag", "143.065_nl")
  h_orig <- precompute_ion_hits(
    test_ions,
    qd_orig$mz,
    qd_orig$precursor_mz,
    is.finite(qd_orig$precursor_mz) & lengths(qd_orig$mz) > 0L,
    0.01,
    30
  )
  h_perm <- precompute_ion_hits(
    test_ions,
    qd_perm$mz,
    qd_perm$precursor_mz,
    is.finite(qd_perm$precursor_mz) & lengths(qd_perm$mz) > 0L,
    0.01,
    30
  )
  for (u in test_ions) {
    testthat::expect_identical(h_perm[[u]], h_orig[[u]][perm])
  }

  hm_orig <- vapply(
    test_ions,
    function(u) as.numeric(h_orig[[u]]),
    numeric(nrow(sub_df))
  )
  rownames(hm_orig) <- qd_orig$skeleton
  hm_perm <- hm_orig[perm, , drop = FALSE]
  ec_orig <- extract_candidate_ions(hm_orig, nrow(sub_df), 5L, 3L, 10L, 0, 0, 0)
  ec_perm <- extract_candidate_ions(hm_perm, nrow(sub_df), 5L, 3L, 10L, 0, 0, 0)
  testthat::expect_identical(ec_perm, ec_orig)

  # Monotonicity: wider tolerance keeps >= hits; higher intensity_min <= peaks
  h_narrow <- precompute_ion_hits(
    test_ions,
    qd_orig$mz,
    qd_orig$precursor_mz,
    is.finite(qd_orig$precursor_mz) & lengths(qd_orig$mz) > 0L,
    0.005,
    10
  )
  h_wide <- precompute_ion_hits(
    test_ions,
    qd_orig$mz,
    qd_orig$precursor_mz,
    is.finite(qd_orig$precursor_mz) & lengths(qd_orig$mz) > 0L,
    0.02,
    50
  )
  for (u in test_ions) {
    testthat::expect_true(all(h_wide[[u]] >= h_narrow[[u]]))
  }
  sp_sub <- Spectra::Spectra(sub_df)
  qd_0 <- prepare_query_data(sp_sub, 0)
  qd_20 <- prepare_query_data(sp_sub, 20)
  testthat::expect_true(all(lengths(qd_20$mz) <= lengths(qd_0$mz)))

  # Monotonicity: stricter n_skel_min or mcc_min produces subset of skeletons
  r_loose <- spectra_to_queries(
    sub_df,
    export = NULL,
    ions_max = 3L,
    n_skel_min = 5L,
    mcc_min = 0.0
  )
  r_strict <- spectra_to_queries(
    sub_df,
    export = NULL,
    ions_max = 3L,
    n_skel_min = 20L,
    mcc_min = 0.2
  )
  testthat::expect_true(all(r_strict$skeleton %in% r_loose$skeleton))
})

testthat::test_that("error paths cover check_num and MassQL parser", {
  testthat::expect_error(
    check_num(-5, "x", lower = 1),
    regexp = "`x` must be a single finite number >= 1\\.",
    class = "stq_input_error"
  )
  for (bad_q in c(
    "100_frag &",
    "& 100_frag",
    ")100_frag",
    "100_frag 200_frag",
    "100_frag)"
  )) {
    testthat::expect_error(to_massql(bad_q), class = "stq_input_error")
  }
})

testthat::test_that("boundary guards cover MCC, empty hits, mixed OR", {
  # NA propagation in calc_mcc_vec
  testthat::expect_identical(
    calc_mcc_vec(c(3, NA_real_), c(0, 0), 3, 6),
    c(1, NA_real_)
  )

  # Empty ion list and empty/non-finite peak matrices in hit matching
  testthat::expect_identical(
    precompute_ion_hits(character(0), list(100), 300, TRUE, 0.01, 30),
    stats::setNames(list(), character(0))
  )
  testthat::expect_identical(
    match_fragment_hits(100, list(numeric(0)), 0.01, 30, 1L),
    list(FALSE)
  )
  testthat::expect_identical(
    match_fragment_hits(100, list(c(NA_real_, Inf)), 0.01, 30, 1L),
    list(FALSE)
  )
  testthat::expect_identical(
    match_nl_hits(50, list(numeric(0)), 300, 1L, 0.01, 30, 1L),
    list(FALSE)
  )
  testthat::expect_identical(
    match_nl_hits(50, list(c(NA_real_, Inf)), 300, 1L, 0.01, 30, 1L),
    list(FALSE)
  )

  # Mixed frag/nl OR clauses cannot be factored into a single MassQL condition
  testthat::expect_identical(
    to_massql("100_frag | 50_nl", dalton = 0.01, ppm = 0),
    paste0(
      "QUERY scaninfo(MS2DATA) WHERE MS2PROD=100:TOLERANCEMZ=0.01 ||| ",
      "QUERY scaninfo(MS2DATA) WHERE MS2NL=50:TOLERANCEMZ=0.01"
    )
  )

  # extract_candidate_ions returns empty when qualifying groups lack all ions
  mat_small_only <- matrix(
    c(10, 10, 0, 0),
    nrow = 4L,
    ncol = 1L,
    dimnames = list(c("Small1", "Small2", "Qual", "Qual"), "100_frag")
  )
  testthat::expect_identical(
    extract_candidate_ions(mat_small_only, 4L, 2L, 2L, 3L, 0, 0, 0),
    list()
  )

  # select_forward_mrmr_ions handles empty remaining and zero-TP conjunctions
  sub_mat <- matrix(
    c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
    nrow = 4L,
    ncol = 2L
  )
  neg_mat <- sub_mat[3:4, , drop = FALSE]
  is_group <- c(TRUE, TRUE, FALSE, FALSE)
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = 1:2,
      cand_mcc = c(0, 1),
      sub_mat = sub_mat,
      neg_mat = neg_mat,
      is_group = is_group,
      ions_max = 3L
    ),
    1:2
  )
  testthat::expect_identical(
    select_forward_mrmr_ions(
      selected = 1L,
      cand_mcc = c(0, 1),
      sub_mat = sub_mat,
      neg_mat = neg_mat,
      is_group = is_group,
      ions_max = 2L
    ),
    1:2
  )
})

testthat::test_that("parse_formula parses and rejects formulas", {
  testthat::expect_identical(
    parse_formula("C20H25N2O"),
    c(C = 20L, H = 25L, N = 2L, O = 1L)
  )
  testthat::expect_identical(parse_formula("CH4"), c(C = 1L, H = 4L))
  testthat::expect_identical(parse_formula("C2H6C"), c(C = 3L, H = 6L))
  testthat::expect_null(parse_formula(NA_character_))
  testthat::expect_null(parse_formula(""))
  testthat::expect_null(parse_formula(c("C", "H")))
  testthat::expect_null(parse_formula("c2h6"))
  testthat::expect_null(parse_formula("C2Xx3"))
})

testthat::test_that("formula arithmetic, masses, and Hill formatting", {
  a <- c(C = 2L, H = 6L, O = 1L)
  b <- c(H = 2L, O = 1L)
  testthat::expect_identical(formula_add(a, b, -1L), c(C = 2L, H = 4L, O = 0L))
  testthat::expect_identical(
    formula_add(b, c(N = 1L)),
    c(H = 2L, O = 1L, N = 1L)
  )
  testthat::expect_equal(
    formula_mass(c(H = 2L, O = 1L)),
    18.0105646837,
    tolerance = 1e-9
  )
  m <- rbind(
    c(C = 10L, H = 10L, N = 1L, O = 0L),
    c(C = 0L, H = 2L, N = 0L, O = 1L)
  )
  testthat::expect_identical(format_formula_matrix(m), c("C10H10N", "H2O"))
  testthat::expect_identical(
    format_formula_matrix(cbind(O = 1L, H = 2L)),
    "H2O"
  )
})

testthat::test_that("parse_inchi_formula handles salts, charge and protons", {
  testthat::expect_null(parse_inchi_formula(NA_character_))
  testthat::expect_null(parse_inchi_formula("C2H6O"))
  testthat::expect_null(parse_inchi_formula(c("InChI=1S/CH4", "x")))
  testthat::expect_null(parse_inchi_formula("InChI=1S/Xx2/c1-2"))
  neutral <- parse_inchi_formula("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
  testthat::expect_identical(neutral$counts, c(C = 2L, H = 6L, O = 1L))
  testthat::expect_identical(neutral$charge, 0L)
  salt <- parse_inchi_formula(
    "InChI=1S/C20H24N2O2.ClH/c1-3-13;/h4-6;1H"
  )
  testthat::expect_identical(salt$counts, c(C = 20L, H = 24L, N = 2L, O = 2L))
  cation <- parse_inchi_formula("InChI=1S/C20H25N2O/c1-3/h3-7H/q+1/b13-3-")
  testthat::expect_identical(cation$charge, 1L)
  multi_q <- parse_inchi_formula(
    "InChI=1S/Cl.C4H12N/c;1-5(2,3)4/h;1-4H3/q-1;+1"
  )
  testthat::expect_identical(multi_q$counts, c(C = 4L, H = 12L, N = 1L))
  testthat::expect_identical(multi_q$charge, 1L)
  bad_q <- parse_inchi_formula("InChI=1S/CH4/h1H4/qx")
  testthat::expect_identical(bad_q$charge, 0L)
  prot <- parse_inchi_formula("InChI=1S/C2H7N/c1-3-2/h3H,1-2H3/p+1")
  testthat::expect_identical(prot$counts[["H"]], 8L)
  testthat::expect_identical(prot$charge, 1L)
  no_h <- parse_inchi_formula("InChI=1S/C/p+1")
  testthat::expect_identical(no_h$counts[["H"]], 1L)
  zero_p <- parse_inchi_formula("InChI=1S/CH4/h1H4/p+0")
  testthat::expect_identical(zero_p$counts[["H"]], 4L)
  stoich <- parse_inchi_formula("InChI=1S/2C3H7O/c")
  testthat::expect_identical(stoich$counts, c(C = 3L, H = 7L, O = 1L))
  no_carbon <- parse_inchi_formula("InChI=1S/H2O/h1H2")
  testthat::expect_identical(no_carbon$counts, c(H = 2L, O = 1L))
})

testthat::test_that("parse_adduct parses common adducts", {
  testthat::expect_null(parse_adduct(NA_character_))
  testthat::expect_null(parse_adduct(c("[M+H]+", "[M]+")))
  testthat::expect_null(parse_adduct("M+H"))
  testthat::expect_null(parse_adduct("[M+Xx]+"))
  h <- parse_adduct("[M+H]+")
  testthat::expect_identical(h$mult, 1L)
  testthat::expect_identical(h$charge, 1L)
  testthat::expect_identical(h$delta, c(H = 1L))
  testthat::expect_identical(parse_adduct("[M]+")$delta, integer(0))
  testthat::expect_identical(parse_adduct("[M-H]-")$charge, -1L)
  testthat::expect_identical(parse_adduct("[2M+Na]+")$mult, 2L)
  testthat::expect_identical(parse_adduct("[M+2H]2+")$charge, 2L)
  testthat::expect_identical(parse_adduct("[M+2H]2+")$delta, c(H = 2L))
  testthat::expect_identical(
    parse_adduct("[M + H - H2O]+")$delta,
    c(H = -1L, O = -1L)
  )
})

testthat::test_that("precursor_ion_formula derives and checks ion formulas", {
  inchi <- "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
  mh <- formula_mass(c(C = 2L, H = 7L, O = 1L)) - electron_mass_da
  ion <- precursor_ion_formula(
    inchi = inchi,
    adduct = "[M+H]+",
    precursor_mz = mh
  )
  testthat::expect_identical(ion$counts, c(C = 2L, H = 7L, O = 1L))
  testthat::expect_identical(ion$charge, 1L)
  testthat::expect_equal(ion$mz, mh)
  testthat::expect_null(
    precursor_ion_formula(inchi = inchi, adduct = "[M+H]+", precursor_mz = 60)
  )
  testthat::expect_null(
    precursor_ion_formula(inchi = inchi, adduct = "[M+H]+", precursor_mz = NA)
  )
  testthat::expect_null(
    precursor_ion_formula(inchi = NA, adduct = "[M+H]+", precursor_mz = mh)
  )
  # No adduct: [M+H]+ or [M-H]- inferred from the precursor m/z
  testthat::expect_identical(
    precursor_ion_formula(inchi = inchi, precursor_mz = mh)$charge,
    1L
  )
  m_h <- formula_mass(c(C = 2L, H = 5L, O = 1L)) + electron_mass_da
  testthat::expect_identical(
    precursor_ion_formula(inchi = inchi, precursor_mz = m_h)$charge,
    -1L
  )
  # Explicit formula takes precedence over InChI
  testthat::expect_identical(
    precursor_ion_formula(
      inchi = "InChI=1S/CH4/h1H4",
      formula = "C2H6O",
      adduct = "[M+H]+",
      precursor_mz = mh
    )$counts,
    c(C = 2L, H = 7L, O = 1L)
  )
  testthat::expect_null(
    precursor_ion_formula(formula = "Xx", adduct = "[M+H]+", precursor_mz = mh)
  )
  # Permanent cation: structure is the ion whatever the adduct says
  cat_inchi <- "InChI=1S/C4H12N/c1-5(2,3)4/h1-4H3/q+1"
  cat_mz <- formula_mass(c(C = 4L, H = 12L, N = 1L)) - electron_mass_da
  testthat::expect_identical(
    precursor_ion_formula(
      inchi = cat_inchi,
      adduct = "[M+H]+",
      precursor_mz = cat_mz
    )$counts,
    c(C = 4L, H = 12L, N = 1L)
  )
  # Doubly charged and impossible adducts are rejected
  testthat::expect_null(
    precursor_ion_formula(inchi = inchi, adduct = "[M+2H]2+", precursor_mz = mh)
  )
  testthat::expect_null(
    precursor_ion_formula(
      inchi = "InChI=1S/CH4/h1H4",
      adduct = "[M+H-H2O]+",
      precursor_mz = 10
    )
  )
  # An adduct may remove an element entirely: ethanol [M+H-H2O]+ is C2H5+
  c2h5 <- formula_mass(c(C = 2L, H = 5L)) - electron_mass_da
  dehydrated <- precursor_ion_formula(
    inchi = inchi,
    adduct = "[M+H-H2O]+",
    precursor_mz = c2h5
  )
  testthat::expect_identical(dehydrated$counts[["O"]], 0L)
  testthat::expect_equal(dehydrated$mz, c2h5)
})

testthat::test_that("subformula enumeration and RDBE", {
  enum <- enumerate_subformula_cores(c(C = 2L, H = 6L, O = 1L))
  testthat::expect_identical(nrow(enum$cores), 6L)
  testthat::expect_identical(colnames(enum$cores), c("C", "O"))
  cores <- cbind(C = 6L, N = 1L, Si = 1L, P = 1L, B = 1L, Cl = 1L)
  testthat::expect_equal(unname(formula_rdbe(cores, 4L)), 7 - 5 / 2 + 3 / 2 + 1)
  testthat::expect_equal(unname(formula_rdbe(cbind(O = 1L), 2L)), 0)
})

testthat::test_that("annotate_peak_formulas assigns closest valid subformula", {
  ion <- list(counts = c(C = 10L, H = 13L, N = 2L), charge = 1L)
  c10h10n <- formula_mass(c(C = 10L, H = 10L, N = 1L)) - electron_mass_da
  ann <- annotate_peak_formulas(c(c10h10n + 0.0005, 99.9, NA), ion)
  testthat::expect_identical(nrow(ann), 1L)
  testthat::expect_identical(ann$peak, 1L)
  testthat::expect_identical(ann$formula, "C10H10N")
  testthat::expect_identical(ann$loss_formula, "H3N")
  testthat::expect_equal(ann$loss_mass, 17.0265491, tolerance = 1e-6)
  # Precursor peak itself, unexplained or non-finite peaks give no rows
  prec <- formula_mass(ion$counts) - electron_mass_da
  testthat::expect_identical(nrow(annotate_peak_formulas(prec, ion)), 0L)
  testthat::expect_identical(nrow(annotate_peak_formulas(NA_real_, ion)), 0L)
  testthat::expect_identical(nrow(annotate_peak_formulas(5.5, ion)), 0L)
  # Ions without hydrogen
  co2 <- list(counts = c(C = 1L, O = 2L), charge = 1L)
  co <- formula_mass(c(C = 1L, O = 1L)) - electron_mass_da
  testthat::expect_identical(annotate_peak_formulas(co, co2)$formula, "CO")
  cho <- formula_mass(c(C = 1L, H = 1L, O = 1L)) - electron_mass_da
  testthat::expect_identical(nrow(annotate_peak_formulas(cho, co2)), 0L)
  # Saturated even-electron ions (RDBE = -0.5) are valid: NH4+ from C2H8N+
  amine <- list(counts = c(C = 2L, H = 8L, N = 1L), charge = 1L)
  nh4 <- formula_mass(c(H = 4L, N = 1L)) - electron_mass_da
  testthat::expect_identical(annotate_peak_formulas(nh4, amine)$formula, "H4N")
  # Negative-mode ions add the electron mass
  neg <- list(counts = c(C = 2L, H = 5L, O = 2L), charge = -1L)
  hcoo <- formula_mass(c(C = 1L, H = 1L, O = 2L)) + electron_mass_da
  testthat::expect_identical(annotate_peak_formulas(hcoo, neg)$formula, "CHO2")
})

testthat::test_that("a placeholder formula falls back to the InChI", {
  df <- make_formula_df()
  df$FORMULA <- "N/A"
  ions <- spectra_ion_formulas(Spectra::Spectra(df), 10, 0.002)
  testthat::expect_false(is.null(ions[[1L]]))
})

testthat::test_that("spectra_char_var returns NA when variables are absent", {
  sp <- Spectra::Spectra(make_two_class_df())
  testthat::expect_identical(
    spectra_char_var(sp, c("INCHI", "inchi")),
    rep(NA_character_, 4L)
  )
  testthat::expect_identical(spectra_char_var(sp, "SKELETON"), sp$SKELETON)
})

testthat::test_that("discover_formula_ions builds formula-annotated tokens", {
  sp <- Spectra::Spectra(make_formula_df())
  d <- discover_formula_ions(
    sp,
    decimals = 4L,
    intensity_min = 0,
    n_spec_min = 2L,
    zero_val = 0,
    formula_ppm = 10,
    formula_dalton = 0.002
  )
  testthat::expect_identical(d$n_annotated, 4L)
  testthat::expect_true(all(c("144.0808_frag", "17.0265_nl") %in% d$ions))
  testthat::expect_identical(d$formulas[["144.0808_frag"]], "[C10H10N]+")
  testthat::expect_identical(d$formulas[["17.0265_nl"]], "-H3N")
  # Intensity filtering removes minor peaks before counting
  d_int <- discover_formula_ions(sp, 4L, 40, 2L, 0, 10, 0.002)
  testthat::expect_false("118.0651_frag" %in% d_int$ions)
  # Summed intensity filter and support filter
  d_zero <- discover_formula_ions(sp, 4L, 0, 2L, 1e6, 10, 0.002)
  testthat::expect_identical(d_zero$ions, character(0))
  d_none <- discover_formula_ions(sp, 4L, 0, 50L, 0, 10, 0.002)
  testthat::expect_identical(d_none$ions, character(0))
  # No annotatable spectra
  df <- make_formula_df()
  df$INCHI <- NA_character_
  d_empty <- discover_formula_ions(
    Spectra::Spectra(df),
    4L,
    0,
    1L,
    0,
    10,
    0.002
  )
  testthat::expect_identical(d_empty$n_annotated, 0L)
  testthat::expect_identical(d_empty$ions, character(0))
  df$INCHI <- make_formula_df()$INCHI
  df$mz[1:5] <- list(numeric(0), NaN, NaN, NaN, NaN)
  df$intensity[1:5] <- list(numeric(0), 1, 1, 1, 1)
  d_nan <- discover_formula_ions(Spectra::Spectra(df), 4L, 0, 1L, 0, 10, 0.002)
  testthat::expect_identical(d_nan$ions, character(0))
  df2 <- make_formula_df()
  df2$mz[1:5] <- list(150.5, 150.5, 150.5, 150.5, 150.5)
  df2$intensity[1:5] <- list(1, 1, 1, 1, 1)
  d_unexp <- discover_formula_ions(
    Spectra::Spectra(df2),
    4L,
    0,
    1L,
    0,
    10,
    0.002
  )
  testthat::expect_identical(d_unexp$n_annotated, 0L)
})

testthat::test_that("formula labels name every formula a condition matches", {
  # Losses CH3NO (45.0215), C2H5O (45.0340) and C2H7N (45.0578)
  ion <- c(C = 10L, H = 15L, N = 2L, O = 1L)
  prec <- formula_mass(ion) - electron_mass_da
  loss <- c(
    formula_mass(c(C = 1L, H = 3L, N = 1L, O = 1L)),
    formula_mass(c(C = 2L, H = 5L, O = 1L)),
    formula_mass(c(C = 2L, H = 7L, N = 1L))
  )
  df <- make_spectra_df(
    skeleton = rep(c("A", "B"), each = 3L),
    mz = c(rep(list(prec - loss[[1L]]), 3L), as.list(prec - loss)),
    precursorMz = rep(prec, 6L),
    FORMULA = rep("C10H14N2O", 6L),
    ADDUCT = rep("[M+H]+", 6L)
  )
  label <- function(dalton) {
    d <- discover_formula_ions(
      Spectra::Spectra(df),
      decimals = 4L,
      intensity_min = 0,
      n_spec_min = 3L,
      zero_val = 0,
      formula_ppm = 0,
      formula_dalton = 0.002,
      dalton = dalton,
      ppm = 0
    )
    d$formulas[["45.0215_nl"]]
  }
  testthat::expect_identical(label(0.002), "-CH3NO")
  testthat::expect_identical(label(0.02), "-CH3NO/-C2H5O")
})

testthat::test_that("expression_formulas maps tokens to formula labels", {
  f <- c("144.0808_frag" = "[C10H10N]+", "17.0265_nl" = "-H3N")
  testthat::expect_identical(
    expression_formulas(
      c("144.0808_frag & 17.0265_nl | 99_frag", NA, ""),
      f
    ),
    c("[C10H10N]+ & -H3N | 99_frag", NA, NA)
  )
})

testthat::test_that("formula mode recovers theoretical m/z of MIADB ions", {
  sub_df <- make_miadb_subset(c("Iboga", "Aspidosperma"))
  sp <- Spectra::Spectra(sub_df)
  ions <- spectra_ion_formulas(sp, ppm = 10, dalton = 0.002)
  testthat::expect_true(mean(!vapply(ions, is.null, logical(1L))) > 0.9)
  d <- discover_formula_ions(sp, 4L, 0, 3L, 0, 10, 0.002)
  testthat::expect_identical(
    d$formulas[["144.0808_frag"]],
    "[C10H10N]+/[C7H12O3]+"
  )
  testthat::expect_identical(
    d$formulas[["130.0651_frag"]],
    "[C9H8N]+/[C6H10O3]+"
  )
})

testthat::test_that("negative-mode discovery labels anions", {
  inchi <- "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)"
  prec <- formula_mass(c(C = 2L, H = 3L, O = 2L)) + electron_mass_da
  oh <- formula_mass(c(H = 1L, O = 1L)) + electron_mass_da
  df <- make_spectra_df(
    skeleton = c("A", "A"),
    mz = list(oh, oh),
    precursorMz = rep(prec, 2L),
    INCHI = rep(inchi, 2L),
    ADDUCT = rep("[M-H]-", 2L)
  )
  d <- discover_formula_ions(Spectra::Spectra(df), 4L, 0, 2L, 0, 10, 0.002)
  testthat::expect_true("[HO]-" %in% d$formulas)
})

testthat::test_that("formula edge cases: Na/K RDBE, H-only, InChI, empty", {
  # Na and K act as monovalent in RDBE
  cores_alk <- cbind(C = 2L, Na = 1L, K = 1L)
  testthat::expect_equal(unname(formula_rdbe(cores_alk, 2L)), 2 - 4 / 2 + 1)
  # H-only ion enumeration and annotation
  h_enum <- enumerate_subformula_cores(c(H = 3L))
  testthat::expect_identical(dim(h_enum$cores), c(1L, 0L))
  testthat::expect_identical(h_enum$masses, 0.0)
  h_ion <- list(counts = c(H = 3L), charge = 1L)
  h_mz <- formula_mass(c(H = 1L)) - electron_mass_da
  ann_h <- annotate_peak_formulas(h_mz, h_ion)
  testthat::expect_identical(ann_h$formula, "H")
  testthat::expect_identical(ann_h$loss_formula, "H2")
  # Empty formula is never assigned in negative mode near electron mass
  neg_ion <- list(counts = c(C = 1L, H = 2L, O = 1L), charge = -1L)
  testthat::expect_identical(
    nrow(annotate_peak_formulas(electron_mass_da, neg_ion)),
    0L
  )
  # Empty when all core masses exceed max(mz) - e_shift + max(tol)
  tiny_ion <- list(counts = c(C = 1L, O = 1L), charge = -1L)
  testthat::expect_identical(
    nrow(annotate_peak_formulas(1e-4, tiny_ion, ppm = 0, dalton = 0)),
    0L
  )
  # parse_inchi_formula edge cases
  testthat::expect_null(parse_inchi_formula("InChI=1S/"))
  testthat::expect_null(parse_inchi_formula("InChI=1S//c1"))
  mixed <- parse_inchi_formula("InChI=1S/Xx.C2H6/h;1H")
  testthat::expect_identical(mixed$counts, c(C = 2L, H = 6L))
  short_q <- parse_inchi_formula("InChI=1S/C.C4H10/q+1")
  testthat::expect_identical(short_q$counts, c(C = 4L, H = 10L))
  testthat::expect_identical(short_q$charge, 0L)
})

testthat::test_that("formula parsing handles spaces, charges, and salts", {
  # spectra_char_var trims whitespace while preserving NA
  df_ws <- make_two_class_df()
  df_ws$FORMULA <- c("  C2H6O  ", " N/A ", NA_character_, " C20H18NO4+ ")
  testthat::expect_identical(
    spectra_char_var(Spectra::Spectra(df_ws), "FORMULA"),
    c("C2H6O", NA_character_, NA_character_, "C20H18NO4+")
  )

  # Trailing charge on FORMULA is accepted; invalid FORMULA falls back to InChI
  berb_mz <- formula_mass(c(C = 20L, H = 18L, N = 1L, O = 4L)) -
    electron_mass_da
  berb_ion <- precursor_ion_formula(
    formula = "C20H18NO4+",
    adduct = "[M]+",
    precursor_mz = berb_mz
  )
  testthat::expect_identical(
    berb_ion$counts,
    c(C = 20L, H = 18L, N = 1L, O = 4L)
  )
  testthat::expect_identical(berb_ion$charge, 1L)

  fb_ion <- precursor_ion_formula(
    inchi = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3",
    formula = "invalid_formula",
    adduct = "[M+H]+",
    precursor_mz = formula_mass(c(C = 2L, H = 7L, O = 1L)) - electron_mass_da
  )
  testthat::expect_identical(fb_ion$counts, c(C = 2L, H = 7L, O = 1L))

  # Multi-component salt: /q uses stoichiometric k*z; /p is not blindly applied
  # to the permanently charged main component (Berberine chloride / Na benzoate)
  berb_salt <- parse_inchi_formula(
    "InChI=1S/C20H18NO4.ClH/c1/h1/q+1;/p-1"
  )
  testthat::expect_identical(
    berb_salt$counts,
    c(C = 20L, H = 18L, N = 1L, O = 4L)
  )
  testthat::expect_identical(berb_salt$charge, 1L)

  q_mult <- parse_inchi_formula("InChI=1S/2Cl.C4H12N2/c;1/h;1/q2*-1;+2")
  testthat::expect_identical(q_mult$counts, c(C = 4L, H = 12L, N = 2L))
  testthat::expect_identical(q_mult$charge, 2L)

  # Sodium benzoate salt: secondary proton-adjusted candidate matches C7H5O2-
  benz_mz <- formula_mass(c(C = 7L, H = 5L, O = 2L)) + electron_mass_da
  benz_ion <- precursor_ion_formula(
    inchi = "InChI=1S/C7H6O2.Na/c8-7(9)6-4-2-1-3-5-6/h1-5H,(H,8,9);/q;+1/p-1",
    precursor_mz = benz_mz
  )
  testthat::expect_identical(benz_ion$counts, c(C = 7L, H = 5L, O = 2L))
  testthat::expect_identical(benz_ion$charge, -1L)

  # Negative trailing charge and explicit charge magnitude on FORMULA
  benz_neg <- precursor_ion_formula(
    formula = "C7H5O2-",
    adduct = "[M]-",
    precursor_mz = benz_mz
  )
  testthat::expect_identical(benz_neg$counts, c(C = 7L, H = 5L, O = 2L))
  testthat::expect_identical(benz_neg$charge, -1L)

  benz_neg1 <- precursor_ion_formula(
    formula = "C7H5O2-1",
    adduct = "[M]-",
    precursor_mz = benz_mz
  )
  testthat::expect_identical(benz_neg1$counts, c(C = 7L, H = 5L, O = 2L))
  testthat::expect_identical(benz_neg1$charge, -1L)

  testthat::expect_null(
    precursor_ion_formula(formula = "C4H12N2+2", precursor_mz = 45.0)
  )

  # Multi-component salt with /p whose main component lacks hydrogen
  hco3_mz <- formula_mass(c(C = 1L, H = 1L, O = 3L)) + electron_mass_da
  hco3_ion <- precursor_ion_formula(
    inchi = "InChI=1S/CO3.Na/c2-1(3)4;/q-2;+1/p+1",
    precursor_mz = hco3_mz
  )
  testthat::expect_identical(hco3_ion$counts, c(C = 1L, O = 3L, H = 1L))
  testthat::expect_identical(hco3_ion$charge, -1L)

  # H-only ion must not fail indexing enum_cache[[""]]
  h3_mz <- formula_mass(c(H = 3L)) - electron_mass_da
  df_h <- make_spectra_df(
    skeleton = "H",
    mz = list(formula_mass(c(H = 1L)) - electron_mass_da),
    intensity = list(100),
    precursorMz = h3_mz,
    FORMULA = "H3+",
    ADDUCT = "[M]+"
  )
  d_h <- discover_formula_ions(
    Spectra::Spectra(df_h),
    decimals = 4L,
    intensity_min = 0,
    n_spec_min = 1L,
    zero_val = 0,
    formula_ppm = 10,
    formula_dalton = 0.002
  )
  testthat::expect_identical(d_h$n_annotated, 1L)
})

testthat::test_that("window_formula_labels checks tolerance and NL sign", {
  tab <- data.frame(
    token = c("100_frag", "50_nl", "50_nl", "100.01_frag"),
    label = c("[A]+", "-B", "-ZERO", "[FAR]+"),
    mz = c(100.0, 10.0, 0.0, 100.01 + 1e-12),
    observed = c(100.0, 50.0, 50.0, 100.01 + 1e-12),
    prec = c(NA_real_, 60.0, 50.0, NA_real_),
    stringsAsFactors = FALSE
  )
  lbls <- window_formula_labels(
    c("100_frag", "50_nl"),
    tab,
    dalton = 0.01,
    ppm = 0
  )
  testthat::expect_identical(lbls[["100_frag"]], "[A]+")
  testthat::expect_identical(lbls[["50_nl"]], "-B/-ZERO")
  # A separate 50_nl token must not borrow labels from rows with prec - 50 <= 0
  tab2 <- data.frame(
    token = c("50.0001_nl", "50_nl"),
    label = c("-VALID", "-BADPREC"),
    mz = c(29.9999, 0.0),
    observed = c(50.0001, 50.0),
    prec = c(80.0, 50.0),
    stringsAsFactors = FALSE
  )
  lbls2 <- window_formula_labels("50.0001_nl", tab2, dalton = 0.01, ppm = 0)
  testthat::expect_identical(lbls2[["50.0001_nl"]], "-VALID")
  # Exact ULP parity with match_nl_hits() when prec >> mz_k
  prec <- 500.3
  nl <- 495.2
  tol <- 0.01
  tmz <- prec - nl
  for (k in -5:5) {
    mz_k <- tmz - tol + k * .Machine$double.eps * tmz
    tab_k <- data.frame(
      token = c("495.2_nl", "495.19_nl"),
      label = c("-OWN", "-NEIGHBOR"),
      mz = c(tmz, mz_k),
      observed = c(nl, prec - mz_k),
      prec = c(prec, prec),
      stringsAsFactors = FALSE
    )
    m_hit <- match_nl_hits(
      nl,
      list(mz_k),
      prec,
      1L,
      dalton = tol,
      ppm = 0,
      n_spec = 1L
    )[[1L]]
    w_hit <- grepl(
      "-NEIGHBOR",
      window_formula_labels("495.2_nl", tab_k, dalton = tol, ppm = 0)[[
        "495.2_nl"
      ]],
      fixed = TRUE
    )
    testthat::expect_identical(w_hit, m_hit)
  }
})

testthat::test_that("subformula RDBE tie-break favors even-electron ions", {
  # C4H2N+ (RDBE = 4.5, even-electron) vs H4N2O2+ (RDBE = 0.0, odd-electron)
  # are adjacent subformulas of C4H8N2O2+ with no candidates between them
  ion <- list(counts = c(C = 4L, H = 8L, N = 2L, O = 2L), charge = 1L)
  m_even <- formula_mass(c(C = 4L, H = 2L, N = 1L)) - electron_mass_da
  m_odd <- formula_mass(c(H = 4L, N = 2L, O = 2L)) - electron_mass_da
  mid_mz <- (m_even + m_odd) / 2
  ann <- annotate_peak_formulas(mid_mz, ion, ppm = 0, dalton = 0.01)
  testthat::expect_identical(ann$formula, "C4H2N")

  # Equal error and equal even-electron parity breaks ties by orig_idx:
  # CHO+ (29.00219, orig = 17) vs HN2+ (29.01342, orig = 11)
  m_cho <- formula_mass(c(C = 1L, H = 1L, O = 1L)) - electron_mass_da
  m_hn2 <- formula_mass(c(H = 1L, N = 2L)) - electron_mass_da
  ann_tie <- annotate_peak_formulas(
    (m_cho + m_hn2) / 2,
    ion,
    ppm = 0,
    dalton = 0.01
  )
  testthat::expect_identical(ann_tie$formula, "HN2")
})

testthat::test_that("windowed subformula search matches brute force", {
  counts <- c(C = 6L, H = 8L, N = 2L, O = 2L, S = 1L, P = 1L, Cl = 1L)
  ion <- list(counts = counts, charge = 1L)
  enum <- enumerate_subformula_cores(counts)
  peak_mz <- c(
    formula_mass(c(C = 3L, H = 4L, N = 1L, O = 1L)) - electron_mass_da + 0.0003,
    formula_mass(c(C = 4L, H = 4L, S = 1L)) - electron_mass_da - 0.0004,
    formula_mass(c(C = 2L, H = 3L, Cl = 1L, O = 1L)) - electron_mass_da,
    formula_mass(c(C = 1L, H = 4L, P = 1L, N = 1L)) - electron_mass_da + 0.0001
  )
  fast_ann <- annotate_peak_formulas(
    peak_mz,
    ion,
    ppm = 15,
    dalton = 0.003,
    enum = enum
  )

  # Brute-force oracle scanning every core without findInterval windowing
  h_max <- ion$counts[["H"]]
  m_h <- element_masses_da[["H"]]
  e_shift <- -electron_mass_da
  prec_mass <- formula_mass(counts)
  bf_rows <- list()
  for (i in seq_along(peak_mz)) {
    tol_i <- peak_mz[i] * 15 / 1e6 + 0.003
    h_c <- round((peak_mz[i] - e_shift - enum$masses) / m_h)
    theo_c <- h_c * m_h + enum$masses + e_shift
    err_c <- abs(theo_c - peak_mz[i])
    rdbe_c <- enum$rdbe0 - h_c / 2
    valid <- (enum$nonempty | h_c > 0L) &
      h_c >= 0 &
      h_c <= h_max &
      err_c <= tol_i &
      rdbe_c >= -0.5
    sc <- round(err_c, 9L) + ((rdbe_c %% 1) == 0) * 1e-12
    sc[!valid] <- Inf
    min_sc <- min(sc)
    if (is.finite(min_sc)) {
      tied <- which(sc == min_sc)
      best <- tied[which.min(enum$orig_idx[tied])]
      fc <- cbind(enum$cores[best, , drop = FALSE], H = as.integer(h_c[best]))
      ic <- counts[colnames(fc)]
      lc <- -sweep(fc, 2L, ic, "-")
      if (any(lc != 0L)) {
        fm <- as.numeric(fc %*% element_masses_da[colnames(fc)])
        bf_rows[[length(bf_rows) + 1L]] <- data.frame(
          peak = i,
          formula = format_formula_matrix(fc),
          mz_theo = theo_c[best],
          loss_formula = format_formula_matrix(lc),
          loss_mass = prec_mass - fm,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  bf_ann <- do.call(rbind, bf_rows)
  testthat::expect_identical(fast_ann, bf_ann)
})

testthat::test_that("discover_formula_ions skips peaks rounding to 0", {
  df <- data.frame(
    msLevel = 2L,
    SKELETON = "A",
    FORMULA = "CH2",
    ADDUCT = "[M+H]+",
    precursorMz = formula_mass(c(C = 1L, H = 3L)) - electron_mass_da
  )
  df$mz <- list(formula_mass(c(C = 1L, H = 2L)) - electron_mass_da)
  df$intensity <- list(100)
  d <- discover_formula_ions(
    Spectra::Spectra(df),
    decimals = -2L,
    intensity_min = 0,
    n_spec_min = 1L,
    zero_val = 0,
    formula_ppm = 10,
    formula_dalton = 0.002
  )
  testthat::expect_identical(d$n_annotated, 1L)
  testthat::expect_identical(d$ions, character(0))
})

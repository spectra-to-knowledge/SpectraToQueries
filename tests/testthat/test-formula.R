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
  testthat::expect_identical(electron_mass(), 0.00054857990946)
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
  mh <- formula_mass(c(C = 2L, H = 7L, O = 1L)) - electron_mass()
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
  m_h <- formula_mass(c(C = 2L, H = 5L, O = 1L)) + electron_mass()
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
  cat_mz <- formula_mass(c(C = 4L, H = 12L, N = 1L)) - electron_mass()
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
  c2h5 <- formula_mass(c(C = 2L, H = 5L)) - electron_mass()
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
  c10h10n <- formula_mass(c(C = 10L, H = 10L, N = 1L)) - electron_mass()
  ann <- annotate_peak_formulas(c(c10h10n + 0.0005, 99.9, NA), ion)
  testthat::expect_identical(nrow(ann), 1L)
  testthat::expect_identical(ann$peak, 1L)
  testthat::expect_identical(ann$formula, "C10H10N")
  testthat::expect_identical(ann$loss_formula, "H3N")
  testthat::expect_equal(ann$loss_mass, 17.0265491, tolerance = 1e-6)
  # Precursor peak itself, unexplained or non-finite peaks give no rows
  prec <- formula_mass(ion$counts) - electron_mass()
  testthat::expect_identical(nrow(annotate_peak_formulas(prec, ion)), 0L)
  testthat::expect_identical(nrow(annotate_peak_formulas(NA_real_, ion)), 0L)
  testthat::expect_identical(nrow(annotate_peak_formulas(5.5, ion)), 0L)
  # Ions without hydrogen
  co2 <- list(counts = c(C = 1L, O = 2L), charge = 1L)
  co <- formula_mass(c(C = 1L, O = 1L)) - electron_mass()
  testthat::expect_identical(annotate_peak_formulas(co, co2)$formula, "CO")
  cho <- formula_mass(c(C = 1L, H = 1L, O = 1L)) - electron_mass()
  testthat::expect_identical(nrow(annotate_peak_formulas(cho, co2)), 0L)
  # Saturated even-electron ions (RDBE = -0.5) are valid: NH4+ from C2H8N+
  amine <- list(counts = c(C = 2L, H = 8L, N = 1L), charge = 1L)
  nh4 <- formula_mass(c(H = 4L, N = 1L)) - electron_mass()
  testthat::expect_identical(annotate_peak_formulas(nh4, amine)$formula, "H4N")
  # Negative-mode ions add the electron mass
  neg <- list(counts = c(C = 2L, H = 5L, O = 2L), charge = -1L)
  hcoo <- formula_mass(c(C = 1L, H = 1L, O = 2L)) + electron_mass()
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
  prec <- formula_mass(ion) - electron_mass()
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
  prec <- formula_mass(c(C = 2L, H = 3L, O = 2L)) + electron_mass()
  oh <- formula_mass(c(H = 1L, O = 1L)) + electron_mass()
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
  h_mz <- formula_mass(c(H = 1L)) - electron_mass()
  ann_h <- annotate_peak_formulas(h_mz, h_ion)
  testthat::expect_identical(ann_h$formula, "H")
  testthat::expect_identical(ann_h$loss_formula, "H2")
  # Empty formula is never assigned in negative mode near electron mass
  neg_ion <- list(counts = c(C = 1L, H = 2L, O = 1L), charge = -1L)
  testthat::expect_identical(
    nrow(annotate_peak_formulas(electron_mass(), neg_ion)),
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

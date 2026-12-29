make_spectra_df <- function(
  skeleton,
  mz,
  intensity = lapply(mz, function(x) rep(100.0, length(x))),
  ms_level = rep(2L, length(skeleton)),
  ...
) {
  df <- data.frame(
    msLevel = ms_level,
    SKELETON = skeleton,
    ...,
    stringsAsFactors = FALSE
  )
  df$mz <- mz
  df$intensity <- intensity
  df
}

make_two_class_df <- function(
  mz_a = list(c(100.0, 150.0), c(100.0, 160.0)),
  mz_b = list(c(200.0, 250.0), c(200.0, 260.0)),
  int_a = list(c(80, 100), c(70, 100)),
  int_b = list(c(90, 100), c(85, 100)),
  skeleton = c("A", "A", "B", "B"),
  precursor_mz = rep(300.0, 4L),
  ...
) {
  make_spectra_df(
    skeleton = skeleton,
    mz = c(mz_a, mz_b),
    intensity = c(int_a, int_b),
    precursorMz = precursor_mz,
    ...
  )
}

load_miadb_df <- function(grouped = FALSE) {
  ds_name <- if (grouped) "mia_spectra_grouped_df" else "mia_spectra_df"
  env <- new.env(parent = emptyenv())
  utils::data(list = ds_name, package = "SpectraToQueries", envir = env)
  env[[ds_name]]
}

make_miadb_subset <- function(
  skeletons = c("Corynanthean", "Iboga", "Aspidosperma")
) {
  df <- load_miadb_df()
  df[df$SKELETON %in% skeletons, , drop = FALSE]
}

make_formula_df <- function() {
  inchi <- "InChI=1S/C10H12N2/c1-2-11-12-9-7-5-3-4-6-8-10-9/h3-8,11-12H,2H2,1H3"
  ion <- list(counts = c(C = 10L, H = 13L, N = 2L), charge = 1L)
  prec <- formula_mass(ion$counts) - electron_mass_da
  f1 <- formula_mass(c(C = 10L, H = 10L, N = 1L)) - electron_mass_da
  f2 <- formula_mass(c(C = 8L, H = 8L, N = 1L)) - electron_mass_da
  f3 <- formula_mass(c(C = 7L, H = 7L)) - electron_mass_da
  df <- make_spectra_df(
    skeleton = c("A", "A", "A", "B", "B", "B"),
    mz = list(
      c(f2, f1, 150.5),
      c(f2, f1),
      c(f1, f3),
      c(f3, 150.5),
      c(f3),
      c(f3, NaN)
    ),
    intensity = list(
      c(10, 100, 50),
      c(20, 100),
      c(100, 5),
      c(100, 30),
      c(0),
      c(100, 1)
    ),
    precursorMz = rep(prec, 6L),
    INCHI = c(rep(inchi, 5L), NA),
    ADDUCT = rep("[M+H]+", 6L)
  )
  df
}

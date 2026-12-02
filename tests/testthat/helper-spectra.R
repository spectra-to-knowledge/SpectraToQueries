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

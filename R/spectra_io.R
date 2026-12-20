#' @title Return empty query table
#' @keywords internal
#' @noRd
empty_query_table <- function() {
  data.frame(
    skeleton = character(0),
    mcc = numeric(0),
    combined_ions = character(0),
    massql = character(0),
    stringsAsFactors = FALSE
  )
}

#' @title Create directory
#'
#' @description Ensures the directory at `path` exists, creating it recursively
#'   if needed.
#'
#' @param path Path to the directory to create
#'
#' @return Path to the directory (invisibly)
#'
#' @source Adapted from tima::create_dir.
#' @keywords internal
#' @noRd
create_dir <- function(path) {
  if (!dir.exists(path)) {
    created <- dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!isTRUE(created) && !dir.exists(path)) {
      abort_input(sprintf("Failed to create directory '%s'.", path))
    }
    message("Directory ", path, " created.")
  }

  invisible(path)
}

#' @title Write query table to TSV when export path is given
#' @keywords internal
#' @noRd
write_query_table <- function(queries, export) {
  if (!is.null(export)) {
    create_dir(dirname(export))
    utils::write.table(
      queries,
      file = export,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
  }
  invisible(queries)
}

#' @title Load or coerce spectra input
#' @keywords internal
#' @noRd
load_input_spectra <- function(spectra, verbose = FALSE) {
  load_dataset <- function(name) {
    data_env <- new.env(parent = emptyenv())
    utils::data(
      list = name,
      package = "SpectraToQueries",
      envir = data_env
    )
    Spectra::Spectra(data_env[[name]])
  }

  if (is.null(spectra)) {
    if (isTRUE(verbose)) {
      message("No spectra given, loading example spectra.")
    }
    mia_spectra <- load_dataset("mia_spectra_df")
  } else if (identical(spectra, "grouped")) {
    if (isTRUE(verbose)) {
      message("Loading grouped example spectra.")
    }
    mia_spectra <- load_dataset("mia_spectra_grouped_df")
  } else if (is.character(spectra)) {
    if (!file.exists(spectra)) {
      stop(errorCondition(
        sprintf("Spectra file not found: '%s'.", spectra),
        class = "stq_file_not_found_error"
      ))
    }
    if (isTRUE(verbose)) {
      message("Loading spectra from file.")
    }
    mia_spectra <- spectra |>
      MsBackendMgf::readMgf() |>
      Spectra::Spectra()
  } else if (is.data.frame(spectra)) {
    mia_spectra <- Spectra::Spectra(spectra)
  } else {
    mia_spectra <- spectra
  }

  vars <- Spectra::spectraVariables(mia_spectra)
  if (!("SKELETON" %in% vars)) {
    if ("skeleton" %in% vars) {
      mia_spectra$SKELETON <- mia_spectra$skeleton
    } else {
      abort_input("`spectra` must contain a `SKELETON` metadata variable.")
    }
  }
  if ("PRECURSOR_MZ" %in% vars) {
    prec <- as.numeric(Spectra::precursorMz(mia_spectra))
    missing_prec <- !is.finite(prec)
    if (any(missing_prec)) {
      prec[missing_prec] <- as.numeric(mia_spectra$PRECURSOR_MZ[missing_prec])
      mia_spectra$precursorMz <- prec
    }
  }
  mia_spectra
}

#' Convert Spectra object to portable data.frame
#'
#' Converts a [Spectra::Spectra] object to a portable `data.frame` format where
#' metadata columns are preserved and peaks (`mz`/`intensity`) are added as list
#' columns. [Spectra::Spectra()] converts the result back.
#'
#' @param spectra A [Spectra::Spectra] object
#'
#' @return A `data.frame` with metadata columns plus `mz` and `intensity`
#'   as list columns (one entry per spectrum)
#'
#' @keywords internal
#' @noRd
spectra_to_df <- function(spectra) {
  meta_df <- Spectra::spectraData(spectra) |>
    as.data.frame()
  if ("dataOrigin" %in% names(meta_df) && is.character(meta_df$dataOrigin)) {
    non_na <- !is.na(meta_df$dataOrigin)
    meta_df$dataOrigin[non_na] <- basename(meta_df$dataOrigin[non_na])
  }
  peaks_data <- Spectra::peaksData(spectra)

  meta_df$mz <- lapply(peaks_data, \(x) x[, "mz"])
  meta_df$intensity <- lapply(peaks_data, \(x) x[, "intensity"])

  rownames(meta_df) <- NULL
  meta_df
}

#' @name spectra-io-internal
#' @title Spectra I/O, Metadata Normalization, and Structure Grouping
#' @description Handles dataset/MGF ingestion, TSV export, portable data-frame
#'   conversion, and connected-component grouping by chemical structure.
#' @details
#'   * `structure_groups()` computes connected components over three equivalence
#'     keys (InChIKey first block, InChI main `f/c/h` layers, and SMILES) using
#'     pure-R integer union-find with path halving, union-by-minimum-index, and
#'     final full path compression. Every component's root equals its smallest
#'     spectrum index, preserving canonical `match(root, unique(root))` IDs.
#'   * Complexity: `O(N * alpha(N))` time and `O(N)` integer memory.
#' @keywords internal
#' @noRd
NULL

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

#' @title Empty learned-rule table
#' @keywords internal
#' @noRd
empty_rule_table <- function() {
  tab <- empty_query_table()
  tab$clauses <- list()
  tab$prec_lo <- numeric(0)
  tab$prec_hi <- numeric(0)
  tab$search_complete <- logical(0)
  tab
}

missing_value_labels <- c("", "N/A", "NA", "NAN", "NONE", "NULL")

#' @title Read an optional per-spectrum character variable from Spectra
#' @description Blank values and the placeholders that public libraries write
#'   for missing metadata (such as `"N/A"`) are returned as `NA`.
#' @keywords internal
#' @noRd
spectra_char_var <- function(spectra_obj, candidates) {
  vars <- Spectra::spectraVariables(spectra_obj)
  hit <- intersect(candidates, vars)
  if (length(hit) == 0L) {
    return(rep(NA_character_, length(spectra_obj)))
  }
  x <- trimws(as.character(Spectra::spectraData(spectra_obj)[[hit[[1L]]]]))
  x[toupper(x) %in% missing_value_labels] <- NA_character_
  x
}

#' @title Structure group key from a standard InChI (formula, c and h layers)
#' @keywords internal
#' @noRd
inchi_skeleton_key <- function(inchi) {
  vapply(
    inchi,
    function(x) {
      if (is.na(x)) {
        return(NA_character_)
      }
      x <- trimws(x)
      if (!grepl("^InChI=1S?/", x)) {
        return(NA_character_)
      }
      layers <- strsplit(sub("^InChI=1S?/", "", x), "/", fixed = TRUE)[[1L]]
      if (length(layers) == 0L || !nzchar(layers[[1L]])) {
        return(NA_character_)
      }
      main <- c(layers[[1L]], layers[-1L][grepl("^[ch]", layers[-1L])])
      paste(main, collapse = "/")
    },
    character(1L),
    USE.NAMES = FALSE
  )
}

#' @title Group spectra by chemical structure for leakage-free resampling
#' @description Spectra sharing an InChIKey first block, the InChI main layers
#'   (formula, connectivity, hydrogens; stereo ignored) or the SMILES string
#'   belong to one group, also when they are linked through a third spectrum.
#'   Spectra without structure form singleton groups.
#' @return Integer group ids, one per spectrum.
#' @keywords internal
#' @noRd
structure_groups <- function(spectra_obj) {
  inchikey <- spectra_char_var(
    spectra_obj,
    c("INCHIKEY", "inchikey", "InChIKey")
  )
  inchi <- spectra_char_var(spectra_obj, c("INCHI", "inchi", "InChI"))
  ids <- list(
    substr(inchikey, 1L, 14L),
    inchi_skeleton_key(inchi),
    spectra_char_var(spectra_obj, c("SMILES", "smiles"))
  )
  n <- length(inchi)
  if (n == 0L) {
    return(integer(0))
  }
  parent <- seq_len(n)
  for (id in ids) {
    known <- which(!is.na(id))
    if (length(known) < 2L) {
      next
    }
    k_ids <- id[known]
    first_pos <- match(k_ids, k_ids)
    need_union <- which(first_pos != seq_along(known))
    for (k in need_union) {
      ru <- known[k]
      while (parent[ru] != ru) {
        parent[ru] <- parent[parent[ru]]
        ru <- parent[ru]
      }
      rv <- known[first_pos[k]]
      while (parent[rv] != rv) {
        parent[rv] <- parent[parent[rv]]
        rv <- parent[rv]
      }
      if (ru != rv) {
        if (ru < rv) {
          parent[rv] <- ru
        } else {
          parent[ru] <- rv
        }
      }
    }
  }
  for (i in seq_len(n)) {
    r <- i
    while (parent[r] != r) {
      r <- parent[r]
    }
    parent[i] <- r
  }
  match(parent, unique(parent))
}

#' @title Fill non-finite precursorMz values from PRECURSOR_MZ metadata
#' @keywords internal
#' @noRd
coalesce_precursor_mz <- function(sp) {
  if ("PRECURSOR_MZ" %in% Spectra::spectraVariables(sp)) {
    prec <- as.numeric(Spectra::precursorMz(sp))
    missing_prec <- !is.finite(prec)
    if (any(missing_prec)) {
      prec[missing_prec] <- as.numeric(sp$PRECURSOR_MZ[missing_prec])
      sp$precursorMz <- prec
    }
  }
  sp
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
load_input_spectra <- function(
  spectra,
  verbose = FALSE,
  class_col = "SKELETON"
) {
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
  } else {
    if (is.character(spectra) && isTRUE(verbose)) {
      message("Loading spectra from file.")
    }
    mia_spectra <- as_spectra_input(spectra)
  }

  vars <- Spectra::spectraVariables(mia_spectra)
  if (!identical(class_col, "SKELETON")) {
    if (!(class_col %in% vars)) {
      abort_input(sprintf(
        "`spectra` must contain a `%s` metadata variable.",
        class_col
      ))
    }
    mia_spectra$SKELETON <- as.character(
      Spectra::spectraData(mia_spectra)[[class_col]]
    )
  } else if (!("SKELETON" %in% vars)) {
    if ("skeleton" %in% vars) {
      mia_spectra$SKELETON <- mia_spectra$skeleton
    } else {
      abort_input("`spectra` must contain a `SKELETON` metadata variable.")
    }
  }
  coalesce_precursor_mz(mia_spectra)
}

#' @title Read spectra from a Spectra object, data.frame, or MGF path
#' @keywords internal
#' @noRd
as_spectra_input <- function(x) {
  if (is.character(x)) {
    if (!file.exists(x)) {
      stop(errorCondition(
        sprintf("Spectra file not found: '%s'.", x),
        class = "stq_file_not_found_error"
      ))
    }
    return(Spectra::Spectra(MsBackendMgf::readMgf(x)))
  }
  if (is.data.frame(x)) {
    return(Spectra::Spectra(x))
  }
  x
}

#' @title Load background (non-target negative) spectra as query data
#' @description Keeps MS2 spectra and returns the plain query data used for
#'   evaluation (`mz`, `precursor_mz`), filtered at `intensity_min` like the
#'   library, plus the structure `groups` used to resample them.
#' @keywords internal
#' @noRd
load_background_data <- function(background, intensity_min) {
  bg <- coalesce_precursor_mz(as_spectra_input(background))
  bg <- Spectra::filterMsLevel(bg, 2L)
  out <- prepare_query_data(
    bg,
    intensity_min = intensity_min,
    include_skeleton = FALSE
  )
  out$groups <- structure_groups(bg)
  out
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

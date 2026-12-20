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
#'   library.
#' @keywords internal
#' @noRd
load_background_data <- function(background, intensity_min) {
  bg <- as_spectra_input(background)
  if ("PRECURSOR_MZ" %in% Spectra::spectraVariables(bg)) {
    bg$precursorMz <- as.numeric(bg$PRECURSOR_MZ)
  }
  bg <- Spectra::filterMsLevel(bg, 2L)
  qd <- prepare_query_data(bg, intensity_min = intensity_min)
  list(mz = qd$mz, precursor_mz = qd$precursor_mz)
}

#' @title Assemble the output table from fitted rules
#' @description Returns the basic four columns, or with `p$report == "full"`
#'   the confusion counts on all scored spectra, precision, recall and the
#'   columns of the enabled options, plus validation columns when supplied.
#' @keywords internal
#' @noRd
format_report <- function(fit, p, validation = NULL) {
  rules <- if (is.null(fit)) empty_rule_table() else fit$rules
  basic <- rules[, c("skeleton", "mcc", "combined_ions", "massql")]
  if (!identical(p$report, "full")) {
    return(basic)
  }
  n <- nrow(rules)
  out <- basic
  if (identical(p$feature_mode, "formula")) {
    out$combined_formulas <- if (n > 0L) {
      expression_formulas(rules$combined_ions, fit$formulas)
    } else {
      character(0)
    }
  }
  counts <- matrix(0, nrow = n, ncol = 5L)
  bg_counts <- matrix(0, nrow = n, ncol = 2L)
  if (n > 0L) {
    labels <- fit$qd$skeleton
    is_bg <- labels == background_label()
    for (i in seq_len(n)) {
      h <- rule_hits(
        rules$clauses[[i]],
        c(rules$prec_lo[[i]], rules$prec_hi[[i]]),
        fit$qd,
        p$dalton,
        p$ppm
      )
      pos <- labels == rules$skeleton[[i]]
      tp <- sum(h & pos)
      fp <- sum(h & !pos)
      n_pos <- sum(pos)
      counts[i, ] <- c(n_pos, tp, fp, n_pos - tp, sum(!h & !pos))
      bg_counts[i, ] <- c(sum(is_bg), sum(h & is_bg))
    }
  }
  out$n_pos <- as.integer(counts[, 1L])
  out$n_structures <- if (n > 0L) {
    lib_n <- length(fit$groups)
    vapply(
      rules$skeleton,
      function(s) {
        length(unique(fit$groups[fit$qd$skeleton[seq_len(lib_n)] == s]))
      },
      integer(1L),
      USE.NAMES = FALSE
    )
  } else {
    integer(0)
  }
  out$tp <- as.integer(counts[, 2L])
  out$fp <- as.integer(counts[, 3L])
  out$fn <- as.integer(counts[, 4L])
  out$tn <- as.integer(counts[, 5L])
  out$precision <- safe_ratio(out$tp, out$tp + out$fp)
  out$recall <- safe_ratio(out$tp, out$n_pos)
  if (isTRUE(p$precursor_range)) {
    out$prec_lo <- rules$prec_lo
    out$prec_hi <- rules$prec_hi
  }
  if (isTRUE(p$has_background)) {
    out$bg_n <- as.integer(bg_counts[, 1L])
    out$bg_fp <- as.integer(bg_counts[, 2L])
    out$bg_fpr <- safe_ratio(out$bg_fp, out$bg_n)
    out$fdr_at_prevalence <- expected_fdr(
      out$bg_fpr,
      out$recall,
      p$control$prevalence
    )
  }
  if (identical(p$search, "exhaustive")) {
    out$search_complete <- as.logical(rules$search_complete)
  }
  if (isTRUE(p$validate)) {
    out <- cbind(out, validation_columns(validation, out$skeleton))
  }
  out
}

#' @title Ratio with `NA` for zero denominators
#' @keywords internal
#' @noRd
safe_ratio <- function(num, den) {
  out <- rep(NA_real_, length(num))
  ok <- den > 0
  out[ok] <- num[ok] / den[ok]
  out
}

#' @title Expected false discovery rate at a given class prevalence
#' @description `FDR = FPR (1 - prev) / (FPR (1 - prev) + recall * prev)`.
#' @keywords internal
#' @noRd
expected_fdr <- function(fpr, recall, prevalence) {
  fp_rate <- fpr * (1 - prevalence)
  safe_ratio(fp_rate, fp_rate + recall * prevalence)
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

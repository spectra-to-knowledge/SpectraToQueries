#' @title Normalize peaks
#'
#' @return A function that normalizes a spectrum peak matrix to a maximum
#'   intensity of 100
#'
#' @keywords internal
#' @noRd
normalize_peaks <- function() {
  function(x, ...) {
    if (nrow(x) > 0L) {
      fin <- is.finite(x[, 2L])
      if (any(fin)) {
        max_int <- max(x[fin, 2L])
        if (max_int > 0) {
          x[fin, 2L] <- relative_intensity_pct(x[fin, 2L], max_int)
        }
      }
    }
    x
  }
}

#' @title Compute consensus peaks across spectra
#'
#' @description Combines peaks across `spectra` using intensity-weighted union
#'   centroids within `dalton + mz * ppm / 1e6`.
#'
#' @param spectra Spectra object
#' @param dalton Tolerance in Dalton
#' @param ppm Tolerance in parts per million
#' @param pks Optional pre-extracted list of peak matrices from
#'   [Spectra::peaksData()].
#'
#' @return Peak matrix with `mz` and `intensity` columns
#'
#' @keywords internal
#' @noRd
compute_consensus_peaks <- function(spectra, dalton, ppm, pks = NULL) {
  raw_pks <- pks %||% Spectra::peaksData(spectra)
  pks <- lapply(raw_pks, function(x) {
    if (nrow(x) == 0L) {
      return(x)
    }
    fin <- is.finite(x[, 1L]) & is.finite(x[, 2L])
    if (all(fin)) x else x[fin, , drop = FALSE]
  })
  if (!any(vapply(pks, nrow, integer(1L)) > 0L)) {
    return(cbind(mz = numeric(0), intensity = numeric(0)))
  }
  Spectra::combinePeaksData(
    pks,
    tolerance = dalton,
    ppm = ppm,
    peaks = "union",
    weighted = TRUE
  )
}

#' @title Harmonize mzs
#'
#' @description Aligns peak m/z values across spectra to intensity-weighted
#'   consensus centroids within a combined `dalton + mz * ppm / 1e6` window.
#'
#' @param spectra Spectra object
#' @param dalton Tolerance in Dalton
#' @param ppm Tolerance in parts per million
#'
#' @return Spectra with harmonized m/z values
#'
#' @keywords internal
#' @noRd
harmonize_mzs <- function(spectra, dalton, ppm) {
  if (length(spectra) == 0L) {
    return(spectra)
  }

  combined_peaks <- compute_consensus_peaks(spectra, dalton, ppm)
  consensus_mzs <- combined_peaks[, "mz"]
  consensus_mzs <- consensus_mzs[is.finite(consensus_mzs)]
  n_avg <- length(consensus_mzs)

  if (n_avg == 0L) {
    return(spectra)
  }

  align_mzs <- function(x, ...) {
    if (nrow(x) > 0L) {
      mzs <- x[, 1L]
      fin <- is.finite(mzs)
      if (any(fin)) {
        mzs_fin <- mzs[fin]
        idx_left <- findInterval(mzs_fin, consensus_mzs)
        idx_left_clamped <- pmax(1L, idx_left)
        idx_right <- pmin(n_avg, idx_left + 1L)

        d_left <- abs(mzs_fin - consensus_mzs[idx_left_clamped])
        d_right <- abs(mzs_fin - consensus_mzs[idx_right])

        use_right <- d_right < d_left
        min_diff <- ifelse(use_right, d_right, d_left)
        best_idx <- ifelse(use_right, idx_right, idx_left_clamped)

        target_mzs <- consensus_mzs[best_idx]
        within <- min_diff <= mz_tolerance(target_mzs, dalton, ppm)
        if (any(within)) {
          mzs_fin[within] <- target_mzs[within]
          mzs[fin] <- mzs_fin
          x[, 1L] <- mzs
        }
      }
    }
    x
  }

  Spectra::addProcessing(spectra, align_mzs)
}

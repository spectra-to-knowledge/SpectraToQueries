consensus_weight_offset <- 1.0

#' @title Sum feature matrix columns sharing the same rounded m/z group
#' @keywords internal
#' @noRd
collapse_feature_cols <- function(feature_mat, groups) {
  uniq_g <- unique(groups)
  grp_id <- match(groups, uniq_g)
  nr <- nrow(feature_mat)
  out <- matrix(
    0.0,
    nrow = nr,
    ncol = length(uniq_g),
    dimnames = list(rownames(feature_mat), as.character(uniq_g))
  )
  nz <- which(feature_mat != 0)
  if (length(nz) > 0L) {
    r <- ((nz - 1L) %% nr) + 1L
    c_old <- ((nz - 1L) %/% nr) + 1L
    lin_idx <- as.double(r) + as.double(grp_id[c_old] - 1L) * as.double(nr)
    vals <- feature_mat[nz]
    if (anyDuplicated(lin_idx) > 0L) {
      agg <- rowsum(vals, lin_idx, reorder = FALSE)
      out[as.numeric(rownames(agg))] <- agg[, 1L]
    } else {
      out[lin_idx] <- vals
    }
  }
  out
}

#' @title Refine feature matrix m/z values
#'
#' @description Replaces each column m/z `c` of a spectra x m/z feature matrix
#'   by the weighted mean of the consensus peaks of `spectra` (from
#'   [Spectra::combinePeaksData()]) within `dalton + mz * ppm / 1e6` of `c`,
#'   using `max(0, intensity) + 1` weights. This matches
#'   `Spectra::combinePeaksData(..., weighted = TRUE)` (`w + 1` weighting,
#'   retaining zero-intensity peaks in the centroid), while clamping negative
#'   intensities at `0` so weights remain strictly positive (`>= 1`). Columns
#'   whose refined m/z values round to the same value at `decimals` are summed.
#'
#' @param feature_mat Spectra x m/z intensity matrix
#' @param spectra `Spectra` object the matrix was built from
#' @param dalton Tolerance in Dalton
#' @param ppm Tolerance in parts per million
#' @param decimals Number of decimal places for rounding
#' @param pks Optional pre-extracted list of peak matrices from
#'   [Spectra::peaksData()].
#'
#' @return Matrix with corrected m/z column names
#'
#' @keywords internal
#' @noRd
refine_feature_mzs <- function(
  feature_mat,
  spectra,
  dalton,
  ppm,
  decimals,
  pks = NULL
) {
  if (ncol(feature_mat) == 0L) {
    return(feature_mat)
  }

  if (length(spectra) > 0L) {
    combined_peaks <- compute_consensus_peaks(spectra, dalton, ppm, pks = pks)
    keep_fin <- is.finite(combined_peaks[, "mz"]) &
      is.finite(combined_peaks[, "intensity"])
    all_mzs <- combined_peaks[keep_fin, "mz"]
    all_ints <- combined_peaks[keep_fin, "intensity"]
  } else {
    all_mzs <- numeric(0)
    all_ints <- numeric(0)
  }

  old_colnames <- as.numeric(colnames(feature_mat))
  new_colnames <- old_colnames

  if (length(all_mzs) > 0L) {
    tolerance_vec <- mz_tolerance(all_mzs, dalton, ppm)
    max_tol <- max(tolerance_vec)
    search_tol <- max_tol + search_window_pad(max(abs(all_mzs)))
    left_bounds <- pmax(1L, findInterval(old_colnames - search_tol, all_mzs))
    right_bounds <- findInterval(old_colnames + search_tol, all_mzs)
    # Match Spectra::combinePeaksData(weighted = TRUE) w + 1 weights,
    # clamping negative intensities so weights stay >= 1.
    w_all <- pmax(0, all_ints) + consensus_weight_offset
    wmz_all <- all_mzs * w_all

    for (i in seq_along(old_colnames)) {
      lo <- left_bounds[i]
      hi <- right_bounds[i]
      if (hi == lo) {
        if (abs(all_mzs[lo] - old_colnames[i]) <= tolerance_vec[lo]) {
          new_colnames[i] <- all_mzs[lo]
        }
      } else if (hi > lo) {
        idx <- lo:hi
        within <- abs(all_mzs[idx] - old_colnames[i]) <= tolerance_vec[idx]
        if (any(within)) {
          hit_idx <- idx[within]
          new_colnames[i] <- sum(wmz_all[hit_idx]) / sum(w_all[hit_idx])
        }
      }
    }
  }

  new_colnames_rounded <- round(new_colnames, decimals)

  # Fast path when all rounded column names are already unique
  if (!anyDuplicated(new_colnames_rounded)) {
    colnames(feature_mat) <- as.character(new_colnames_rounded)
    return(feature_mat)
  }

  collapse_feature_cols(feature_mat, new_colnames_rounded)
}

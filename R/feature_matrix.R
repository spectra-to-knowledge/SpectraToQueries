#' @name feature-matrix-internal
#' @title Feature Matrix Construction and Analytical m/z Refinement
#' @description Constructs spectra-by-m/z matrices (shared-grid dense fast path
#'   and sparse scatter-sum fallback), refines column m/z values against
#'   consensus centroids, and collapses rounded collisions.
#' @details
#'   * `refine_feature_mzs()` searches sorted consensus peaks using the exact
#'     analytical per-column half-width `(dalton + c * rho) / (1 - rho) + pad`
#'     (`rho = ppm / 1e6 < 1`) from `mz_tolerance_upper_bound()`, falling back
#'     to the global maximum tolerance when `rho >= 1`.
#'   * Complexity: `O(P + C log K)` for `P` total peaks, `C` columns, and `K`
#'     consensus peaks; memory `O(N * C)` dense double matrix.
#' @keywords internal
#' @noRd
NULL

#' @title Assign values into a numeric matrix, summing duplicate linear indices
#' @keywords internal
#' @noRd
assign_summed_entries <- function(mat, row_idx, col_idx, values) {
  nr <- as.double(nrow(mat))
  lin_idx <- as.double(row_idx) + as.double(col_idx - 1L) * nr
  if (anyDuplicated(lin_idx) > 0L) {
    agg <- rowsum(values, lin_idx, reorder = FALSE)
    mat[as.numeric(rownames(agg))] <- agg[, 1L]
  } else {
    mat[lin_idx] <- values
  }
  mat
}

#' @title Build matrix for spectra sharing an identical sorted finite m/z grid
#' @keywords internal
#' @noRd
create_matrix_fast_grid <- function(pks, ref_mz, n_spectra, name) {
  all_int <- unlist(lapply(pks, function(x) x[, 2L]), use.names = FALSE)
  all_int[!is.finite(all_int)] <- 0
  dim(all_int) <- c(length(ref_mz), n_spectra)
  keep_cols <- rowSums(all_int > 0) > 0
  spectra_mat <- t(all_int[keep_cols, , drop = FALSE])
  colnames(spectra_mat) <- ref_mz[keep_cols]
  rownames(spectra_mat) <- name
  spectra_mat
}

#' @title Build matrix for spectra with differing or non-finite m/z grids
#' @keywords internal
#' @noRd
create_matrix_sparse <- function(pks, lens, n_spectra, name) {
  all_mz <- unlist(lapply(pks, function(x) x[, 1L]), use.names = FALSE)
  all_int <- unlist(lapply(pks, function(x) x[, 2L]), use.names = FALSE)
  row_idx <- rep.int(seq_len(n_spectra), lens)
  fin <- is.finite(all_mz) & is.finite(all_int)
  if (!any(fin)) {
    spectra_mat <- matrix(0, nrow = n_spectra, ncol = 0L)
    rownames(spectra_mat) <- name
    return(spectra_mat)
  }
  all_mz <- all_mz[fin]
  all_int <- all_int[fin]
  row_idx <- row_idx[fin]

  u_mz <- sort(unique(all_mz))
  col_idx <- match(all_mz, u_mz)

  spectra_mat <- assign_summed_entries(
    matrix(0, nrow = n_spectra, ncol = length(u_mz)),
    row_idx,
    col_idx,
    all_int
  )

  keep_cols <- colSums(spectra_mat > 0) > 0
  spectra_mat <- spectra_mat[, keep_cols, drop = FALSE]
  colnames(spectra_mat) <- u_mz[keep_cols]
  rownames(spectra_mat) <- name
  spectra_mat
}

#' @title Create matrix
#'
#' @param spectra Spectra object
#' @param name Row names for the resulting matrix
#' @param pks Optional pre-extracted list of peak matrices from
#'   [Spectra::peaksData()].
#'
#' @return Spectra x m/z intensity matrix; columns whose intensities are all
#'   zero are dropped.
#'
#' @keywords internal
#' @noRd
create_matrix <- function(spectra, name, pks = NULL) {
  pks <- pks %||% Spectra::peaksData(spectra)
  n_spectra <- length(pks)

  lens <- vapply(pks, nrow, integer(1L))
  if (all(lens == 0L)) {
    spectra_mat <- matrix(0, nrow = n_spectra, ncol = 0L)
    rownames(spectra_mat) <- name
    return(spectra_mat)
  }

  ref_mz <- pks[[1L]][, 1L]
  same_grid <- length(unique(lens)) == 1L &&
    all(is.finite(ref_mz)) &&
    !is.unsorted(ref_mz, strictly = TRUE) &&
    all(vapply(pks[-1L], function(x) identical(x[, 1L], ref_mz), logical(1L)))
  if (same_grid) {
    return(create_matrix_fast_grid(pks, ref_mz, n_spectra, name))
  }

  create_matrix_sparse(pks, lens, n_spectra, name)
}

#' @title Filter matrix
#'
#' @param matrix Matrix to filter
#' @param n Minimum number of non-zero values per column
#'
#' @return Filtered matrix with columns having at least `n` non-zero values
#'
#' @keywords internal
#' @noRd
filter_matrix <- function(matrix, n) {
  matrix[, colSums(matrix > 0) >= n, drop = FALSE]
}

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
    out <- assign_summed_entries(out, r, grp_id[c_old], feature_mat[nz])
  }
  out
}

#' @title Refine feature matrix m/z values
#'
#' @description Replaces each column m/z `c` of a spectra x m/z feature matrix
#'   by the weighted mean of the consensus peaks of `spectra` (from
#'   `compute_consensus_peaks()`) within `dalton + mz * ppm / 1e6` of `c`,
#'   using `max(0, intensity) + 1` weights (retaining zero-intensity peaks in
#'   the centroid while clamping negative intensities at `0` so weights remain
#'   strictly positive, `>= 1`). Columns whose refined m/z values round to the
#'   same value at `decimals` are summed.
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
    half_w <- mz_tolerance_upper_bound(old_colnames, dalton, ppm)
    if (all(is.finite(half_w))) {
      pad <- search_window_pad(pmax(abs(old_colnames), half_w))
      search_tol <- half_w + pad
    } else {
      search_tol <- max(tolerance_vec) + search_window_pad(max(abs(all_mzs)))
    }
    left_bounds <- pmax(1L, findInterval(old_colnames - search_tol, all_mzs))
    right_bounds <- findInterval(old_colnames + search_tol, all_mzs)
    # Match compute_consensus_peaks() w + 1 weights,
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

#' @title Build feature matrix with refined, suffixed ion column names
#' @keywords internal
#' @noRd
extract_feature_matrix <- function(
  spectra_obj,
  suffix,
  dalton,
  ppm,
  decimals,
  n_spec_min
) {
  pks <- Spectra::peaksData(spectra_obj)
  mat <- create_matrix(spectra_obj, name = spectra_obj$SKELETON, pks = pks) |>
    refine_feature_mzs(
      spectra = spectra_obj,
      decimals = decimals,
      dalton = dalton,
      ppm = ppm,
      pks = pks
    ) |>
    filter_matrix(n = n_spec_min)
  mzs <- as.numeric(colnames(mat))
  keep <- is.finite(mzs) & mzs > 0
  mat <- mat[, keep, drop = FALSE]
  if (ncol(mat) > 0L) {
    colnames(mat) <- sprintf("%s_%s", fmt_num(mzs[keep]), suffix)
  }
  mat
}

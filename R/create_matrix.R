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

  spectra_mat <- matrix(0, nrow = n_spectra, ncol = length(u_mz))
  lin_idx <- as.double(row_idx) + as.double(col_idx - 1L) * as.double(n_spectra)
  if (anyDuplicated(lin_idx) > 0L) {
    dup_sums <- rowsum(all_int, lin_idx, reorder = FALSE)
    spectra_mat[as.numeric(rownames(dup_sums))] <- dup_sums[, 1L]
  } else {
    spectra_mat[lin_idx] <- all_int
  }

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

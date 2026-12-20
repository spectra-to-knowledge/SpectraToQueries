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
#' @description Combines finite peaks across `spectra` using a deterministic,
#'   permutation-invariant, bounded-diameter centroid clusterer within
#'   `dalton + mz * ppm / 1e6`, weighting each peak by
#'   `max(0, intensity) + 1`. Unlike single-linkage chaining, every peak in a
#'   cluster is guaranteed to lie within tolerance of its cluster centroid.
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
  all_mz <- numeric(0)
  all_int <- numeric(0)
  if (length(raw_pks) > 0L) {
    flat_mz <- unlist(
      lapply(raw_pks, function(x) {
        if (nrow(x) == 0L) numeric(0) else x[, 1L]
      }),
      use.names = FALSE
    )
    flat_int <- unlist(
      lapply(raw_pks, function(x) {
        if (nrow(x) == 0L) numeric(0) else x[, 2L]
      }),
      use.names = FALSE
    )
    fin <- is.finite(flat_mz) & is.finite(flat_int)
    if (any(fin)) {
      all_mz <- flat_mz[fin]
      all_int <- flat_int[fin]
    }
  }
  if (length(all_mz) == 0L) {
    return(cbind(mz = numeric(0), intensity = numeric(0)))
  }

  w <- pmax(0, all_int) + consensus_weight_offset
  ord <- order(all_mz)
  s_mz <- all_mz[ord]
  s_int <- all_int[ord]
  s_w <- w[ord]

  # Aggregate exact duplicate m/z values so sweeping is permutation-invariant
  n_s <- length(s_mz)
  is_new <- if (n_s == 1L) TRUE else c(TRUE, s_mz[-1L] != s_mz[-n_s])
  u_mz <- s_mz[is_new]
  n_u <- length(u_mz)
  if (n_u < n_s) {
    g <- cumsum(is_new)
    u_w <- rowsum(s_w, g, reorder = FALSE)[, 1L]
    u_int <- rowsum(s_int, g, reorder = FALSE)[, 1L]
    u_cnt <- rowsum(rep.int(1.0, n_s), g, reorder = FALSE)[, 1L]
  } else {
    u_w <- s_w
    u_int <- s_int
    u_cnt <- rep.int(1.0, n_u)
  }
  u_wmz <- u_mz * u_w

  # Bounded-diameter sweep: every member stays within tol(centroid) of centroid
  out_mz <- numeric(n_u)
  out_int <- numeric(n_u)
  n_c <- 1L
  c_min <- u_mz[1L]
  c_w <- u_w[1L]
  c_wmz <- u_wmz[1L]
  c_int <- u_int[1L]
  c_cnt <- u_cnt[1L]
  c_mz <- u_mz[1L]

  if (n_u > 1L) {
    for (i in 2L:n_u) {
      mz_i <- u_mz[i]
      new_w <- c_w + u_w[i]
      new_wmz <- c_wmz + u_wmz[i]
      new_c <- new_wmz / new_w
      if (
        max(new_c - c_min, mz_i - new_c) <= mz_tolerance(new_c, dalton, ppm)
      ) {
        c_w <- new_w
        c_wmz <- new_wmz
        c_mz <- new_c
        c_int <- c_int + u_int[i]
        c_cnt <- c_cnt + u_cnt[i]
      } else {
        out_mz[n_c] <- c_mz
        out_int[n_c] <- c_int / c_cnt
        n_c <- n_c + 1L
        c_min <- mz_i
        c_w <- u_w[i]
        c_wmz <- u_wmz[i]
        c_mz <- mz_i
        c_int <- u_int[i]
        c_cnt <- u_cnt[i]
      }
    }
  }
  out_mz[n_c] <- c_mz
  out_int[n_c] <- c_int / c_cnt

  cbind(
    mz = out_mz[seq_len(n_c)],
    intensity = out_int[seq_len(n_c)]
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

        mz_left <- consensus_mzs[idx_left_clamped]
        mz_right <- consensus_mzs[idx_right]
        d_left <- abs(mzs_fin - mz_left)
        d_right <- abs(mzs_fin - mz_right)

        ok_left <- d_left <= mz_tolerance(mz_left, dalton, ppm)
        ok_right <- d_right <= mz_tolerance(mz_right, dalton, ppm)
        use_right <- ok_right & (!ok_left | d_right < d_left)
        within <- ok_left | ok_right
        if (any(within)) {
          target_mzs <- ifelse(use_right, mz_right, mz_left)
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

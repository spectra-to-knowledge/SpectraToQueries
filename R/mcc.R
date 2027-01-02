#' @name mcc-internal
#' @title Matthews Correlation Coefficient Algebra and Overflow Factorization
#' @description Vectorized MCC evaluation, zero-safe ratios, and prevalence-
#'   adjusted false discovery rate.
#' @details
#'   * Standard formula: `MCC = (tp * tn - fp * fn) / sqrt(prod_d)` where
#'     `prod_d = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)` and `MCC = 0`
#'     when any marginal sum is zero.
#'   * Overflow handling: `prod_d` overflows IEEE-754 double near
#'     `count ~ 2.06e77` (`.Machine$double.xmax^(1/4)`). On non-finite `prod_d`,
#'     the denominator is factored as four square roots. If `tp * tn - fp * fn`
#'     or that factored denominator is still non-finite (near `1.34e154`), MCC
#'     is evaluated in bounded `[0, 1]` ratios:
#'     `((tp/d1)/d2)*((tn/d3)/d4) - ((fp/d1)/d3)*((fn/d2)/d4)`
#'     with `d1 = sqrt(tp + fp)`, `d2 = sqrt(tp + fn)`, `d3 = sqrt(tn + fp)`,
#'     `d4 = sqrt(tn + fn)`, eliminating overflow up to `.Machine$double.xmax`.
#'   * Complexity: `O(L)` time and `O(L)` dense double allocation.
#' @keywords internal
#' @noRd
NULL

#' @title Compute Matthews Correlation Coefficient from validated counts
#' @description Fast internal kernel assuming finite non-negative double inputs
#'   with `0 <= tp <= n_pos` and `tp + fp + (n_pos - tp) <= n_total`. Uses the
#'   exact IEEE-754 `(tp * tn - fp * fn) / denom` arithmetic in the normal
#'   range, with overflow-safe factorization past the `double.xmax` crossover.
#' @keywords internal
#' @noRd
calc_mcc_counts_fast <- function(tp, fp, n_pos, n_total) {
  fn_ <- n_pos - tp
  tn <- n_total - tp - fp - fn_
  prod_d <- (tp + fp) * (tp + fn_) * (tn + fp) * (tn + fn_)
  denom <- sqrt(prod_d)
  ovf <- !is.finite(prod_d)
  if (any(ovf)) {
    denom[ovf] <- sqrt(tp[ovf] + fp[ovf]) *
      sqrt(tp[ovf] + fn_[ovf]) *
      sqrt(tn[ovf] + fp[ovf]) *
      sqrt(tn[ovf] + fn_[ovf])
  }
  res <- numeric(length(denom))
  pos <- denom > 0
  if (any(pos)) {
    tp_p <- tp[pos]
    fp_p <- fp[pos]
    fn_p <- fn_[pos]
    tn_p <- tn[pos]
    d_p <- denom[pos]
    num_p <- tp_p * tn_p - fp_p * fn_p
    r_p <- num_p / d_p
    bad <- !is.finite(num_p) | !is.finite(d_p)
    if (any(bad)) {
      tb <- tp_p[bad]
      fb <- fp_p[bad]
      nb <- fn_p[bad]
      tnb <- tn_p[bad]
      d1 <- sqrt(tb + fb)
      d2 <- sqrt(tb + nb)
      d3 <- sqrt(tnb + fb)
      d4 <- sqrt(tnb + nb)
      r_p[bad] <- ((tb / d1) / d2) *
        ((tnb / d3) / d4) -
        ((fb / d1) / d3) * ((nb / d2) / d4)
    }
    res[pos] <- r_p
  }
  res
}

#' @title Compute Matthews Correlation Coefficient (vectorized)
#' @keywords internal
#' @noRd
calc_mcc_vec <- function(tp, fp, n_pos, total_spectra) {
  if (
    is.double(tp) &&
      is.double(fp) &&
      is.double(n_pos) &&
      is.double(total_spectra)
  ) {
    n <- length(tp)
    if (
      n > 0L &&
        length(fp) == n &&
        (length(n_pos) == 1L || length(n_pos) == n) &&
        (length(total_spectra) == 1L || length(total_spectra) == n) &&
        !anyNA(tp) &&
        !anyNA(fp) &&
        !anyNA(n_pos) &&
        !anyNA(total_spectra)
    ) {
      fn_ <- n_pos - tp
      tn <- total_spectra - tp - fp - fn_
      if (
        !anyNA(fn_) &&
          !anyNA(tn) &&
          min(tp) >= 0 &&
          min(fp) >= 0 &&
          min(fn_) >= 0 &&
          min(tn) >= 0 &&
          all(is.finite(tp)) &&
          all(is.finite(fp)) &&
          all(is.finite(fn_)) &&
          all(is.finite(tn))
      ) {
        return(calc_mcc_counts_fast(tp, fp, n_pos, total_spectra))
      }
    }
  }
  tp <- as.numeric(tp)
  fp <- as.numeric(fp)
  n_pos <- as.numeric(n_pos)
  total_spectra <- as.numeric(total_spectra)
  fn_ <- n_pos - tp
  tn <- total_spectra - tp - fp - fn_
  n <- length(tn)
  tp <- rep_len(tp, n)
  fp <- rep_len(fp, n)
  fn_ <- rep_len(fn_, n)
  invalid <- is.na(tp) |
    is.na(fp) |
    is.na(fn_) |
    is.na(tn) |
    tp < 0 |
    fp < 0 |
    fn_ < 0 |
    tn < 0
  out <- rep(NA_real_, n)
  valid <- !invalid
  if (any(valid)) {
    out[valid] <- calc_mcc_counts_fast(
      tp[valid],
      fp[valid],
      tp[valid] + fn_[valid],
      tp[valid] + fp[valid] + fn_[valid] + tn[valid]
    )
  }
  out
}

#' @title Ratio with `NA` for zero denominators
#' @keywords internal
#' @noRd
safe_ratio <- function(num, den) {
  out <- rep(NA_real_, length(num))
  ok <- !is.na(den) & den > 0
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

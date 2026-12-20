#' @title Compute Matthews Correlation Coefficient (vectorized)
#' @keywords internal
#' @noRd
calc_mcc_vec <- function(tp, fp, n_pos, total_spectra) {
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
    tp_v <- tp[valid]
    fp_v <- fp[valid]
    fn_v <- fn_[valid]
    tn_v <- tn[valid]
    prod_d <- (tp_v + fp_v) * (tp_v + fn_v) * (tn_v + fp_v) * (tn_v + fn_v)
    denom <- sqrt(prod_d)
    ovf <- !is.finite(prod_d)
    if (any(ovf)) {
      denom[ovf] <- sqrt(tp_v[ovf] + fp_v[ovf]) *
        sqrt(tp_v[ovf] + fn_v[ovf]) *
        sqrt(tn_v[ovf] + fp_v[ovf]) *
        sqrt(tn_v[ovf] + fn_v[ovf])
    }
    res <- numeric(length(denom))
    pos <- denom > 0
    if (any(pos)) {
      res[pos] <- (tp_v[pos] * tn_v[pos] - fp_v[pos] * fn_v[pos]) / denom[pos]
    }
    out[valid] <- res
  }
  out
}

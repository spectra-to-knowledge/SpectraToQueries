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
          x[fin, 2L] <- 100 * (x[fin, 2L] / max_int)
        }
      }
    }
    x
  }
}

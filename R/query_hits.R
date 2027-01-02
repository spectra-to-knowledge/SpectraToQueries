#' @name query-hits-internal
#' @title Sorted-Index Ion Matching and Rule Evaluation Contracts
#' @description Extracts plain R peak vectors from `Spectra`, parses `_frag` /
#'   `_nl` tokens under strict numeric/suffix validation, and matches queries
#'   against globally sorted peak and neutral-loss indices.
#' @details
#'   * Fragment match: spectrum hits `f_frag` iff it contains a finite positive-
#'     intensity peak `p` with `|p - f| <= dalton + f * ppm / 1e6`.
#'   * Neutral-loss match: spectrum with finite `precursorMz = P` hits `n_nl`
#'     iff `P - n > 0` and it contains a peak `p` with
#'     `|p - (P - n)| <= dalton + n * ppm / 1e6`, matching MassQL `MS2NL`.
#'   * Window padding `search_window_pad()` prevents boundary misses from
#'     IEEE-754 subtraction noise during binary search (`findInterval()`).
#'   * Complexity: `O(P log P + M log P + H)` for `P` total peaks, `M` unique
#'     query ions, and `H` peak hits; memory `O(P + M * N)`.
#' @keywords internal
#' @noRd
NULL

#' @title Prepare spectra data for querying
#' @param spectra Spectra object
#' @param intensity_min Relative intensity threshold in `[0, 100]` (percent of
#'   the spectrum's base peak).
#' @param include_skeleton Logical; if `TRUE` (default), extracts and normalizes
#'   `SKELETON` labels. Pass `FALSE` for background spectra.
#' @description Extracts m/z, precursor m/z, and optionally normalized
#'   skeleton labels once as plain R vectors/lists so query precomputation
#'   avoids repeated S4 dispatch. Keeps peaks with finite positive intensity,
#'   and when `intensity_min > 0` only those `>= intensity_min`, matching
#'   MassQL `INTENSITYPERCENT=`.
#' @keywords internal
#' @noRd
prepare_query_data <- function(
  spectra,
  intensity_min = 0.0,
  include_skeleton = TRUE
) {
  use_int_thresh <- is.finite(intensity_min) && intensity_min > 0
  pks <- Spectra::peaksData(spectra)
  clean_mz <- lapply(pks, function(x) {
    if (nrow(x) == 0L) {
      return(numeric(0))
    }
    mz_v <- x[, 1L]
    int_v <- x[, 2L]
    fin <- is.finite(mz_v) & is.finite(int_v) & int_v > 0
    if (!any(fin)) {
      return(numeric(0))
    }
    if (!use_int_thresh) {
      return(mz_v[fin])
    }
    max_int <- max(int_v[fin])
    mz_v[fin & (relative_intensity_pct(int_v, max_int) >= intensity_min)]
  })
  out <- list(
    mz = clean_mz,
    precursor_mz = as.numeric(Spectra::precursorMz(spectra))
  )
  if (isTRUE(include_skeleton)) {
    out$skeleton <- normalize_skeleton_labels(
      Spectra::spectraData(spectra)$SKELETON
    )
  }
  out
}

#' @title Parse fragment and neutral-loss ion tokens
#' @description Splits tokens of the form `<m/z>_frag` (fragment m/z) and
#'   `<mass>_nl` (neutral loss, Da) into numeric vectors. Empty and `NA` tokens
#'   are skipped; any other token without a positive finite value and an exact
#'   `_frag` or `_nl` suffix raises `stq_input_error`.
#' @keywords internal
#' @noRd
parse_query_ions <- function(ions) {
  ions <- trimws(as.character(ions))
  ions <- ions[!is.na(ions) & nzchar(ions)]
  is_frag <- is_frag_ion(ions)
  is_nl <- endsWith(ions, "_nl")
  valid_suffix <- is_frag | is_nl
  prefix <- strip_ion_suffix(ions, is_frag)
  num_ok <- valid_suffix &
    grepl("^[+-]?(\\d+(\\.\\d*)?|\\.\\d+)([eE][+-]?\\d+)?$", prefix)
  vals <- rep(NA_real_, length(ions))
  if (any(num_ok)) {
    vals[num_ok] <- as.numeric(prefix[num_ok])
  }
  bad <- !num_ok | !is.finite(vals) | vals <= 0
  if (any(bad)) {
    abort_input(sprintf(
      paste(
        "Malformed ion token(s): %s.",
        "Expected `<positive number>_frag` or `<positive number>_nl`."
      ),
      paste0("'", ions[bad], "'", collapse = ", ")
    ))
  }
  list(frags = vals[is_frag], nls = vals[is_nl])
}

#' @title Flatten finite peak m/z values and owning spectrum indices
#' @keywords internal
#' @noRd
flatten_spectrum_peaks <- function(all_mz, spec_idx = seq_along(all_mz)) {
  sub_mz <- all_mz[spec_idx]
  lens <- lengths(sub_mz)
  if (!any(lens > 0L)) {
    return(NULL)
  }
  flat_mz <- unlist(sub_mz, use.names = FALSE)
  flat_sp <- rep.int(spec_idx, lens)
  fin <- is.finite(flat_mz)
  if (!any(fin)) {
    return(NULL)
  }
  list(mz = flat_mz[fin], sp = flat_sp[fin])
}

#' @title Match fragment ions against a globally sorted peak m/z index
#' @keywords internal
#' @noRd
match_fragment_hits <- function(f_vals, all_mz, dalton, ppm, n_spec) {
  out <- rep(list(logical(n_spec)), length(f_vals))
  flat <- flatten_spectrum_peaks(all_mz)
  if (is.null(flat)) {
    return(out)
  }

  ord <- order(flat$mz)
  sorted_mz <- flat$mz[ord]
  sorted_sp <- flat$sp[ord]

  f_tols <- mz_tolerance(f_vals, dalton, ppm)
  pad <- search_window_pad(pmax(f_tols, abs(f_vals)))
  lo_vec <- findInterval(f_vals - f_tols - pad, sorted_mz, left.open = TRUE) +
    1L
  hi_vec <- findInterval(f_vals + f_tols + pad, sorted_mz)

  for (j in seq_along(f_vals)) {
    lo <- lo_vec[j]
    hi <- hi_vec[j]
    if (hi >= lo) {
      idx <- lo:hi
      matched <- idx[abs(sorted_mz[idx] - f_vals[j]) <= f_tols[j]]
      if (length(matched) > 0L) {
        out[[j]][sorted_sp[matched]] <- TRUE
      }
    }
  }
  out
}

#' @title Match neutral-loss ions against a globally sorted loss index
#' @keywords internal
#' @noRd
match_nl_hits <- function(
  n_vals,
  all_mz,
  precursor_mz,
  valid_idx,
  dalton,
  ppm,
  n_spec
) {
  out <- rep(list(logical(n_spec)), length(n_vals))
  flat <- flatten_spectrum_peaks(all_mz, valid_idx)
  if (is.null(flat)) {
    return(out)
  }

  nl_mz <- flat$mz
  nl_sp <- flat$sp
  nl_prec <- precursor_mz[nl_sp]
  obs_nl <- nl_prec - nl_mz
  ord_nl <- order(obs_nl)
  sorted_obs_nl <- obs_nl[ord_nl]
  sorted_nl_mz <- nl_mz[ord_nl]
  sorted_nl_prec <- nl_prec[ord_nl]
  sorted_nl_sp <- nl_sp[ord_nl]

  n_tols <- mz_tolerance(n_vals, dalton, ppm)
  max_prec <- max(abs(precursor_mz[valid_idx]))
  pad_nl <- search_window_pad(pmax(n_tols, abs(n_vals), max_prec))
  lo_nl <- findInterval(
    n_vals - n_tols - pad_nl,
    sorted_obs_nl,
    left.open = TRUE
  ) +
    1L
  hi_nl <- findInterval(n_vals + n_tols + pad_nl, sorted_obs_nl)

  for (j in seq_along(n_vals)) {
    lo <- lo_nl[j]
    hi <- hi_nl[j]
    if (hi >= lo) {
      idx <- lo:hi
      tmz <- sorted_nl_prec[idx] - n_vals[j]
      matched <- idx[tmz > 0 & abs(sorted_nl_mz[idx] - tmz) <= n_tols[j]]
      if (length(matched) > 0L) {
        out[[j]][sorted_nl_sp[matched]] <- TRUE
      }
    }
  }
  out
}

#' @title Precompute single-ion hit vectors across all spectra
#' @description For each ion token returns a logical vector over spectra. A
#'   fragment `f_frag` hits a spectrum with a peak within
#'   `dalton + f * ppm / 1e6` of `f`. A neutral loss `n_nl` hits a spectrum
#'   with finite precursor m/z `p` when `p - n > 0` and a peak lies within
#'   `dalton + n * ppm / 1e6` of `p - n`. This is the window of the `MS2NL`
#'   condition emitted by [to_massql()] (MassQL applies tolerances to the loss
#'   value), so the reported MCC is reproducible by the emitted query.
#'   Intervals are closed.
#' @return Named list of logical vectors, one per element of `unique_ions`.
#' @keywords internal
#' @noRd
precompute_ion_hits <- function(
  unique_ions,
  all_mz,
  precursor_mz,
  valid_prec_and_spec,
  dalton,
  ppm
) {
  n_ions <- length(unique_ions)
  if (n_ions == 0L) {
    return(stats::setNames(list(), character(0)))
  }

  ions_clean <- trimws(as.character(unique_ions))
  parsed <- parse_query_ions(ions_clean)
  non_empty <- !is.na(ions_clean) & nzchar(ions_clean)
  is_frag <- is_frag_ion(ions_clean)
  frag_pos <- which(non_empty & is_frag)
  nl_pos <- which(non_empty & !is_frag)

  n_spec <- length(all_mz)
  hits <- stats::setNames(rep(list(logical(n_spec)), n_ions), unique_ions)

  if (length(frag_pos) > 0L) {
    hits[frag_pos] <- match_fragment_hits(
      parsed$frags,
      all_mz,
      dalton,
      ppm,
      n_spec
    )
  }

  valid_idx <- which(valid_prec_and_spec)
  if (length(nl_pos) > 0L && length(valid_idx) > 0L) {
    hits[nl_pos] <- match_nl_hits(
      parsed$nls,
      all_mz,
      precursor_mz,
      valid_idx,
      dalton,
      ppm,
      n_spec
    )
  }

  hits
}

#' @title Logical mask of spectra whose precursor m/z lies in a closed range
#' @keywords internal
#' @noRd
precursor_range_mask <- function(precursor_mz, prec_range) {
  if (is.null(prec_range) || anyNA(prec_range)) {
    return(rep(TRUE, length(precursor_mz)))
  }
  ok <- is.finite(precursor_mz)
  ok & precursor_mz >= prec_range[[1L]] & precursor_mz <= prec_range[[2L]]
}

#' @title Evaluate DNF ion rules (with optional precursor range) on spectra
#' @param clauses List of character vectors (one per conjunctive clause).
#' @param prec_range Numeric `c(lo, hi)` or `NULL`.
#' @param qd Query data list (`mz`, `precursor_mz`).
#' @param hits Optional precomputed named list of ion hit vectors covering all
#'   tokens in `clauses`.
#' @return Logical vector over spectra.
#' @keywords internal
#' @noRd
rule_hits <- function(clauses, prec_range, qd, dalton, ppm, hits = NULL) {
  check_query_data_contract(qd)
  n <- length(qd$mz)
  if (length(clauses) == 0L) {
    return(logical(n))
  }
  toks <- unique(unlist(clauses, use.names = FALSE))
  if (is.null(hits)) {
    hits <- precompute_ion_hits(
      unique_ions = toks,
      all_mz = qd$mz,
      precursor_mz = qd$precursor_mz,
      valid_prec_and_spec = is.finite(qd$precursor_mz) & lengths(qd$mz) > 0L,
      dalton = dalton,
      ppm = ppm
    )
  }
  out <- Reduce(
    `|`,
    lapply(clauses, function(cl) Reduce(`&`, hits[cl])),
    logical(n)
  )
  out & precursor_range_mask(qd$precursor_mz, prec_range)
}

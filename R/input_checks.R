#' @name input-checks-internal
#' @title Input Validation and Domain Contracts
#' @description Enforces scalar parameter domains, tolerance semantics, and
#'   internal query-data contracts across the pipeline. All validation failures
#'   raise condition class `stq_input_error`.
#' @details
#'   * Tolerance window: `tol(mz) = dalton + mz * ppm / 1e6` with `dalton >= 0`,
#'     `ppm >= 0`, and `intensity_min` in `[0, 100]`.
#'   * Analytical inverse bound: when `|m - c| <= dalton + m * ppm / 1e6` and
#'     `rho = ppm / 1e6 < 1`, `m` lies within
#'     `c +/- ((dalton + c * rho) / (1 - rho))`.
#'   * Relative intensity conversion multiplies before dividing when
#'     `max_int <= .Machine$double.xmax / 100` to preserve exact closed
#'     integer percentage thresholds without double overflow.
#'   * Complexity: `O(1)` per scalar guard and `O(1)` per contract check.
#' @keywords internal
#' @noRd
NULL

default_mrmr_redundancy_weight <- 0.3
consensus_weight_offset <- 1.0
search_pad_rel_eps <- 1e-9
search_pad_abs_eps <- 1e-9

#' @title Compute floating-point search window padding in Da
#' @keywords internal
#' @noRd
search_window_pad <- function(
  scale,
  rel_eps = search_pad_rel_eps,
  abs_eps = search_pad_abs_eps
) {
  pmax(scale, 1) * rel_eps + abs_eps
}

#' @title Convert peak intensities to relative percentage of base peak
#' @description Multiplies before dividing when safe from double overflow so
#'   exact integer percentages such as 29%, 57%, and 58% are preserved without
#'   falling below their closed threshold.
#' @keywords internal
#' @noRd
relative_intensity_pct <- function(int_v, max_int) {
  if (max_int <= .Machine$double.xmax / 100) {
    (int_v * 100) / max_int
  } else {
    100 * (int_v / max_int)
  }
}

#' @title Check whether x is a valid spectra input source
#' @keywords internal
#' @noRd
is_spectra_source <- function(x) {
  is.null(x) ||
    is.data.frame(x) ||
    inherits(x, "Spectra") ||
    is_non_empty_string(x)
}

#' @title Check whether x is a single non-empty, non-NA character string
#' @keywords internal
#' @noRd
is_non_empty_string <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
}

#' @title Abort with stq_input_error condition
#' @keywords internal
#' @noRd
abort_input <- function(msg) {
  stop(errorCondition(msg, class = "stq_input_error"))
}

#' @title Format numeric bound description for validation errors
#' @keywords internal
#' @noRd
format_num_constraint <- function(lower, upper, whole) {
  if (whole) {
    return(sprintf("whole number >= %s", lower))
  }
  if (is.finite(lower) && is.finite(upper)) {
    return(sprintf("number in [%s, %s]", lower, upper))
  }
  if (lower == 0) {
    return("non-negative number")
  }
  if (is.finite(lower)) {
    return(sprintf("number >= %s", lower))
  }
  "number"
}

#' @title Validate a scalar finite numeric argument
#' @keywords internal
#' @noRd
check_num <- function(x, name, lower = -Inf, upper = Inf, whole = FALSE) {
  ok <- is.numeric(x) &&
    length(x) == 1L &&
    is.finite(x) &&
    x >= lower &&
    x <= upper &&
    (!whole || x == round(x))
  if (!ok) {
    abort_input(sprintf(
      "`%s` must be a single finite %s.",
      name,
      format_num_constraint(lower, upper, whole)
    ))
  }
}

#' @title Validate tolerance and relative intensity arguments
#' @keywords internal
#' @noRd
check_tolerance_args <- function(dalton, ppm, intensity_min) {
  check_num(dalton, "dalton", lower = 0)
  check_num(ppm, "ppm", lower = 0)
  check_num(intensity_min, "intensity_min", lower = 0, upper = 100)
}

#' @title Validate inputs for `spectra_to_queries`
#' @keywords internal
#' @noRd
validate_stq_inputs <- function(
  spectra,
  export,
  dalton,
  decimals,
  intensity_min,
  ions_max,
  n_skel_min,
  n_spec_min,
  ppm,
  mcc_min,
  precision_min,
  recall_min,
  zero_val,
  mrmr_redundancy_weight = default_mrmr_redundancy_weight,
  verbose = FALSE,
  cv_folds = NULL,
  cv_group = NULL
) {
  if (!is_spectra_source(spectra)) {
    abort_input(
      paste(
        "`spectra` must be NULL, a non-empty string,",
        "a data.frame, or a Spectra object."
      )
    )
  }
  if (!is.null(export) && !is_non_empty_string(export)) {
    abort_input("`export` must be NULL or a non-empty character string.")
  }

  check_tolerance_args(dalton, ppm, intensity_min)
  check_num(decimals, "decimals", lower = 0, whole = TRUE)
  check_num(ions_max, "ions_max", lower = 1, whole = TRUE)
  check_num(n_skel_min, "n_skel_min", lower = 1, whole = TRUE)
  check_num(n_spec_min, "n_spec_min", lower = 1, whole = TRUE)
  check_num(precision_min, "precision_min", lower = 0, upper = 1)
  check_num(recall_min, "recall_min", lower = 0, upper = 1)
  check_num(mcc_min, "mcc_min", lower = -1, upper = 1)
  check_num(zero_val, "zero_val")
  check_num(mrmr_redundancy_weight, "mrmr_redundancy_weight", lower = 0)
  check_flag(verbose, "verbose")
  if (!is.null(cv_folds)) {
    check_num(cv_folds, "cv_folds", lower = 2, whole = TRUE)
  }
  if (!is.null(cv_group) && !is_non_empty_string(cv_group)) {
    abort_input("`cv_group` must be NULL or a non-empty character string.")
  }
  invisible(TRUE)
}

#' @title Compute fragment m/z or neutral-loss tolerance window in Dalton
#' @keywords internal
#' @noRd
mz_tolerance <- function(mz, dalton, ppm) {
  dalton + mz * (ppm / 1e6)
}

#' @title Analytical inverse tolerance half-width for a reference m/z
#' @description Returns an upper bound `h` such that any peak `m` satisfying
#'   `|m - c_mz| <= dalton + m * ppm / 1e6` lies in `[c_mz - h, c_mz + h]`
#'   when `ppm < 1e6` (returns `Inf` when `ppm >= 1e6`).
#' @keywords internal
#' @noRd
mz_tolerance_upper_bound <- function(c_mz, dalton, ppm) {
  r <- ppm / 1e6
  if (r >= 1) {
    return(rep(Inf, length(c_mz)))
  }
  (dalton + c_mz * r) / (1 - r)
}

#' @title Verify internal query-data contract
#' @keywords internal
#' @noRd
check_query_data_contract <- function(qd) {
  ok <- is.list(qd) &&
    is.list(qd$mz) &&
    is.numeric(qd$precursor_mz) &&
    length(qd$mz) == length(qd$precursor_mz)
  if (!ok) {
    abort_input(
      paste(
        "Internal query data must be a list with `mz` list and numeric",
        "`precursor_mz` of equal length."
      )
    )
  }
  invisible(TRUE)
}

#' @title Normalize skeleton labels (trim whitespace, replace '+' with '.')
#' @keywords internal
#' @noRd
normalize_skeleton_labels <- function(x) {
  gsub("+", ".", trimws(as.character(x)), fixed = TRUE)
}

#' @title Identify fragment ion tokens by exact '_frag' suffix
#' @keywords internal
#' @noRd
is_frag_ion <- function(ions) {
  endsWith(ions, "_frag")
}

#' @title Match a single choice argument against its declared options
#' @keywords internal
#' @noRd
match_choice <- function(x, name, choices) {
  if (identical(x, choices)) {
    return(choices[[1L]])
  }
  if (!is_non_empty_string(x) || !(x %in% choices)) {
    abort_input(sprintf(
      "`%s` must be one of %s.",
      name,
      paste0("\"", choices, "\"", collapse = ", ")
    ))
  }
  x
}

#' @title Check a single non-NA logical flag
#' @keywords internal
#' @noRd
check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    abort_input(sprintf("`%s` must be a single non-NA logical value.", name))
  }
}

#' @title Validate the extended `spectra_to_queries` arguments
#' @keywords internal
#' @noRd
validate_stq_extensions <- function(
  class_col,
  max_clauses,
  precursor_range,
  background,
  validate
) {
  if (!is_non_empty_string(class_col)) {
    abort_input("`class_col` must be a non-empty character string.")
  }
  check_num(max_clauses, "max_clauses", lower = 1, whole = TRUE)
  check_flag(precursor_range, "precursor_range")
  check_flag(validate, "validate")
  if (!is_spectra_source(background)) {
    abort_input(paste(
      "`background` must be NULL, a file path, a data.frame,",
      "or a Spectra object."
    ))
  }
  invisible(TRUE)
}

#' @title Fill and validate advanced `control` settings
#' @keywords internal
#' @noRd
stq_control <- function(control = list()) {
  defaults <- list(
    cv_folds = 5L,
    n_perm = 99L,
    n_boot = 200L,
    seed = 1L,
    prevalence = 0.01,
    formula_ppm = 10.0,
    formula_dalton = 0.002,
    max_nodes = 1e5,
    precursor_margin = 0.0,
    cv_grouping = "structure"
  )
  if (!is.list(control) || (length(control) > 0L && is.null(names(control)))) {
    abort_input("`control` must be a named list.")
  }
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0L) {
    abort_input(sprintf(
      "Unknown `control` setting(s): %s.",
      paste0("'", unknown, "'", collapse = ", ")
    ))
  }
  ctl <- utils::modifyList(defaults, control)
  check_num(ctl$cv_folds, "control$cv_folds", lower = 2, whole = TRUE)
  check_num(ctl$n_perm, "control$n_perm", lower = 1, whole = TRUE)
  check_num(ctl$n_boot, "control$n_boot", lower = 1, whole = TRUE)
  check_num(ctl$seed, "control$seed", whole = TRUE)
  check_num(ctl$prevalence, "control$prevalence", lower = 0, upper = 1)
  check_num(ctl$formula_ppm, "control$formula_ppm", lower = 0)
  check_num(ctl$formula_dalton, "control$formula_dalton", lower = 0)
  check_num(ctl$max_nodes, "control$max_nodes", lower = 1, whole = TRUE)
  check_num(ctl$precursor_margin, "control$precursor_margin", lower = 0)
  ctl$cv_grouping <- match_choice(
    ctl$cv_grouping,
    "control$cv_grouping",
    c("structure", "spectrum")
  )
  ctl
}

#' @title Strip '_frag' or '_nl' suffix from ion tokens
#' @keywords internal
#' @noRd
strip_ion_suffix <- function(ions, is_frag = is_frag_ion(ions)) {
  substr(ions, 1L, nchar(ions) - ifelse(is_frag, 5L, 3L))
}

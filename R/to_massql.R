massql_num_digits <- 15L
massql_tol_step_da <- 1e-6
massql_tol_eps_ulps <- 64

#' @title Format numbers without scientific notation
#' @keywords internal
#' @noRd
fmt_num <- function(x, digits = massql_num_digits) {
  vapply(
    x,
    format,
    character(1L),
    scientific = FALSE,
    trim = TRUE,
    digits = digits
  )
}

#' @title Sort and deduplicate one ion clause (fragments then neutral losses)
#' @keywords internal
#' @noRd
sort_ion_clause <- function(ions) {
  parsed <- parse_query_ions(unique(ions))
  c(
    sprintf("%s_frag", fmt_num(sort(parsed$frags))),
    sprintf("%s_nl", fmt_num(sort(parsed$nls)))
  )
}

#' @title Drop strict superset DNF clauses via Boolean absorption
#' @keywords internal
#' @noRd
drop_superset_clauses <- function(clauses) {
  n_clauses <- length(clauses)
  if (n_clauses <= 1L) {
    return(clauses)
  }

  # Boolean absorption: A | (A & B) = A (drop any strict superset of a clause)
  lens <- lengths(clauses)
  if (min(lens) == max(lens)) {
    return(clauses)
  }

  ord <- order(lens)
  sorted_lens <- lens[ord]
  sorted_clauses <- clauses[ord]
  keep_sorted <- rep(TRUE, n_clauses)
  max_len <- sorted_lens[n_clauses]

  for (i in seq_len(n_clauses - 1L)) {
    if (!keep_sorted[i]) {
      next
    }
    li <- sorted_lens[i]
    if (li == max_len) {
      break
    }
    ci <- sorted_clauses[[i]]
    for (j in (i + 1L):n_clauses) {
      if (
        keep_sorted[j] &&
          li < sorted_lens[j] &&
          all(match(ci, sorted_clauses[[j]], nomatch = 0L) > 0L)
      ) {
        keep_sorted[j] <- FALSE
      }
    }
  }

  keep_min <- logical(n_clauses)
  keep_min[ord] <- keep_sorted
  clauses[keep_min]
}

#' @title Canonicalize and absorb DNF ion clauses
#' @keywords internal
#' @noRd
absorb_dnf_clauses <- function(ion_lists) {
  clauses <- unique(Filter(length, lapply(ion_lists, sort_ion_clause)))
  drop_superset_clauses(clauses)
}

#' @title Format one ion conjunction in canonical order
#' @description Deduplicates ion tokens and joins them with `" & "`, fragments
#'   first then neutral losses, each in ascending numeric order.
#' @param ions Character vector of `_frag` / `_nl` tokens.
#' @return Single string; `""` when `ions` has no non-empty tokens.
#' @keywords internal
#' @noRd
canonical_ion_conjunction <- function(ions) {
  clause <- absorb_dnf_clauses(list(ions))
  if (length(clause) == 0L) "" else paste(clause[[1L]], collapse = " & ")
}

#' @title Distribute conjunction across two absorbed DNF clause lists
#' @keywords internal
#' @noRd
dnf_and_clauses <- function(lhs, rhs) {
  out <- vector("list", length(lhs) * length(rhs))
  idx <- 0L
  for (a in lhs) {
    for (b in rhs) {
      idx <- idx + 1L
      out[[idx]] <- c(a, b)
    }
  }
  absorb_dnf_clauses(out)
}

#' @title Parse Boolean ion query string into absorbed DNF clauses
#' @keywords internal
#' @noRd
parse_massql_dnf <- function(q) {
  tokens <- regmatches(
    q,
    gregexpr("\\(|\\)|&|\\||[^()&|[:space:]]+", q)
  )[[1L]]
  n_tok <- length(tokens)

  state <- new.env(parent = emptyenv())
  state$pos <- 1L
  peek <- function() if (state$pos <= n_tok) tokens[state$pos] else ""
  unexpected_tok <- function(tok) {
    abort_input(sprintf(
      "Unexpected token '%s' in MassQL query expression.",
      tok
    ))
  }

  parse_or <- function() {
    res <- parse_and()
    while (peek() == "|") {
      state$pos <- state$pos + 1L
      res <- absorb_dnf_clauses(c(res, parse_and()))
    }
    res
  }

  parse_and <- function() {
    res <- parse_atom()
    while (peek() == "&") {
      state$pos <- state$pos + 1L
      res <- dnf_and_clauses(res, parse_atom())
    }
    res
  }

  parse_atom <- function() {
    if (state$pos > n_tok) {
      abort_input("Unexpected end of MassQL query expression.")
    }
    tok <- peek()
    if (tok == "(") {
      state$pos <- state$pos + 1L
      inner <- parse_or()
      if (peek() != ")") {
        abort_input("Unmatched '(' in MassQL query expression.")
      }
      state$pos <- state$pos + 1L
      return(inner)
    }
    if (tok %in% c(")", "&", "|")) {
      unexpected_tok(tok)
    }
    state$pos <- state$pos + 1L
    absorb_dnf_clauses(list(tok))
  }

  clauses <- parse_or()
  if (state$pos <= n_tok) {
    unexpected_tok(peek())
  }
  clauses
}

#' @title Format MassQL tolerance and intensity qualifier suffix
#' @keywords internal
#' @noRd
format_massql_tolerance <- function(
  mzs,
  dalton,
  ppm,
  int_mod,
  is_nl = FALSE
) {
  if (dalton == 0 && ppm > 0) {
    return(paste0(":TOLERANCEPPM=", fmt_num(ppm), int_mod))
  }
  if (dalton == 0) {
    return(paste0(":TOLERANCEMZ=0", int_mod))
  }
  eff_da <- if (is_nl) {
    dalton
  } else {
    # Round up to massql_tol_step_da so the emitted window strictly contains
    # the match window; snap only within IEEE-754 rounding noise of an exact
    # multiple, and floor at massql_tol_step_da so tiny positive dalton > 0
    # never rounds down to 0.
    scaled <- mz_tolerance(max(mzs), dalton, ppm) / massql_tol_step_da
    nearest <- round(scaled)
    tol_steps <- if (
      abs(scaled - nearest) <=
        massql_tol_eps_ulps * .Machine$double.eps * max(1, abs(scaled))
    ) {
      nearest
    } else {
      ceiling(scaled)
    }
    max(massql_tol_step_da, tol_steps * massql_tol_step_da)
  }
  paste0(":TOLERANCEMZ=", fmt_num(eff_da), int_mod)
}

#' @title Format one MassQL conjunction clause
#' @keywords internal
#' @noRd
format_massql_conjunction <- function(
  ions_vec,
  dalton,
  ppm,
  int_mod,
  extra_clause = NULL,
  prec_clause = NULL
) {
  parsed <- parse_query_ions(ions_vec)
  frag_clauses <- vapply(
    parsed$frags,
    function(mz) {
      paste0(
        "MS2PROD=",
        fmt_num(mz),
        format_massql_tolerance(mz, dalton, ppm, int_mod, FALSE)
      )
    },
    character(1L)
  )
  nl_clauses <- sprintf(
    "MS2NL=%s%s",
    fmt_num(parsed$nls),
    format_massql_tolerance(parsed$nls, dalton, ppm, int_mod, TRUE)
  )
  clauses <- c(frag_clauses, nl_clauses, extra_clause, prec_clause)
  paste0(
    "QUERY scaninfo(MS2DATA) WHERE ",
    paste(clauses, collapse = " AND ")
  )
}

#' @title Factor DNF clauses differing by one same-type ion into OR syntax
#' @keywords internal
#' @noRd
try_factor_single_or_clause <- function(
  clauses,
  dalton,
  ppm,
  int_mod,
  prec_clause = NULL
) {
  common_ions <- Reduce(intersect, clauses)
  remaining <- lapply(clauses, setdiff, common_ions)
  if (!all(lengths(remaining) == 1L)) {
    return(NULL)
  }

  alt_ions <- unlist(remaining, use.names = FALSE)
  alt_parsed <- parse_query_ions(alt_ions)
  is_all_frag <- length(alt_parsed$frags) == length(alt_ions)
  if (!is_all_frag && length(alt_parsed$nls) != length(alt_ions)) {
    return(NULL)
  }

  vals <- if (is_all_frag) alt_parsed$frags else alt_parsed$nls
  or_clause <- sprintf(
    "%s=(%s)%s",
    if (is_all_frag) "MS2PROD" else "MS2NL",
    paste(fmt_num(vals), collapse = " OR "),
    format_massql_tolerance(vals, dalton, ppm, int_mod, !is_all_frag)
  )
  format_massql_conjunction(
    common_ions,
    dalton,
    ppm,
    int_mod,
    or_clause,
    prec_clause
  )
}

#' @title Translate one ion query expression string into MassQL
#' @keywords internal
#' @noRd
format_massql_single <- function(
  q,
  dalton,
  ppm,
  int_mod,
  query_sep = " ||| ",
  prec_clause = NULL
) {
  if (is.na(q) || !nzchar(trimws(q))) {
    return(if (is.null(query_sep)) character(0) else "")
  }
  clauses <- parse_massql_dnf(q)
  if (length(clauses) == 1L) {
    return(format_massql_conjunction(
      clauses[[1L]],
      dalton,
      ppm,
      int_mod,
      prec_clause = prec_clause
    ))
  }

  factored <- try_factor_single_or_clause(
    clauses,
    dalton,
    ppm,
    int_mod,
    prec_clause
  )
  if (!is.null(factored)) {
    return(factored)
  }

  queries <- vapply(
    clauses,
    format_massql_conjunction,
    character(1L),
    dalton = dalton,
    ppm = ppm,
    int_mod = int_mod,
    prec_clause = prec_clause
  )
  if (is.null(query_sep)) {
    queries
  } else {
    paste(queries, collapse = query_sep)
  }
}

#' @title Convert ion queries to MassQL syntax
#'
#' @description Translates one or more ion query expressions (such as
#'   `"108.0804_frag & 241.095_nl"`, `"100_frag & (200_frag | 300_frag)"`, or a
#'   list of ion vectors/expressions) into MassQL queries
#'   (`QUERY scaninfo(MS2DATA) WHERE ...`).
#'
#' @details Ion tokens are `<m/z>_frag` (fragment m/z) and `<mass>_nl`
#'   (neutral loss in Da), combined with `&`, `|` and parentheses (`&` binds
#'   tighter). Malformed tokens raise an error of class `stq_input_error`.
#'
#'   MassQL uses `TOLERANCEPPM` and ignores `TOLERANCEMZ` when both are given,
#'   and defaults to 0.1 Da when neither is given, so one tolerance modifier is
#'   emitted per condition:
#'   - `dalton > 0`: `TOLERANCEMZ` = `dalton + max(mz) * ppm / 1e6` rounded up
#'     to 1e-6 Da for `MS2PROD`, and `dalton` for `MS2NL`;
#'   - `dalton == 0`, `ppm > 0`: `TOLERANCEPPM` = `ppm`;
#'   - `dalton == 0`, `ppm == 0`: `TOLERANCEMZ=0`.
#'
#'   [spectra_to_queries()] computes MCC with the same windows (for `MS2NL`,
#'   `dalton`, or `nl * ppm / 1e6` when `dalton == 0`) and filters peaks with
#'   relative intensity `>= intensity_min` when `intensity_min > 0`, matching
#'   the emitted `INTENSITYPERCENT=` qualifier. Remaining boundary differences
#'   from upstream `massql` (2026.3.14):
#'   - Both `MS2PROD` and `MS2NL` use strict open m/z bounds (`>` and `<`) in
#'     MassQL where the pipeline uses closed bounds (`<=`); consequently,
#'     `TOLERANCEMZ=0` (`dalton == 0`, `ppm == 0`) matches no peaks in MassQL.
#'   - When `dalton > 0`, `MS2PROD` `TOLERANCEMZ` is rounded up to 1e-6 Da
#'     and `OR` groups use the window of their largest m/z.
#'   - Upstream `massql` requires strictly positive peak intensities when
#'     `INTENSITYPERCENT` is omitted.
#'
#'   Expressions are expanded to disjunctive normal form and absorbed
#'   (`A | (A & B) = A`). When all clauses share a common conjunction and differ
#'   by one ion of the same type, one `MS2PROD=(a OR b)` or `MS2NL=(a OR b)`
#'   condition is emitted. Otherwise one standalone MassQL query per clause is
#'   generated and joined using `query_sep` (default `" ||| "`, the GNPS/MassQL
#'   batch query separator), or returned as a character vector of individual
#'   queries inside a `list` when `query_sep = NULL`.
#'
#' @references Damiani et al. (2025) A universal language for finding mass
#'   spectrometry data patterns. \doi{10.1038/s41592-025-02660-z};
#'   <https://mwang87.github.io/MassQueryLanguage_Documentation/>
#'
#' @param query Character vector of query expressions, or a `list` of character
#'   vectors of ions or expression strings.
#' @param dalton Absolute m/z tolerance in Da. Default is `0.01`.
#' @param ppm Relative m/z tolerance in parts per million, added to `dalton`.
#'   Default is `30.0`.
#' @param intensity_min Minimal relative intensity threshold in percent
#'   (`INTENSITYPERCENT`). Omitted when `<= 0`. Default is `0.0`.
#' @param precursor_range Optional precursor m/z range restricting every
#'   query, emitted as `MS2PREC=(lo + hi) / 2:TOLERANCEMZ=(hi - lo) / 2`
#'   (MassQL excludes the two bounds): either a numeric vector `c(lo, hi)`
#'   applied to all queries, or a two-column numeric matrix with one row per
#'   query (rows containing `NA` add no condition). Default is `NULL` (no
#'   precursor condition).
#' @param query_sep Separator string used to join independent MassQL queries
#'   from unfactorable disjunctions (default `" ||| "`, the GNPS/MassQL batch
#'   separator), or `NULL` to return a `list` of character vectors of standalone
#'   MassQL queries.
#'
#' @return Character vector of MassQL query strings, or when `query_sep = NULL`
#'   an unnamed `list` of character vectors of standalone MassQL queries.
#'
#' @export
#'
#' @examples
#' to_massql("108.0804_frag & 241.095_nl", dalton = 0.01, ppm = 30)
to_massql <- function(
  query,
  dalton = 0.01,
  ppm = 30.0,
  intensity_min = 0.0,
  query_sep = " ||| ",
  precursor_range = NULL
) {
  check_tolerance_args(dalton, ppm, intensity_min)
  if (!is.null(query_sep) && !is_non_empty_string(query_sep)) {
    abort_input("`query_sep` must be NULL or a non-empty character string.")
  }

  if (length(query) == 0L) {
    format_precursor_clauses(precursor_range, 0L)
    return(if (is.null(query_sep)) list() else character(0))
  }
  if (is.list(query)) {
    query <- vapply(
      query,
      function(x) {
        if (length(x) == 1L) {
          as.character(x)
        } else {
          canonical_ion_conjunction(as.character(x))
        }
      },
      character(1L)
    )
  } else {
    query <- as.character(query)
  }

  int_mod <- if (intensity_min > 0) {
    paste0(":INTENSITYPERCENT=", fmt_num(intensity_min))
  } else {
    ""
  }
  prec_clauses <- format_precursor_clauses(precursor_range, length(query))

  if (is.null(query_sep)) {
    return(unname(Map(
      format_massql_single,
      query,
      prec_clause = prec_clauses,
      MoreArgs = list(
        dalton = dalton,
        ppm = ppm,
        int_mod = int_mod,
        query_sep = NULL
      )
    )))
  }

  unlist(
    Map(
      format_massql_single,
      query,
      prec_clause = prec_clauses,
      MoreArgs = list(
        dalton = dalton,
        ppm = ppm,
        int_mod = int_mod,
        query_sep = query_sep
      )
    ),
    use.names = FALSE
  )
}

#' @title Validate precursor ranges and format MassQL precursor conditions
#' @return List (one element per query) of `NULL` or a condition string.
#' @keywords internal
#' @noRd
format_precursor_clauses <- function(precursor_range, n) {
  out <- vector("list", n)
  if (is.null(precursor_range)) {
    return(out)
  }
  rng <- if (is.matrix(precursor_range)) {
    precursor_range
  } else {
    matrix(precursor_range, nrow = 1L)
  }
  ok_shape <- is.numeric(rng) &&
    ncol(rng) == 2L &&
    (nrow(rng) == 1L || nrow(rng) == n)
  if (!ok_shape) {
    abort_input(paste(
      "`precursor_range` must be NULL, a numeric vector c(lo, hi),",
      "or a two-column numeric matrix with one row per query."
    ))
  }
  half_na <- xor(is.na(rng[, 1L]), is.na(rng[, 2L]))
  if (any(half_na)) {
    abort_input(
      "`precursor_range` rows must have both bounds set or both NA."
    )
  }
  set <- stats::complete.cases(rng)
  finite <- is.finite(rng[, 1L]) & is.finite(rng[, 2L])
  ordered <- rng[, 1L] >= 0 & rng[, 1L] <= rng[, 2L]
  bad <- set & !(finite & ordered)
  if (any(bad)) {
    abort_input(
      "`precursor_range` values must be finite with 0 <= lo <= hi."
    )
  }
  if (nrow(rng) == 1L) {
    rng <- rng[rep(1L, n), , drop = FALSE]
    set <- rep(set, n)
  }
  for (i in which(set)) {
    out[[i]] <- sprintf(
      "MS2PREC=%s:TOLERANCEMZ=%s",
      fmt_num((rng[i, 1L] + rng[i, 2L]) / 2),
      fmt_num((rng[i, 2L] - rng[i, 1L]) / 2)
    )
  }
  out
}

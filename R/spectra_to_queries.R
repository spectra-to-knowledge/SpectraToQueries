#' @title Assemble the output table from fitted rules
#' @description Returns the basic four columns, or with `p$report == "full"`
#'   the confusion counts on all scored spectra, precision, recall and the
#'   columns of the enabled options. `validation` is the cross-validation (or
#'   full validation) table; it supplies the held-out background columns and,
#'   under `p$validate`, the validation columns.
#' @keywords internal
#' @noRd
format_report <- function(fit, p, validation = NULL) {
  rules <- if (is.null(fit)) empty_rule_table() else fit$rules
  basic <- rules[, c("skeleton", "mcc", "combined_ions", "massql")]
  if (!identical(p$report, "full")) {
    return(basic)
  }
  n <- nrow(rules)
  out <- basic
  if (identical(p$feature_mode, "formula")) {
    out$combined_formulas <- if (n > 0L) {
      expression_formulas(rules$combined_ions, fit$formulas)
    } else {
      character(0)
    }
  }
  counts <- matrix(0, nrow = n, ncol = 5L)
  bg_counts <- matrix(0, nrow = n, ncol = 2L)
  if (n > 0L) {
    labels <- fit$qd$skeleton
    is_bg <- labels == background_label()
    n_bg <- sum(is_bg)
    for (i in seq_len(n)) {
      h <- rule_hits(
        rules$clauses[[i]],
        c(rules$prec_lo[[i]], rules$prec_hi[[i]]),
        fit$qd,
        p$dalton,
        p$ppm,
        hits = fit$hits
      )
      pos <- labels == rules$skeleton[[i]]
      tp <- sum(h & pos)
      fp <- sum(h & !pos)
      n_pos <- sum(pos)
      counts[i, ] <- c(n_pos, tp, fp, n_pos - tp, sum(!h & !pos))
      bg_counts[i, ] <- c(n_bg, sum(h & is_bg))
    }
  }
  out$n_pos <- as.integer(counts[, 1L])
  out$n_structures <- if (n > 0L) {
    lib_n <- length(fit$groups)
    vapply(
      rules$skeleton,
      function(s) {
        length(unique(fit$groups[fit$qd$skeleton[seq_len(lib_n)] == s]))
      },
      integer(1L),
      USE.NAMES = FALSE
    )
  } else {
    integer(0)
  }
  out$tp <- as.integer(counts[, 2L])
  out$fp <- as.integer(counts[, 3L])
  out$fn <- as.integer(counts[, 4L])
  out$tn <- as.integer(counts[, 5L])
  out$precision <- safe_ratio(out$tp, out$tp + out$fp)
  out$recall <- safe_ratio(out$tp, out$n_pos)
  if (isTRUE(p$precursor_range)) {
    out$prec_lo <- rules$prec_lo
    out$prec_hi <- rules$prec_hi
  }
  if (isTRUE(p$has_background)) {
    out$bg_n <- as.integer(bg_counts[, 1L])
    out$bg_fp <- as.integer(bg_counts[, 2L])
    out$bg_fpr <- safe_ratio(out$bg_fp, out$bg_n)
    held <- match(out$skeleton, validation$skeleton)
    for (cl in c("cv_bg_fpr", "fdr_at_prevalence")) {
      out[[cl]] <- if (is.null(validation)) {
        rep(NA_real_, n)
      } else {
        validation[[cl]][held]
      }
    }
  }
  if (identical(p$search, "exhaustive")) {
    out$search_complete <- as.logical(rules$search_complete)
  }
  if (isTRUE(p$validate)) {
    out <- cbind(out, validation_columns(validation, out$skeleton))
  }
  out
}

#' @title Prepare library spectra: MS2 only, non-empty trimmed class labels
#' @keywords internal
#' @noRd
prepare_library_spectra <- function(spectra_obj) {
  spectra_obj <- Spectra::filterMsLevel(spectra_obj, 2L)
  skel_raw <- trimws(as.character(spectra_obj$SKELETON))
  valid_skel <- !is.na(skel_raw) & nzchar(skel_raw)
  if (!all(valid_skel)) {
    spectra_obj <- spectra_obj[valid_skel]
    skel_raw <- skel_raw[valid_skel]
  }
  if (length(spectra_obj) == 0L) {
    return(spectra_obj)
  }
  spectra_obj$SKELETON <- skel_raw
  skel_norm <- normalize_skeleton_labels(skel_raw)
  if (length(unique(skel_norm)) < length(unique(skel_raw))) {
    warning(
      "Distinct `SKELETON` labels collide after '+' to '.' normalization.",
      call. = FALSE
    )
  }
  if (background_label() %in% skel_norm) {
    abort_input(sprintf(
      "`SKELETON` label '%s' is reserved for background spectra.",
      background_label()
    ))
  }
  spectra_obj
}

#' @title Spectra to queries
#'
#' @description Converts tandem mass spectra into diagnostic fragment (`_frag`)
#'   and neutral-loss (`_nl`) ion queries ranked by Matthews Correlation
#'   Coefficient (MCC), together with ready-to-run MassQL queries.
#'
#' @details
#' For each skeleton class with at least `n_skel_min` spectra, the pipeline:
#' 1. Normalizes MS2 intensities after precursor peak removal, removes
#'    sub-threshold and non-positive neutral-loss peaks (spectra without a
#'    finite positive `precursorMz` keep fragments and are excluded from
#'    neutral-loss matching), aligns m/z values across spectra using
#'    intensity-weighted consensus centroids within `dalton + mz * ppm / 1e6`,
#'    and drops non-positive rounded candidate features. Because precursor peaks
#'    are removed before base-peak normalization during discovery, discovery
#'    yields a superset relative to step 2 when `intensity_min > 0`.
#' 2. Evaluates candidate fragment and neutral-loss centroids against the input
#'    spectra normalized to each raw spectrum's base peak (keeping peaks with
#'    relative intensity `>= intensity_min` when `intensity_min > 0`),
#'    matching MassQL `INTENSITYPERCENT=`. A neutral loss `nl` matches a peak
#'    within `dalton + nl * ppm / 1e6` of `precursor_mz - nl > 0`, the window
#'    of the emitted MassQL `MS2NL` condition.
#' 3. Selects up to `ions_max` candidate ions per skeleton using greedy
#'    hitting-set pruning on 100%-recall ions followed by forward conjunctive
#'    MCC selection with negative-class `phi` correlation penalty weighted by
#'    `mrmr_redundancy_weight` (mRMR).
#' 4. Prunes the power set of ion combinations via Branch-and-Bound when the
#'    optimistic zero-FP upper bound cannot reach the current best MCC.
#' 5. Returns, per skeleton, the conjunction with the highest MCC (rounded to
#'    `decimals`); ties go to fewer ions, then higher unrounded MCC, higher
#'    precision, more fragments, and finally canonical ion order. It is
#'    translated to MassQL via [to_massql()].
#'
#' MCC is computed over all MS2 spectra with a non-empty `SKELETON`, with the
#' skeleton as the positive class and all other skeletons as negatives:
#' \deqn{
#'   MCC = \frac{TP \cdot TN - FP \cdot FN}
#'   {\sqrt{(TP+FP)(TP+FN)(TN+FP)(TN+FN)}}
#' }{
#'   MCC = (TP*TN - FP*FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))
#' }
#' and is set to 0 when the denominator is 0 (Matthews 1975,
#' \doi{10.1016/0005-2795(75)90109-9}; Chicco and Jurman 2020,
#' \doi{10.1186/s12864-019-6413-7}).
#'
#' **Interpreting `mcc`.** The reported `mcc` is an in-sample value: the best
#' of many candidate combinations, scored on the same spectra used to select
#' it, with only the other library classes as negatives. With few spectra per
#' class it is optimistic, and it says nothing about false positives among
#' compounds outside the library. Use `validate = TRUE` to estimate
#' out-of-sample performance (`cv_mcc`) and whether a query beats chance
#' (`perm_p`, `perm_q`), and `background` to measure false positives on
#' non-target spectra. Cross-validation (`cv_folds` or `validate = TRUE`)
#' keeps all spectra of one structure (same InChIKey first block, InChI main
#' layers or SMILES) in the same fold, so `cv_mcc` estimates performance on
#' structures absent from the library; `n_structures` gives the number of
#' distinct structures behind each class.
#'
#' **Options.** `feature_mode = "formula"` replaces m/z binning by subformula
#' annotation, `search = "exhaustive"` removes the heuristic candidate
#' preselection (at a cost that grows quickly with `ions_max`),
#' `max_clauses > 1` allows disjunctions of conjunctions, and
#' `precursor_range = TRUE` adds a precursor m/z window. All are off by
#' default.
#'
#' @param spectra A [Spectra::Spectra] object, a portable `data.frame` (such as
#'   [mia_spectra_df] or [mia_spectra_grouped_df]), or a file path to an MGF
#'   file. If `NULL`, loads the example [mia_spectra_df] dataset. If the string
#'   `"grouped"`, loads the grouped example [mia_spectra_grouped_df] dataset.
#' @param export Export file path for the resulting TSV table (or `NULL` to
#'   skip writing to disk). Default is `"data/interim/queries.tsv"`.
#' @param dalton Absolute m/z tolerance in Da, added to the `ppm` term: two m/z
#'   values match when `|a - b| <= dalton + b * ppm / 1e6`. Default is `0.01`.
#' @param decimals Decimal places for reported m/z values and MCC; MCC ties are
#'   resolved at this precision. Default is `4L`.
#' @param intensity_min Relative intensity threshold in percent of the base peak
#'   (0 to 100). Candidate discovery normalizes after precursor peak removal
#'   and keeps peaks `>= intensity_min` (yielding a candidate superset); MCC
#'   evaluation normalizes to each raw spectrum's base peak and keeps peaks
#'   `>= intensity_min` when `intensity_min > 0`, matching MassQL
#'   `INTENSITYPERCENT=`. Default is `0.0` (all peaks).
#' @param ions_max Maximal number of ions in a query combination. Default is
#'   `10L`.
#' @param n_skel_min Minimal number of MS2 spectra per skeleton class
#'   (spectra without peaks count). Default is `5L`.
#' @param n_spec_min Minimal number of spectra (all classes) in which a fragment
#'   or neutral loss must be found to be a candidate. Default is `3L`.
#' @param ppm Relative m/z tolerance in parts per million, added to `dalton`.
#'   Default is `30.0`.
#' @param mcc_min Minimal single-ion Matthews Correlation Coefficient, in
#'   `[-1, 1]`. Default is `0.0`.
#' @param precision_min Minimal single-ion precision (pre-filter before MCC).
#'   Default is `0.0`.
#' @param recall_min Minimal single-ion recall (pre-filter before MCC). Default
#'   is `0.0`.
#' @param zero_val Feature filter: fragment and neutral-loss features whose
#'   relative intensity (0 to 100 per spectrum), summed over all spectra, is
#'   `<= zero_val` are not evaluated. Default is `0.0` (drop all-zero features).
#' @param mrmr_redundancy_weight Non-negative weight applied to the mean
#'   absolute negative-class `phi` correlation penalty during forward mRMR
#'   candidate selection (`score = best_conj_mcc - mrmr_redundancy_weight *
#'   mean_abs_phi`). Set to `0` to disable redundancy penalization. Default is
#'   `0.3` (empirical heuristic from Szwarc et al. 2025). The setting has
#'   little measurable effect on MIADB: for weights from `0` to `1`, the mean
#'   in-sample MCC and the mean structure-level cross-validated MCC each vary
#'   by at most 0.02 (the latter between 0.18 and 0.20 on the raw library and
#'   between 0.16 and 0.18 on the grouped one), with no weight best on both.
#' @param verbose Logical scalar; if `TRUE`, prints pipeline progress messages.
#'   Default is `FALSE`.
#' @param cv_folds Optional integer scalar (`>= 2`) enabling deterministic
#'   stratified k-fold cross-validation, grouped as described for `cv_group`.
#'   When non-`NULL`, appends a `cv_mcc` column containing pooled out-of-fold
#'   MCC (rounded to `decimals`) evaluated against queries discovered
#'   independently on each training fold (classes
#'   are kept in a training fold when they have at least
#'   `max(2, floor(n_skel_min * (cv_folds - 1) / cv_folds))` spectra there).
#'   With non-default rule options (`feature_mode`, `search`, `max_clauses`,
#'   `precursor_range`, `background`), the whole configured pipeline is refit
#'   on each training fold. Default is `NULL` (no cross-validation; with
#'   `validate = TRUE`, `control$cv_folds` folds are used).
#' @param cv_group Optional non-empty character string naming a metadata column
#'   in `spectra` (e.g., an InChIKey connectivity block or scaffold ID) whose
#'   identical non-`NA`, non-empty values are kept strictly within the same CV
#'   fold to prevent structural leakage. Ignored when `cv_folds` is `NULL`
#'   and `validate` is `FALSE`. With `cv_group = NULL`, folds are grouped by
#'   structure (spectra sharing an InChIKey connectivity block, InChI main
#'   layers or SMILES; spectra without any of these are their own group) unless
#'   `control$cv_grouping = "spectrum"`. Default is `NULL`.

#' @param class_col Name of the spectra variable holding class labels. Default
#'   is `"SKELETON"` (lowercase `skeleton` is accepted as a fallback).
#' @param feature_mode Candidate discovery mode. `"mz"` (default) bins and
#'   harmonizes observed m/z values. `"formula"` annotates every peak with a
#'   subformula of its precursor ion (derived from an `INCHI` or `FORMULA`
#'   variable plus `ADDUCT`, and checked against `precursorMz`), discards
#'   unexplained peaks, and uses theoretical fragment and loss masses as
#'   candidates; spectra without a valid ion formula contribute no candidates
#'   but are still evaluated. The output then gains a `combined_formulas`
#'   column. Conditions match within `dalton` and `ppm`, which are wider than
#'   the annotation window by default, so each condition is labeled with every
#'   formula assigned to a library peak it matches, joined with `/`: the
#'   formula whose mass is queried comes first, the others are alternatives the
#'   query cannot exclude.
#' @param search Combination search. `"mrmr"` (default) preselects up to
#'   `ions_max` candidates per class (hitting set + mRMR) before
#'   Branch-and-Bound. `"exhaustive"` searches all filtered candidates with an
#'   admissible MCC bound, up to `ions_max` ions and `control$max_nodes` node
#'   expansions per class (see column `search_complete`).
#' @param max_clauses Maximal number of conjunctive clauses per class rule.
#'   With `max_clauses > 1`, clauses are added greedily (`A | B`) while the
#'   rounded MCC strictly improves. Default is `1L` (pure conjunctions).
#' @param precursor_range Logical; if `TRUE`, each rule also requires the
#'   precursor m/z to lie within the class precursor range (widened by the
#'   m/z tolerance and `control$precursor_margin`), emitted as an `MS2PREC`
#'   condition centered on the range with `TOLERANCEMZ` set to its half-width.
#'   Default is `FALSE`.
#' @param background Optional non-target spectra (`Spectra`, `data.frame`, or
#'   MGF path) used only as negatives during learning and evaluation, so rules
#'   avoid matching compounds outside the library. Adds to full reports the
#'   in-sample columns `bg_n`, `bg_fp`, and `bg_fpr`, and the cross-validated
#'   columns `cv_bg_fpr` (false-positive rate on held-out background spectra,
#'   with all spectra of one background structure held out together)
#'   and `fdr_at_prevalence`: the false discovery rate expected at class
#'   prevalence `control$prevalence`, from the held-out recall and the held-out
#'   background false-positive rate estimated as `(fp + 1) / (n + 1)`, so that
#'   no observed false positive does not read as a rate of zero. Both are `NA`
#'   without cross-validation (`cv_folds` or `validate = TRUE`).
#' @param report `"basic"` (default) returns `skeleton`, `mcc`,
#'   `combined_ions`, `massql`. `"full"` adds the class size `n_pos`, the
#'   number of distinct structures `n_structures`, confusion counts over all
#'   scored spectra (`tp`, `fp`, `fn`, `tn`), `precision`, `recall`, and
#'   mode-specific columns: `combined_formulas` (`feature_mode = "formula"`),
#'   `prec_lo` / `prec_hi` (`precursor_range = TRUE`), `bg_n` / `bg_fp` /
#'   `bg_fpr` / `cv_bg_fpr` / `fdr_at_prevalence` (`background` supplied), and
#'   `search_complete` (`search = "exhaustive"`).
#' @param validate Logical; if `TRUE` (implies `report = "full"`), adds
#'   out-of-sample and significance estimates: grouped stratified
#'   cross-validation (`cv_mcc`, `cv_mcc_sd`, `cv_precision`, `cv_recall`; the
#'   whole pipeline is refit on each training split, with folds assigned as
#'   for `cv_folds` and grouped as described for `cv_group`), a
#'   label-permutation null (`perm_p`, and Benjamini-Hochberg `perm_q` across
#'   classes; labels are permuted across all structure groups without
#'   restricting to equal-size groups, breaking majority-label ties
#'   alphabetically, and the whole selection is rerun per permutation; only
#'   permutations that give the class at least `n_skel_min` spectra count, so
#'   the smallest possible `perm_p` is `1 / (count + 1)`, which stays large for
#'   classes that owe their size to a few replicated structures), and
#'   bootstrap percentile intervals of the in-sample MCC
#'   of the selected rule (`mcc_ci_lo`, `mcc_ci_hi`; degenerate resamples with
#'   zero or all positives yield `NA` and are omitted from quantiles, and
#'   intervals do not account for selection). All reported MCC summaries are
#'   rounded to `decimals`. Default is `FALSE`.
#' @param control Named list of advanced settings: `cv_folds` (default `5`,
#'   used by `validate` when the `cv_folds` argument is `NULL`),
#'   `n_perm` (`99`), `n_boot` (`200`), `seed` (`1`), `prevalence` (`0.01`),
#'   `formula_ppm` (`10`), `formula_dalton` (`0.002`), `max_nodes` (`1e5`),
#'   `precursor_margin` (`0`, Da), and `cv_grouping` (`"structure"`, or
#'   `"spectrum"` for replicate-level folds, which are optimistic when a
#'   structure has several spectra; permutation and bootstrap still resample
#'   structures).
#'
#' @return Invisibly returns a `data.frame` with columns `skeleton`, `mcc`,
#'   `combined_ions`, and `massql` (plus `cv_mcc` when `cv_folds` is
#'   non-`NULL`, and the columns described for `report`,
#'   `feature_mode`, `precursor_range`, `background`, `search`, and
#'   `validate`), and writes the TSV table to `export` when `export` is
#'   non-`NULL`.
#'
#' @export
#'
#' @examples
#' df <- data.frame(
#'   msLevel = c(2L, 2L, 2L, 2L),
#'   SKELETON = c("SkelA", "SkelA", "SkelB", "SkelB"),
#'   precursorMz = c(300.0, 300.0, 300.0, 300.0)
#' )
#' df$mz <- list(
#'   c(100.0, 150.0),
#'   c(100.0, 160.0),
#'   c(200.0, 250.0),
#'   c(200.0, 260.0)
#' )
#' df$intensity <- list(c(80, 100), c(70, 100), c(90, 100), c(85, 100))
#' spectra_to_queries(
#'   spectra = df,
#'   export = NULL,
#'   n_skel_min = 2L,
#'   n_spec_min = 2L
#' )
spectra_to_queries <- function(
  spectra = NULL,
  export = "data/interim/queries.tsv",
  dalton = 0.01,
  decimals = 4L,
  intensity_min = 0.0,
  ions_max = 10L,
  n_skel_min = 5L,
  n_spec_min = 3L,
  ppm = 30.0,
  mcc_min = 0.0,
  precision_min = 0.0,
  recall_min = 0.0,
  zero_val = 0.0,
  mrmr_redundancy_weight = 0.3,
  verbose = FALSE,
  cv_folds = NULL,
  cv_group = NULL,
  class_col = "SKELETON",
  feature_mode = c("mz", "formula"),
  search = c("mrmr", "exhaustive"),
  max_clauses = 1L,
  precursor_range = FALSE,
  background = NULL,
  report = c("basic", "full"),
  validate = FALSE,
  control = list()
) {
  feature_mode <- match_choice(feature_mode, "feature_mode", c("mz", "formula"))
  search <- match_choice(search, "search", c("mrmr", "exhaustive"))
  report <- match_choice(report, "report", c("basic", "full"))
  validate_stq_inputs(
    spectra = spectra,
    export = export,
    dalton = dalton,
    decimals = decimals,
    intensity_min = intensity_min,
    ions_max = ions_max,
    n_skel_min = n_skel_min,
    n_spec_min = n_spec_min,
    ppm = ppm,
    mcc_min = mcc_min,
    precision_min = precision_min,
    recall_min = recall_min,
    zero_val = zero_val,
    mrmr_redundancy_weight = mrmr_redundancy_weight,
    verbose = verbose,
    cv_folds = cv_folds,
    cv_group = cv_group
  )
  validate_stq_extensions(
    class_col = class_col,
    max_clauses = max_clauses,
    precursor_range = precursor_range,
    background = background,
    validate = validate
  )
  p <- list(
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    intensity_min = intensity_min,
    ions_max = ions_max,
    n_skel_min = n_skel_min,
    n_spec_min = n_spec_min,
    mcc_min = mcc_min,
    precision_min = precision_min,
    recall_min = recall_min,
    zero_val = zero_val,
    mrmr_redundancy_weight = mrmr_redundancy_weight,
    verbose = verbose,
    cv_folds = cv_folds,
    cv_group = cv_group,
    feature_mode = feature_mode,
    search = search,
    max_clauses = max_clauses,
    precursor_range = precursor_range,
    report = if (validate) "full" else report,
    validate = validate,
    has_background = !is.null(background),
    control = stq_control(control)
  )

  lib <- load_input_spectra(spectra, verbose = verbose, class_col = class_col)
  lib <- prepare_library_spectra(lib)
  check_cv_settings(lib, p)
  if (length(lib) == 0L) {
    return(write_query_table(
      add_cv_column(format_report(NULL, p), p, numeric(0)),
      export
    ))
  }
  bg <- if (is.null(background)) {
    NULL
  } else {
    load_background_data(background, intensity_min = intensity_min)
  }
  fit <- fit_queries(lib, bg, p)
  fit$groups <- structure_groups(lib)
  validation <- NULL
  if (validate && nrow(fit$rules) > 0L) {
    log_step(verbose, "Validating queries.")
    validation <- validate_rules(lib, bg, fit, p)
  } else if (!validate && !is.null(cv_folds)) {
    log_step(
      verbose,
      "Running ",
      as.integer(cv_folds),
      "-fold cross-validation",
      if (!is.null(cv_group)) paste0(" grouped by `", cv_group, "`") else "",
      "."
    )
    validation <- cross_validate_rules(
      lib,
      bg,
      fit,
      p,
      cv_groups(lib, fit, p)
    )
  }
  write_query_table(
    add_cv_column(format_report(fit, p, validation), p, validation$cv_mcc),
    export
  )
}

#' @title Emit a progress message when verbose is TRUE
#' @keywords internal
#' @noRd
log_step <- function(verbose, ...) {
  if (isTRUE(verbose)) {
    message(...)
  }
}

#' @title Normalize and intensity-filter spectra
#' @keywords internal
#' @noRd
normalize_and_filter_spectra <- function(sp, intensity_min) {
  sp |>
    Spectra::addProcessing(normalize_peaks()) |>
    Spectra::filterIntensity(intensity = c(intensity_min, Inf)) |>
    Spectra::applyProcessing()
}

#' @title Remove precursor and above-precursor peaks when precursorMz is finite
#' @keywords internal
#' @noRd
filter_precursor_peaks_finite <- function(dalton, ppm) {
  function(x, ...) {
    prec_mz <- list(...)[["precursorMz"]]
    if (
      nrow(x) > 0L &&
        !is.null(prec_mz) &&
        is.finite(prec_mz) &&
        prec_mz > 0
    ) {
      cutoff <- prec_mz - mz_tolerance(prec_mz, dalton, ppm)
      x <- x[is.finite(x[, 1L]) & x[, 1L] < cutoff, , drop = FALSE]
    }
    x
  }
}

#' @title Pad high-m/z sentinels before deisotoping
#' @keywords internal
#' @noRd
pad_deisotope_sentinels <- function(dalton, ppm) {
  function(x, ...) {
    nr <- nrow(x)
    if (nr == 0L || !is.finite(x[nr, 1L])) {
      return(x)
    }
    s1 <- max(
      1e5,
      (x[nr, 1L] + 1000.0) * (1.0 + ppm / 1e6) + dalton + 1000.0
    )
    gap <- max(1e5, (s1 + 1000.0) * (ppm / 1e6) + dalton + 1000.0)
    sentinels <- x[c(nr, nr), , drop = FALSE]
    sentinels[, 1L] <- c(s1, s1 + gap)
    sentinels[, 2L] <- c(1.0, 1.0)
    rbind(x, sentinels)
  }
}

#' @title Strip high-m/z sentinels after deisotoping
#' @keywords internal
#' @noRd
strip_deisotope_sentinels <- function() {
  function(x, ...) {
    nr <- nrow(x)
    if (nr < 2L || !is.finite(x[nr, 1L])) {
      return(x)
    }
    x[seq_len(nr - 2L), , drop = FALSE]
  }
}

#' @title Remove non-finite m/z peaks and ensure ascending m/z order
#' @keywords internal
#' @noRd
filter_finite_mz <- function() {
  function(x, ...) {
    if (nrow(x) > 0L) {
      mz <- x[, 1L]
      fin <- is.finite(mz)
      if (!all(fin)) {
        x <- x[fin, , drop = FALSE]
        mz <- x[, 1L]
      }
      if (length(mz) > 1L && is.unsorted(mz)) {
        x <- x[order(mz), , drop = FALSE]
      }
    }
    x
  }
}

#' @title Preprocess spectra (reduce, combine by title, deisotope, normalize)
#' @keywords internal
#' @noRd
preprocess_spectra <- function(spectra_obj, dalton, ppm, intensity_min) {
  sp <- spectra_obj |>
    Spectra::addProcessing(filter_finite_mz()) |>
    Spectra::reduceSpectra(tolerance = dalton, ppm = ppm)
  if ("TITLE" %in% Spectra::spectraVariables(sp)) {
    titles <- as.character(sp$TITLE)
    if (anyDuplicated(titles, incomparables = NA) > 0L) {
      # `combineSpectra()` drops spectra whose grouping key is NA
      no_title <- is.na(titles)
      titles <- paste0("T:", titles)
      titles[no_title] <- sprintf("NA:%d", which(no_title))
      sp <- Spectra::combineSpectra(sp, f = titles)
    }
  }
  sp |>
    Spectra::addProcessing(pad_deisotope_sentinels(dalton, ppm)) |>
    Spectra::deisotopeSpectra(tolerance = dalton, ppm = ppm) |>
    Spectra::addProcessing(strip_deisotope_sentinels()) |>
    Spectra::addProcessing(
      filter_precursor_peaks_finite(dalton, ppm),
      spectraVariables = "precursorMz"
    ) |>
    normalize_and_filter_spectra(intensity_min) |>
    Spectra::filterEmptySpectra()
}

#' @title Build feature matrix from harmonized spectra and fix m/z centroids
#' @keywords internal
#' @noRd
build_feature_matrix <- function(
  spectra_obj,
  dalton,
  ppm,
  decimals,
  n_spec_min
) {
  pks <- Spectra::peaksData(spectra_obj)
  mat <- create_matrix(spectra_obj, name = spectra_obj$SKELETON, pks = pks)
  refine_feature_mzs(
    mat,
    spectra = spectra_obj,
    decimals = decimals,
    dalton = dalton,
    ppm = ppm,
    pks = pks
  ) |>
    filter_matrix(n = n_spec_min)
}

#' @title Build feature matrix with suffixed ion column names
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
  mat <- build_feature_matrix(
    spectra_obj,
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  rounded_mzs <- round(as.numeric(colnames(mat)), decimals)
  keep <- is.finite(rounded_mzs) & rounded_mzs > 0
  mat <- mat[, keep, drop = FALSE]
  if (ncol(mat) > 0L) {
    colnames(mat) <- sprintf("%s_%s", fmt_num(rounded_mzs[keep]), suffix)
  }
  mat
}

#' @title Discover m/z-binned fragment and neutral-loss candidate ions
#' @description Label-free candidate discovery (0.1.0 algorithm): preprocess,
#'   harmonize m/z across spectra, derive neutral losses, build feature
#'   matrices and keep features present in `>= n_spec_min` spectra with summed
#'   relative intensity `> zero_val`.
#' @return Character vector of `_frag` / `_nl` tokens.
#' @keywords internal
#' @noRd
discover_mz_ions <- function(
  spectra_obj,
  dalton,
  ppm,
  decimals,
  intensity_min,
  n_spec_min,
  zero_val,
  verbose = FALSE
) {
  log_step(
    verbose,
    "Preprocessing ",
    length(spectra_obj),
    " MS2 spectra (relative intensity >= ",
    intensity_min,
    "%)."
  )
  sp_1 <- preprocess_spectra(
    spectra_obj,
    dalton = dalton,
    ppm = ppm,
    intensity_min = intensity_min
  )
  log_step(
    verbose,
    "Harmonizing fragment and neutral-loss m/z values (tolerance ",
    dalton,
    " Da + ",
    ppm,
    " ppm)."
  )
  sp_w <- harmonize_mzs(sp_1, dalton = dalton, ppm = ppm)
  sp_nl <- sp_1 |>
    Spectra::neutralLoss(
      Spectra::PrecursorMzParam(
        filterPeaks = "abovePrecursor",
        msLevel = 2L,
        tolerance = dalton,
        ppm = ppm
      )
    ) |>
    Spectra::reduceSpectra(tolerance = dalton, ppm = ppm) |>
    normalize_and_filter_spectra(intensity_min)
  sp_w_nl <- harmonize_mzs(sp_nl, dalton = dalton, ppm = ppm)

  frag_mat <- extract_feature_matrix(
    sp_w,
    suffix = "frag",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  nl_mat <- extract_feature_matrix(
    sp_w_nl,
    suffix = "nl",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  unique(c(
    colnames(frag_mat)[colSums(frag_mat) > zero_val],
    colnames(nl_mat)[colSums(nl_mat) > zero_val]
  ))
}

#' @title Discover candidate ions with the configured feature mode
#' @return `list(ions, formulas)`; `formulas` is `NULL` in `"mz"` mode.
#' @keywords internal
#' @noRd
discover_candidates <- function(spectra_obj, p) {
  if (identical(p$feature_mode, "formula")) {
    d <- discover_formula_ions(
      spectra_obj,
      decimals = p$decimals,
      intensity_min = p$intensity_min,
      n_spec_min = p$n_spec_min,
      zero_val = p$zero_val,
      formula_ppm = p$control$formula_ppm,
      formula_dalton = p$control$formula_dalton
    )
    log_step(
      p$verbose,
      "Formula-annotated ",
      d$n_annotated,
      " of ",
      length(spectra_obj),
      " spectra."
    )
    return(list(ions = d$ions, formulas = d$formulas))
  }
  list(
    ions = discover_mz_ions(
      spectra_obj,
      dalton = p$dalton,
      ppm = p$ppm,
      decimals = p$decimals,
      intensity_min = p$intensity_min,
      n_spec_min = p$n_spec_min,
      zero_val = p$zero_val,
      verbose = p$verbose
    ),
    formulas = NULL
  )
}

#' @title Concatenate library and background query data
#' @keywords internal
#' @noRd
combine_query_data <- function(qd, bg) {
  if (is.null(bg) || length(bg$mz) == 0L) {
    return(qd)
  }
  list(
    mz = c(qd$mz, bg$mz),
    precursor_mz = c(qd$precursor_mz, bg$precursor_mz),
    skeleton = c(qd$skeleton, rep(background_label(), length(bg$mz)))
  )
}

#' @title Fit diagnostic rules on a library (and optional background)
#' @description Runs candidate discovery on the library spectra, scores every
#'   candidate on library plus background spectra, and learns one rule per
#'   class.
#' @return `list(rules, qd, formulas)`; `rules` is the `learn_rules()` table
#'   (empty when no candidates are found).
#' @keywords internal
#' @noRd
fit_queries <- function(lib, bg, p) {
  log_step(p$verbose, "Discovering candidate ions (", p$feature_mode, ").")
  disc <- discover_candidates(lib, p)
  qd <- combine_query_data(
    prepare_query_data(lib, intensity_min = p$intensity_min),
    bg
  )
  empty <- list(rules = empty_rule_table(), qd = qd, formulas = disc$formulas)
  if (length(disc$ions) == 0L) {
    return(empty)
  }
  hits <- precompute_ion_hits(
    unique_ions = disc$ions,
    all_mz = qd$mz,
    precursor_mz = qd$precursor_mz,
    valid_prec_and_spec = is.finite(qd$precursor_mz) & (lengths(qd$mz) > 0L),
    dalton = p$dalton,
    ppm = p$ppm
  )
  log_step(p$verbose, "Selecting candidate ions per skeleton.")
  log_step(p$verbose, "Searching ion combinations.")
  rules <- learn_rules(hits, qd$skeleton, qd$precursor_mz, p)
  list(rules = rules, qd = qd, formulas = disc$formulas, hits = hits)
}

#' @title Empty learned-rule table
#' @keywords internal
#' @noRd
empty_rule_table <- function() {
  tab <- empty_query_table()
  tab$clauses <- list()
  tab$prec_lo <- numeric(0)
  tab$prec_hi <- numeric(0)
  tab$search_complete <- logical(0)
  tab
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
#'    within `dalton` (or `nl * ppm / 1e6` when `dalton == 0`) of
#'    `precursor_mz - nl > 0`, the window of the emitted MassQL `MS2NL`
#'    condition.
#' 3. Selects up to `ions_max` candidate ions per skeleton using greedy
#'    hitting-set pruning on 100%-recall ions followed by forward conjunctive
#'    MCC selection with negative-class `phi` correlation penalty weighted by
#'    `mrmr_redundancy_weight` (mRMR).
#' 4. Prunes the power set of ion combinations via Branch-and-Bound when the
#'    optimistic zero-FP upper bound cannot reach the current best MCC.
#' 5. Returns, per skeleton, the conjunction with the highest MCC (rounded to
#'    `decimals`); ties go to fewer ions, then higher unrounded MCC, higher
#'    precision, and more fragments. It is translated to MassQL via
#'    [to_massql()].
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
#' non-target spectra. Cross-validation keeps all spectra of one structure
#' (InChIKey first block or InChI main layers) in the same fold, so `cv_mcc`
#' estimates performance on structures absent from the library; `n_structures`
#' gives the number of distinct structures behind each class.
#'
#' **Options.** `feature_mode = "formula"` replaces m/z binning by subformula
#' annotation, `search = "exhaustive"` removes the heuristic candidate
#' preselection (at a cost that grows quickly with `ions_max`),
#' `max_clauses > 1` allows disjunctions of conjunctions, and
#' `precursor_range = TRUE` adds a precursor m/z window. All are off by
#' default; outputs with default arguments are unchanged.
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
#'   `0.3` (empirical heuristic from Szwarc et al. 2025); on MIADB, weights in
#'   `[0.1, 0.3]` give nearly identical, parsimonious queries, whereas `0`
#'   trades ~0.01 higher mean MCC for slightly more ions and weights `>= 0.5`
#'   lower grouped mean MCC.
#' @param verbose Logical scalar; if `TRUE`, prints pipeline progress messages.
#'   Default is `FALSE`.
#' @param class_col Name of the spectra variable holding class labels. Default
#'   is `"SKELETON"` (lowercase `skeleton` is accepted as a fallback).
#' @param feature_mode Candidate discovery mode. `"mz"` (default) bins and
#'   harmonizes observed m/z values. `"formula"` annotates every peak with a
#'   subformula of its precursor ion (derived from an `INCHI` or `FORMULA`
#'   variable plus `ADDUCT`, and checked against `precursorMz`), discards
#'   unexplained peaks, and uses theoretical fragment and loss masses as
#'   candidates; spectra without a valid ion formula contribute no candidates
#'   but are still evaluated. The output then gains a `combined_formulas`
#'   column.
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
#'   m/z tolerance and `control$precursor_margin`), emitted as
#'   `MS2PREC=X AND X=range(min=, max=)`. Default is `FALSE`.
#' @param background Optional non-target spectra (`Spectra`, `data.frame`, or
#'   MGF path) used only as negatives during learning and evaluation, so rules
#'   avoid matching compounds outside the library. Adds columns `bg_n`,
#'   `bg_fp`, `bg_fpr`, and `fdr_at_prevalence` (expected false discovery rate
#'   at prevalence `control$prevalence`) to full reports.
#' @param report `"basic"` (default) returns `skeleton`, `mcc`,
#'   `combined_ions`, `massql`. `"full"` adds the class size `n_pos`, the
#'   number of distinct structures `n_structures`, confusion counts over all
#'   scored spectra (`tp`, `fp`, `fn`, `tn`), `precision`, `recall`, and
#'   mode-specific columns.
#' @param validate Logical; if `TRUE` (implies `report = "full"`), adds
#'   out-of-sample and significance estimates: grouped stratified
#'   cross-validation (`cv_mcc`, `cv_mcc_sd`, `cv_precision`, `cv_recall`; the
#'   whole pipeline is refit on each training split, with spectra of the same
#'   structure kept in the same fold), a label-permutation null (`perm_p`, and
#'   Benjamini-Hochberg `perm_q` across classes; the whole selection is rerun
#'   per permutation), and bootstrap percentile intervals of the in-sample MCC
#'   of the selected rule (`mcc_ci_lo`, `mcc_ci_hi`; they do not account for
#'   selection). Default is `FALSE`.
#' @param control Named list of advanced settings: `cv_folds` (default `5`),
#'   `n_perm` (`99`), `n_boot` (`200`), `seed` (`1`), `prevalence` (`0.01`),
#'   `formula_ppm` (`10`), `formula_dalton` (`0.002`), `max_nodes` (`1e5`),
#'   `precursor_margin` (`0`, Da), and `cv_grouping` (`"structure"`, or
#'   `"spectrum"` for replicate-level folds, which are optimistic when a
#'   structure has several spectra).
#'
#' @return Invisibly returns a `data.frame` with columns `skeleton`, `mcc`,
#'   `combined_ions`, and `massql` (plus the columns described for `report`,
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
    verbose = verbose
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
  if (length(lib) == 0L) {
    return(write_query_table(format_report(NULL, p), export))
  }
  bg <- if (is.null(background)) {
    NULL
  } else {
    load_background_data(background, intensity_min = intensity_min)
  }
  fit <- fit_queries(lib, bg, p)
  fit$groups <- structure_groups(lib)
  validation <- if (validate && nrow(fit$rules) > 0L) {
    log_step(verbose, "Validating queries.")
    validate_rules(lib, bg, fit, p)
  } else {
    NULL
  }
  write_query_table(format_report(fit, p, validation), export)
}

#' @title Emit a progress message when verbose is TRUE
#' @keywords internal
#' @noRd
log_step <- function(verbose, ...) {
  if (isTRUE(verbose)) {
    message(...)
  }
}

#' @title Pure computational core for diagnostic ion query discovery
#' @description Discovers optimal fragment and neutral-loss conjunction queries
#'   from an already-filtered MS2 [Spectra::Spectra] object with non-empty
#'   `SKELETON` annotations. Performs zero file I/O, zero dataset loading, and
#'   zero global-state mutation.
#' @keywords internal
#' @noRd
discover_skeleton_queries <- function(
  mia_spectra,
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
  mrmr_redundancy_weight,
  on_stage = NULL
) {
  emit <- function(...) {
    if (!is.null(on_stage)) {
      on_stage(paste0(...))
    }
  }

  total_spectra <- length(mia_spectra)
  if (total_spectra == 0L) {
    return(empty_query_table())
  }

  cand_cols <- discover_mz_ions(
    mia_spectra,
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    intensity_min = intensity_min,
    n_spec_min = n_spec_min,
    zero_val = zero_val,
    on_stage = on_stage
  )

  if (length(cand_cols) == 0L) {
    return(empty_query_table())
  }
  qd <- prepare_query_data(mia_spectra, intensity_min = intensity_min)
  hits <- precompute_ion_hits(
    unique_ions = cand_cols,
    all_mz = qd$mz,
    precursor_mz = qd$precursor_mz,
    valid_prec_and_spec = is.finite(qd$precursor_mz) & (lengths(qd$mz) > 0L),
    dalton = dalton,
    ppm = ppm
  )
  merged_mat <- matrix(
    unlist(hits[cand_cols], use.names = FALSE),
    nrow = total_spectra,
    ncol = length(cand_cols),
    dimnames = list(mia_spectra$SKELETON, cand_cols)
  )

  emit("Selecting candidate ions per skeleton.")
  ions_list <- extract_candidate_ions(
    merged_mat = merged_mat,
    total_spectra = total_spectra,
    n_skel_min = n_skel_min,
    n_spec_min = n_spec_min,
    ions_max = ions_max,
    precision_min = precision_min,
    recall_min = recall_min,
    mcc_min = mcc_min,
    mrmr_redundancy_weight = mrmr_redundancy_weight
  )
  rm(merged_mat)

  if (length(ions_list) == 0L) {
    return(empty_query_table())
  }

  emit("Searching ion combinations.")
  candidates <- prune_combinations_bnb(
    ions_list = ions_list,
    skeleton = qd$skeleton,
    hits_lookup = hits,
    max_ions = ions_max,
    decimals = decimals
  )
  rm(ions_list, hits)

  summarize_best_queries(
    candidates = candidates,
    skeleton_counts = table(qd$skeleton),
    total_spectra = total_spectra,
    decimals = decimals,
    dalton = dalton,
    ppm = ppm,
    intensity_min = intensity_min
  )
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
  on_stage = NULL
) {
  emit <- function(...) {
    if (!is.null(on_stage)) {
      on_stage(paste0(...))
    }
  }
  emit(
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
  emit(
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
        msLevel = ms2_level,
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
      on_stage = if (isTRUE(p$verbose)) message else NULL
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
#' @param cv_folds Optional integer scalar (`>= 2`) enabling deterministic
#'   stratified k-fold cross-validation. When non-`NULL`, appends a `cv_mcc`
#'   column containing pooled out-of-fold MCC (rounded to `decimals`) evaluated
#'   against queries discovered independently on each training fold (classes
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
#'   and `validate` is `FALSE`. With `validate = TRUE` and `cv_group = NULL`,
#'   folds are grouped by structure (InChIKey connectivity block, else InChI
#'   main layers, else SMILES). Default is `NULL`.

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
#'   whole pipeline is refit on each training split, with folds assigned as
#'   for `cv_folds` and grouped as described for `cv_group`), a
#'   label-permutation null (`perm_p`, and Benjamini-Hochberg `perm_q` across
#'   classes; the whole selection is rerun per permutation), and bootstrap
#'   percentile intervals of the in-sample MCC of the selected rule
#'   (`mcc_ci_lo`, `mcc_ci_hi`; they do not account for selection). Default is
#'   `FALSE`.
#' @param control Named list of advanced settings: `cv_folds` (default `5`,
#'   used by `validate` when the `cv_folds` argument is `NULL`),
#'   `n_perm` (`99`), `n_boot` (`200`), `seed` (`1`), `prevalence` (`0.01`),
#'   `formula_ppm` (`10`), `formula_dalton` (`0.002`), `max_nodes` (`1e5`),
#'   `precursor_margin` (`0`, Da), and `cv_grouping` (`"structure"`, or
#'   `"spectrum"` for replicate-level folds, which are optimistic when a
#'   structure has several spectra).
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
  check_cv_settings(lib, cv_folds, cv_group, validate)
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
  cv_mcc <- NULL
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
    cv_mcc <- if (uses_default_rules(p)) {
      compute_cv_mcc(
        mia_spectra = lib,
        target_skeletons = fit$rules$skeleton,
        cv_folds = cv_folds,
        cv_group = cv_group,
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
        mrmr_redundancy_weight = mrmr_redundancy_weight
      )
    } else {
      cross_validate_rules(lib, bg, fit, p, cv_groups(lib, fit, p))$cv_mcc
    }
  }
  write_query_table(
    add_cv_column(format_report(fit, p, validation), p, cv_mcc),
    export
  )
}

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

  emit(
    "Preprocessing ",
    total_spectra,
    " MS2 spectra (relative intensity >= ",
    intensity_min,
    "%)."
  )
  mia_spectra_1 <- preprocess_spectra(
    mia_spectra,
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
  mia_spectra_w <- harmonize_mzs(mia_spectra_1, dalton = dalton, ppm = ppm)

  mia_spectra_nl <- mia_spectra_1 |>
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

  mia_spectra_w_nl <- harmonize_mzs(mia_spectra_nl, dalton = dalton, ppm = ppm)

  spectra_mat <- extract_feature_matrix(
    mia_spectra_w,
    suffix = "frag",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )
  spectra_nl_mat <- extract_feature_matrix(
    mia_spectra_w_nl,
    suffix = "nl",
    dalton = dalton,
    ppm = ppm,
    decimals = decimals,
    n_spec_min = n_spec_min
  )

  keep_f <- colSums(spectra_mat) > zero_val
  keep_nl <- colSums(spectra_nl_mat) > zero_val
  cand_cols <- unique(c(
    colnames(spectra_mat)[keep_f],
    colnames(spectra_nl_mat)[keep_nl]
  ))
  rm(spectra_mat, spectra_nl_mat)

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
#'   against queries discovered independently on each training fold. Default is
#'   `NULL` (no cross-validation).
#' @param cv_group Optional non-empty character string naming a metadata column
#'   in `spectra` (e.g., an InChIKey connectivity block or scaffold ID) whose
#'   identical non-`NA`, non-empty values are kept strictly within the same CV
#'   fold to prevent structural leakage. Ignored when `cv_folds` is `NULL`.
#'   Default is `NULL`.
#'
#' @return Invisibly returns a `data.frame` with columns `skeleton`, `mcc`,
#'   `combined_ions`, and `massql` (plus `cv_mcc` when `cv_folds` is
#'   non-`NULL`), and writes the TSV table to `export` when `export` is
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
  cv_group = NULL
) {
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

  mia_spectra <- load_input_spectra(spectra, verbose = verbose)
  mia_spectra <- Spectra::filterMsLevel(mia_spectra, ms2_level)
  skel_raw <- trimws(as.character(mia_spectra$SKELETON))
  valid_skel <- !is.na(skel_raw) & nzchar(skel_raw)
  if (!all(valid_skel)) {
    mia_spectra <- mia_spectra[valid_skel]
    skel_raw <- skel_raw[valid_skel]
  }

  if (!is.null(cv_folds) && !is.null(cv_group)) {
    if (!(cv_group %in% Spectra::spectraVariables(mia_spectra))) {
      abort_input(sprintf(
        "`cv_group` column '%s' not found in `spectra` metadata.",
        cv_group
      ))
    }
  }

  if (length(mia_spectra) == 0L) {
    empty_tbl <- empty_query_table()
    if (!is.null(cv_folds)) {
      empty_tbl$cv_mcc <- numeric(0)
    }
    return(write_query_table(empty_tbl, export))
  }
  if (!is.null(cv_folds) && length(mia_spectra) < as.integer(cv_folds)) {
    abort_input("`cv_folds` cannot exceed the number of MS2 spectra.")
  }
  mia_spectra$SKELETON <- skel_raw

  skel_norm <- normalize_skeleton_labels(skel_raw)
  if (length(unique(skel_norm)) < length(unique(skel_raw))) {
    warning(
      "Distinct `SKELETON` labels collide after '+' to '.' normalization.",
      call. = FALSE
    )
  }

  final_queries <- discover_skeleton_queries(
    mia_spectra = mia_spectra,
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
    on_stage = if (isTRUE(verbose)) message else NULL
  )

  if (!is.null(cv_folds)) {
    if (isTRUE(verbose)) {
      message(
        "Running ",
        as.integer(cv_folds),
        "-fold cross-validation",
        if (!is.null(cv_group)) paste0(" grouped by `", cv_group, "`") else "",
        "."
      )
    }
    final_queries$cv_mcc <- compute_cv_mcc(
      mia_spectra = mia_spectra,
      target_skeletons = final_queries$skeleton,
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
  }

  write_query_table(final_queries, export)
}

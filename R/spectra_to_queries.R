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
#'
#' @return Invisibly returns a `data.frame` with columns `skeleton`, `mcc`,
#'   `combined_ions`, and `massql`, and writes the TSV table to `export` when
#'   `export` is non-`NULL`.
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
  verbose = FALSE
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
    verbose = verbose
  )

  mia_spectra <- load_input_spectra(spectra, verbose = verbose)
  mia_spectra <- Spectra::filterMsLevel(mia_spectra, 2L)
  skel_raw <- trimws(as.character(mia_spectra$SKELETON))
  valid_skel <- !is.na(skel_raw) & nzchar(skel_raw)
  if (!all(valid_skel)) {
    mia_spectra <- mia_spectra[valid_skel]
    skel_raw <- skel_raw[valid_skel]
  }

  total_spectra <- length(mia_spectra)
  if (total_spectra == 0L) {
    return(write_query_table(empty_query_table(), export))
  }
  mia_spectra$SKELETON <- skel_raw

  skel_norm <- normalize_skeleton_labels(skel_raw)
  if (length(unique(skel_norm)) < length(unique(skel_raw))) {
    warning(
      "Distinct `SKELETON` labels collide after '+' to '.' normalization.",
      call. = FALSE
    )
  }

  log_step(
    verbose,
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

  log_step(
    verbose,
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
        msLevel = 2L,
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
    return(write_query_table(empty_query_table(), export))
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
    nrow = length(mia_spectra),
    ncol = length(cand_cols),
    dimnames = list(mia_spectra$SKELETON, cand_cols)
  )

  log_step(verbose, "Selecting candidate ions per skeleton.")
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
    return(write_query_table(empty_query_table(), export))
  }

  log_step(verbose, "Searching ion combinations.")
  candidates <- prune_combinations_bnb(
    ions_list = ions_list,
    skeleton = qd$skeleton,
    hits_lookup = hits,
    max_ions = ions_max,
    decimals = decimals
  )
  rm(ions_list, hits)

  skeleton_counts <- table(qd$skeleton)

  final_queries <- summarize_best_queries(
    candidates = candidates,
    skeleton_counts = skeleton_counts,
    total_spectra = total_spectra,
    decimals = decimals,
    dalton = dalton,
    ppm = ppm,
    intensity_min = intensity_min
  )

  write_query_table(final_queries, export)
}

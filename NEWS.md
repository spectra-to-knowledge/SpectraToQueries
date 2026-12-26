# SpectraToQueries (development version)

New options are opt-in. Default queries differ from 0.1.0 only through the
neutral-loss window described under "Breaking changes".

## Breaking changes

- Neutral losses honor `ppm` when `dalton > 0`: a loss `nl` is matched within
  `dalton + nl * ppm / 1e6`, like a fragment at that value, and `MS2NL`
  conditions carry that window rounded up to 1e-6 Da (previously `dalton`
  alone). With the default tolerances this changes the ion combination or MCC of
  13 of 21 raw and 11 of 17 grouped MIADB classes; the bundled reference tables
  are regenerated.
- `to_massql()` emits `MS2PROD=(a OR b)` / `MS2NL=(a OR b)` only when all
  alternatives share one tolerance (`ppm = 0`, or `dalton = 0`). Upstream
  `massql` applied the window of the largest m/z to every alternative; such
  rules are now separate queries joined by `query_sep`.
- `to_massql()` never emits `TOLERANCEMZ=0`, which matches nothing in upstream
  `massql` (open bounds): `dalton = 0, ppm = 0` gives `TOLERANCEMZ=0.000001`.
- Peaks with zero intensity no longer count as present when queries are scored,
  matching upstream `massql`.

## Fixes

- `spectra_char_var()` trims leading and trailing whitespace before matching
  missing-value placeholders.
- `precursor_ion_formula()` accepts trailing charges on `FORMULA` (such as
  `C20H18NO4+`), falls back to `INCHI` when `FORMULA` cannot be parsed, and
  handles multi-component salt `/q` multipliers (`k*±z`) and `/p` layers.
- `discover_formula_ions()` no longer fails on hydrogen-only ions and
  `window_formula_labels()` matches `match_fragment_hits()` and
  `match_nl_hits()` exactly (padded bounds, exact tolerance, and positive
  neutral-loss target m/z).
- `learn_rules(precursor_range = TRUE)` applies `n_spec_min` across the full
  library before per-class precursor-range masking, matching its documentation.
- `inchi_skeleton_key()` trims input and requires a non-empty `InChI=1[S]/` main
  layer; `safe_ratio()` returns `NA_real_` for `NA` denominators.

## Validation

- `cv_folds` adds `cv_mcc`, a pooled out-of-fold MCC. The whole pipeline is
  refit on each training split, folds are deterministic, and all spectra of one
  structure (sharing an InChIKey first block, InChI main layers or SMILES;
  placeholders such as `N/A` count as missing) or of one `cv_group` value stay
  in the same fold.
- `validate = TRUE` adds to that a label-permutation test across structure
  groups (`perm_p`, Benjamini-Hochberg `perm_q`) and group bootstrap intervals
  of the in-sample MCC (`mcc_ci_lo`, `mcc_ci_hi`), seeded by `control$seed`
  without touching the caller's random number stream. `perm_p` counts only
  permutations that give the class at least `n_skel_min` spectra, so classes
  made of a few replicated structures are compared with like classes.
- `report = "full"` adds `n_pos`, `n_structures`, confusion counts, `precision`,
  and `recall`, plus the columns of the enabled options.
- On raw MIADB, the default queries reach a mean in-sample MCC of 0.69 but a
  mean cross-validated MCC of about 0.20 (0.30 when replicate spectra of one
  structure are split across folds). See the vignette and
  `data/interim/validation.tsv`.

## New features

- `feature_mode = "formula"` annotates each peak with a subformula of its
  precursor ion (from `INCHI` or `FORMULA` plus `ADDUCT`, checked against
  `precursorMz`), drops unexplained peaks, and builds candidates from
  theoretical fragment and loss masses; reports gain `combined_formulas`, which
  lists every formula each condition matches, the queried one first.
- `background` adds non-target spectra as negatives during learning and
  evaluation. Reports gain `bg_n`, `bg_fp`, `bg_fpr` and, with cross-validation,
  `cv_bg_fpr` and `fdr_at_prevalence`: the false discovery rate expected at
  `control$prevalence` from held-out recall and the held-out background
  false-positive rate `(fp + 1) / (n + 1)`. Replicates of one background
  structure are held out together.
- `search = "exhaustive"` replaces mRMR preselection by Branch-and-Bound over
  all filtered candidates (`search_complete` flags runs stopped by
  `control$max_nodes`).
- `max_clauses` learns disjunctions of conjunctions (`A & B | C`).
- `precursor_range = TRUE` restricts each rule to the class precursor range,
  emitted as an `MS2PREC` condition; `to_massql()` gains `precursor_range`.
  Unknown precursors (missing or 0) do not widen the range.
- `class_col` selects the label column, and `control` groups advanced settings.
- `tools/massql_parity.py` checks that emitted queries reproduce internal hit
  counts with upstream `massql`. The grouped MIADB MGF now carries `PEPMASS`, so
  `massql` reads its precursors.

# SpectraToQueries 0.1.0

## New features

- `spectra_to_queries()` now exposes `cv_folds = NULL` and `cv_group = NULL` to
  report deterministic, zero-RNG stratified (and optionally grouped) pooled
  out-of-fold `cv_mcc`.
- `spectra_to_queries()` now exposes `mrmr_redundancy_weight = 0.3` to configure
  or disable (`0`) the negative-class `phi` correlation redundancy penalty
  during candidate selection, and `verbose = FALSE` to opt into progress
  messages.
- `to_massql()` now defaults to `query_sep = " ||| "` (the GNPS/MassQL batch
  query separator) when joining unfactorable disjunctive clauses, and supports
  `query_sep = NULL` to return a `list` of standalone MassQL query vectors.

## Breaking changes

- Neutral losses are evaluated with the window MassQL applies to the emitted
  `MS2NL` condition: `dalton`, or `nl * ppm / 1e6` when `dalton == 0`
  (previously `dalton + (precursor_mz - nl) * ppm / 1e6`). Reported MCC is now
  reproducible by the emitted query. On the bundled data, 15 of 21 raw and 13 of
  17 grouped skeletons change query or MCC.
- `to_massql()` now joins unfactorable disjunctive clauses with `" ||| "`
  instead of `" ; "`.

## Bug fixes

- Spectra without a `TITLE` are no longer dropped during preprocessing.
- `SKELETON` labels are trimmed of leading/trailing whitespace before grouping.
- `intensity_min` evaluation matches MassQL `INTENSITYPERCENT=`
  (`>= intensity_min`).
- Rounded candidate fragment and neutral-loss features `<= 0` are dropped before
  evaluation (avoiding `0_nl` / `0_frag` errors at `dalton = 0, ppm = 0` or
  `decimals = 0L`), and feature names avoid scientific notation.
- Non-finite `precursorMz` values and non-finite peak m/z or intensity entries
  no longer fail during preprocessing, normalization, harmonization, or matrix
  construction; spectra without a finite positive `precursorMz` still contribute
  fragment (`_frag`) candidates and matches.
- `to_massql()` raises `stq_input_error` on malformed or non-positive ion tokens
  instead of dropping them.
- `MS2PROD` `TOLERANCEMZ` values are rounded up to 1e-6 Da so the emitted window
  contains the window used to compute MCC (bundled reference queries: 20
  tolerances +1e-6 Da; MCC and ion combinations unchanged).
- `decimals`, `ions_max`, `n_skel_min`, and `n_spec_min` must be whole numbers.
- `preprocess_spectra()` scopes `TITLE` merging to `(SKELETON, TITLE)` and
  isolates blank/`NA` titles so distinct skeletons cannot merge silently.
- `compute_consensus_peaks()` replaces single-linkage chaining with a
  deterministic, permutation-invariant, bounded-diameter centroid clustering
  algorithm.
- `select_forward_mrmr_ions()` filters strictly improving conjunctions before
  selecting the best candidate so non-improving ions cannot shadow improving
  partners.
- `summarize_best_queries()` breaks exact ties in a deterministic order by fewer
  ions, higher unrounded MCC, higher precision, more fragments, and canonical
  ion order.
- `calc_mcc_vec()` guards against intermediate floating-point overflow.
- `preprocess_spectra()` now pads deisotoping with unreachable high-m/z
  sentinels to avoid non-deterministic trailing-peak deisotoping failures caused
  by an upstream `MsCoreUtils` boundary read.

## Performance

- Vectorized incremental mRMR scoring and `rowsum()` group counting in candidate
  selection.
- Indexed fragment and neutral-loss peak matching with `findInterval()` in
  `precompute_ion_hits()`.
- Vectorized Branch-and-Bound child expansion (`prune_skeleton_bnb()`) using
  logical matrices and active row indices, halving memory allocations.
- Eliminated redundant `Spectra::applyProcessing()` materialization and
  duplicate `Spectra::peaksData()` calls in `harmonize_mzs()` and
  `extract_feature_matrix()`.
- Sorted disjunctive normal form clauses once by ascending length in
  `drop_superset_clauses()` to skip impossible superset checks.
- Replaced `duplicated(..., MARGIN = 2L)` in `select_mrmr_ions()` with
  `dedup_binary_cols()` using `colSums()` bucketing and 32-row `packBits()`
  refinement.
- Replaced the double dense transpose in `refine_feature_mzs()` with sparse
  nonzero column collapsing (`collapse_feature_cols()`).
- Replaced eager `p x p` `compute_abs_phi()` in `select_mrmr_ions()` with
  incremental on-demand `phi` columns (`compute_abs_phi_to_cols()`) and skipped
  `phi` computation entirely when `mrmr_redundancy_weight == 0`.
- Precomputed peak weights in `refine_feature_mzs()` (with single-interval
  fast-path), avoided dense `cbind()` across fragment and neutral-loss feature
  matrices in `spectra_to_queries()`, and switched `select_mrmr_ions()` to
  integer column indexing without redundant `sub_mat` slicing.

## Documentation

- `?to_massql` documents the tolerance modifiers, upstream `massql` (2026.3.14)
  boundary behavior (`MS2PROD` and `MS2NL` strict open bounds, `TOLERANCEMZ=0`
  returning no matches, strictly positive intensity requirement when
  `INTENSITYPERCENT` is omitted), and `query_sep` / `" ||| "` batch query
  formatting.
- `?spectra_to_queries` states the MCC definition, discovery vs. evaluation
  normalization base, and the meaning of `dalton`, `ppm`, `zero_val`,
  `n_skel_min`, `mrmr_redundancy_weight`, and `verbose`.

# SpectraToQueries 0.0.0.9002

## Algorithms & MassQL Support

- Added `to_massql()` and a `massql` column in `spectra_to_queries()` output to
  translate diagnostic fragment (`_frag`) and neutral-loss (`_nl`) expressions
  into directly executable MassQL queries (`QUERY scaninfo(MS2DATA) WHERE ...`).
- Improved peak alignment and candidate query discovery:
  - Intensity-weighted consensus centroiding in `harmonize_mzs()` and
    `fix_binned_mzs()` within `dalton + mz * ppm / 1e6`.
  - Enforced physical neutral-loss bounds (`nl > 0` and `precursor_mz - nl > 0`)
    during preprocessing and query evaluation.
  - Replaced top-N single-ion ranking with greedy hitting-set pruning on
    100%-recall ions and forward conjunctive MCC selection penalized by
    negative-class correlation (mRMR).
  - Added Branch-and-Bound pruning of ion combinations using the zero-FP MCC
    upper bound, Boolean superset absorption in `combine_ions_minimal()`, and
    selection of the single most parsimonious query per skeleton.

## Bug Fixes & Compatibility

- Fixed `to_massql()` and `combine_ions_minimal()` Boolean precedence and MassQL
  qualifier handling: parenthesized multi-term `OR` groups, parsed disjunctive
  normal form clauses joined by `" ; "`, and emitted a single effective
  tolerance modifier (`:TOLERANCEMZ=` when `dalton > 0`, or `:TOLERANCEPPM=`
  when `dalton == 0` and `ppm > 0`).
- Enforced relative base-peak intensity filtering `[0, 100]` via `intensity_min`
  during `prepare_query_data()`.
- Replaced internal `@backend@` slot access with public `Spectra` methods so
  in-memory backends (`MsBackendMemory`, `MsBackendDataFrame`) work reliably,
  and added classed errors (`stq_input_error`, `stq_file_not_found_error`) plus
  lowercase `skeleton` metadata fallback.
- Fixed trailing-digit corruption on skeleton labels ending in digits by
  replacing `names(unlist(...))` with `rep(names(...), lengths(...))`, and
  warned if `+` to `.` normalization causes skeleton label collisions.
- Fixed `create_dir()` directory creation, duplicate m/z accumulation in
  `create_matrix()`, and non-finite intensity filtering in `fix_binned_mzs()`.
- Evaluated helper validations before calling S4 `Spectra` generics so classed
  conditions propagate directly without wrapping.

## Performance & Optimization

- Simplified the pipeline to single-pass candidate evaluation in
  `prune_combinations_bnb()` and `summarize_best_queries()` using precomputed
  ion hit vectors (`precompute_ion_hits()`).
- Removed dead helper code (`generate_combinations*()`, `contains_all_mz*()`,
  `perform_query()`, `perform_list_of_queries*()`, `merge_diagnostic_ions()`,
  `show_progress()`, and unused `inst/scripts/spectra_to_queries.R`), keeping
  internal helpers hidden with `@noRd`.
- Replaced nested linear scans in `harmonize_mzs()` with vectorized
  `findInterval()` lookup and avoided redundant `Spectra` processing passes.

## Dependencies

- Narrowed `Imports` to `MsBackendMgf`, `Spectra`, `stats`, and `utils`
  (removing `tidytable`, `fastmatch`, `stringi`, `BiocParallel`, `data.table`,
  `progress`, `purrr`, and `tibble`).

## Data, Documentation & Metadata

- Regenerated `data/mia_spectra_df.rda` (321 MS/MS spectra across 81 skeletons;
  24,255 peaks) and `data/mia_spectra_grouped_df.rda` (321 MS/MS spectra across
  53 grouped classes) with `basename()` applied to `dataOrigin` so no local
  paths are embedded.
- Regenerated `data/interim/queries.tsv` and `data/interim/queries-grouped.tsv`.
- Added executable `@examples` for `spectra_to_queries()` and updated vignette,
  `README`, `CONTRIBUTING.md`, `TESTING.md`, and `CITATION.cff`.
- Added verified EDAM ontology terms (`X-EDAM-Topic`, `X-EDAM-Operation`,
  `X-EDAM-Data`, `X-EDAM-Format`, `X-schema.org-keywords`, `biocViews`) to
  `DESCRIPTION`.

# SpectraToQueries 0.0.9001

- Updated minimal R version to `4.4.0` (and related Bioconductor dependencies)

# SpectraToQueries 0.0.9000

- Initial version.

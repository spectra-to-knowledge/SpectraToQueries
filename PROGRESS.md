# SpectraToQueries Progress Ledger

## 1. Goal and Roadmap

### Ultimate Goal

`SpectraToQueries` is an R package (`R >= 4.5.0`) for mass spectrometry and
natural-product cheminformatics researchers that translates annotated MS/MS
spectral libraries (`.mgf` files, `Spectra` objects, or portable `data.frame`
objects with `SKELETON` class metadata) into parsimonious diagnostic fragment
(`_frag`, m/z) and neutral-loss (`_nl`, Da) ion combinations per qualifying
chemical skeleton, ranked by Matthews Correlation Coefficient (MCC), and emits
executable MassQL queries (`QUERY scaninfo(MS2DATA) WHERE ...`).

### Intended Scientific Specification

- **Input**: MS2 scans (`msLevel == 2L`) with non-empty trimmed `SKELETON`
  metadata (lowercase `skeleton` accepted as fallback; `+` normalized to `.`
  with collision warning). Spectra without a finite positive `precursorMz`
  contribute fragments (`_frag`) and are excluded from neutral-loss (`_nl`)
  matching.
- **Peak preprocessing**: `Spectra::reduceSpectra()`, title-based merging via
  `Spectra::combineSpectra()` for non-NA duplicated `TITLE` values,
  `Spectra::deisotopeSpectra()`, precursor peak removal
  (`mz < precursorMz - (dalton + precursorMz * ppm / 1e6)`), base-peak
  normalization (`0..100`), and empty-spectrum filtering.
- **Consensus alignment & feature matrix**: Intensity-weighted union centroiding
  via `Spectra::combinePeaksData()` within `dalton + mz * ppm / 1e6` (weights
  `max(0, intensity) + 1`), rounded to `decimals`. Rounded features `<= 0` are
  non-physical and dropped before evaluation. Features present in `< n_spec_min`
  spectra or with summed normalized intensity `<= zero_val` are excluded.
- **Query evaluation & MassQL parity**:
  - Peak intensity filter in evaluation: relative intensity
    `100 * I / max(I) > min(intensity_min, 99)` when `intensity_min > 0`
    (matching MassQL `INTENSITYPERCENT`).
  - Fragment `f_frag`: peak `x` with `|x - f| <= dalton + f * ppm / 1e6` (Da,
    closed interval).
  - Neutral loss `n_nl` (Da): finite precursor m/z `p` with `p - n > 0` and peak
    `x` within `tol` of `p - n`, where `tol = dalton` if `dalton > 0`, else
    `n * ppm / 1e6` (matching MassQL `MS2NL`).
  - Emitted MassQL tolerance modifier: `:TOLERANCEMZ=`
    (`dalton + max(mz) * ppm / 1e6` rounded up to `1e-6` Da on `MS2PROD`,
    `dalton` on `MS2NL`) when `dalton > 0`; `:TOLERANCEPPM=ppm` when
    `dalton == 0 && ppm > 0`; `:TOLERANCEMZ=0` when `dalton == 0 && ppm == 0`.
- **Scoring & selection**: Per skeleton with `>= n_skel_min` MS2 spectra,
  candidates are filtered by `precision_min`, `recall_min`, `mcc_min`, pruned to
  `<= ions_max` via greedy hitting-set cover of 100%-recall ions plus forward
  conjunctive MCC with negative-class `phi` correlation penalty (`0.3`), then
  searched by exact Branch-and-Bound optimizing rounded MCC (`decimals`), then
  fewer ions, unrounded MCC, precision, and fragment count. MCC =
  `(TP*TN - FP*FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN))`, `0` when denominator
  is `0` (Matthews 1975; Chicco and Jurman 2020).

### Glossary

- **m/z**: Fragment mass-to-charge ratio (Th, treated numerically in Da units
  for tolerance windows).
- **Neutral loss (NL)**: Precursor-to-fragment mass difference
  (`precursorMz - fragment_mz`, Da, strictly positive).
- **Skeleton**: Chemical scaffold/class label (`SKELETON` metadata variable).
- **Ion token**: `<value>_frag` or `<value>_nl` with strictly positive finite
  numeric `<value>`.
- **Hit**: Binary indicator of whether an ion token matches at least one peak in
  a spectrum under the evaluation window and intensity rule.
- **Conjunction**: Logical `AND` (`&`) of canonicalized ion tokens (fragments
  before neutral losses, each sorted numerically ascending).
- **MassQL**: Mass Spectrometry Query Language
  (`QUERY scaninfo(MS2DATA) WHERE ...`; Damiani et al. 2025).

### Module and Dataflow Map

- **Public API** (`NAMESPACE`): `spectra_to_queries()`
  (`R/spectra_to_queries.R`), `to_massql()` (`R/to_massql.R`), datasets
  `mia_spectra_df` and `mia_spectra_grouped_df` (`R/data.R`).
- **I/O & Boundary**: `R/input_checks.R` (validation, `mz_tolerance`,
  `nl_tolerance`, label/token helpers), `R/spectra_io.R` (MGF/dataset/TSV I/O),
  `R/create_dir.R`, `R/spectra_df.R`.
- **Core Pipeline**: `R/spectra_to_queries.R` (`preprocess_spectra` ->
  `harmonize_mzs` -> `extract_feature_matrix` -> `prepare_query_data` ->
  `precompute_ion_hits` -> `extract_candidate_ions` -> `prune_combinations_bnb`
  -> `summarize_best_queries` -> `write_query_table`), supported by
  `R/normalize_peaks.R`, `R/harmonize_mzs.R`, `R/create_matrix.R`,
  `R/refine_feature_mzs.R`, `R/filter_matrix.R`, `R/query_hits.R`, `R/mcc.R`,
  `R/select_candidates.R`, `R/search_combinations.R`.

### Roadmap (DRAFT --- derived from repository goal and gap analysis)

  | Milestone | Scope                                                                     | Depends On | Status  |
  | ---       | ---                                                                       | ---        | ---     |
  | M1        | Boundary and scientific correctness (`G01`–`G04`)                         | —          | done    |
  | M2        | Branch coverage and documentation synchronization (`G05`–`G07`)           | M1         | done    |
  | M3        | Domain decisions (`OQ-A`–`OQ-E`) and live MassQL differential check       | M2         | blocked |
  | M4        | First tagged release `0.1.0` (`CITATION.cff`, `codemeta.json`, lifecycle) | M3         | blocked |

## 2. Gap Ledger

Baseline coverage ledger covers all 72 files enumerated via `git ls-files` at
`34fba77` (`R/`: 17 files, `tests/testthat/`: 4 files, `man/`: 5 `.Rd` + logo,
`data/`: 4 `.rda`/`.tsv` + 2 `.mgf`, `data-raw/`: 1, `.github/`: 11,
docs/config: 28).

  | ID   | Type              | Location                                                                         | Evidence                                                                                                                                                                                                    | Blocks | Status  | Commit               |
  | ---  | ---               | ---                                                                              | ---                                                                                                                                                                                                         | ---    | ---     | ---                  |
  | G01  | FINDING           | `R/spectra_to_queries.R:60-81`                                                   | `dalton = 0, ppm = 0` on `mia_spectra_df`, `decimals = 0L` with `< 0.5` Da NL, and `0.0` m/z peaks emit `0_nl`/`0_frag` and fail `parse_query_ions()`; `sprintf("%s_%s", ...)` can emit scientific notation | M1     | done    | `ccd64d2`            |
  | G02  | FINDING           | `R/spectra_to_queries.R:27-31`                                                   | `Spectra::filterPrecursorPeaks(..., mz = ">=")` turns peaks into `(NA, NA)` when `precursorMz` is `NA`/`Inf`/`NaN`, crashing `normalize_peaks()`                                                            | M1     | done    | `be64350`, `c36b446` |
  | G03  | FINDING           | `R/normalize_peaks.R:11-15`, `R/harmonize_mzs.R:54-71`                           | Non-finite peak intensity crashes `normalize_peaks()`; `NA` peak m/z crashes `harmonize_mzs()` subscript assignment                                                                                         | M1     | done    | `be64350`            |
  | G04  | FINDING           | `R/create_matrix.R:35,43-63`                                                     | Non-finite intensities produce `<NA>` columns in fast path and propagate `NA` into `filter_matrix()` / `colSums()`                                                                                          | M1     | done    | `be64350`            |
  | G05  | INCOMPLETE / SLOP | `R/mcc.R:19`, `R/query_hits.R`, `R/select_candidates.R`, `R/to_massql.R:223,245` | 10 reachable boundary branches uncovered (99.02% cov); `R/to_massql.R:244-246` unreachable after `parse_massql_dnf()`                                                                                       | M2     | done    | `c575999`            |
  | G06  | MISSING           | `TESTING.md`, `NEWS.md`, `R/spectra_to_queries.R`                                | `TESTING.md` omits `test-properties.R` and `helper-spectra.R`; `NEWS.md` omits `6919b47` and `G01`–`G04`; `?spectra_to_queries` omits non-positive drop and missing-`precursorMz` rules                     | M2     | done    | `c36b446`            |
  | G07  | MISSING           | `PROGRESS.md`, `.Rbuildignore`                                                   | Add single tracking ledger `PROGRESS.md` and exclude from build tarball in C-sorted `.Rbuildignore`                                                                                                         | M1–M2  | done    | `3998e76`            |
  | OQ-A | DEBT-OTHER        | `R/to_massql.R:256-266`                                                          | `" ; "` multi-query separator vs MassQL batch `\|\|\|` (`AUDIT.md` OQ3)                                                                                                                                     | M3     | blocked | —                    |
  | OQ-B | DEBT-OTHER        | `R/select_candidates.R:6`                                                        | Empirical `mrmr_redundancy_weight = 0.3` lacks derivation/sensitivity test (`AUDIT.md` OQ4)                                                                                                                 | M3     | blocked | —                    |
  | OQ-C | DEBT-OTHER        | `R/refine_feature_mzs.R:53`                                                      | `max(0, intensity) + 1` centroid weighting keeps zero-intensity peaks (`AUDIT.md` OQ5)                                                                                                                      | M3     | blocked | —                    |
  | OQ-D | DEBT-OTHER        | `R/spectra_to_queries.R:239-267,295`                                             | Discovery normalizes after precursor removal; evaluation normalizes to raw base peak (`AUDIT.md` OQ7)                                                                                                       | M3     | blocked | —                    |
  | OQ-E | DEBT-OTHER        | `R/query_hits.R:12-31`                                                           | `INTENSITYPERCENT` uses `> threshold`; pipeline keeps `>=` in discovery (`AUDIT.md` OQ2)                                                                                                                    | M3     | blocked | —                    |

## 3. Slice Log

  | Slice   | Goal                                                                     | Acceptance Criteria                                                                                   | Tests Added                                                                            | Docs Updated                                                                                  | Gates Passed                                                                                                                            | Commit(s) |
  | ---     | ---                                                                      | ---                                                                                                   | ---                                                                                    | ---                                                                                           | ---                                                                                                                                     | ---       |
  | Slice 0 | Initialize `PROGRESS.md` and `.Rbuildignore` (`G07`)                     | C-sorted `.Rbuildignore`, clean `panache` and `prek`                                                  | —                                                                                      | `PROGRESS.md`, `.Rbuildignore`                                                                | `panache`, `prek`                                                                                                                       | `3998e76` |
  | Slice 1 | Drop non-positive rounded features and avoid scientific notation (`G01`) | `dalton = 0, ppm = 0`, `decimals = 0L`, `0.0` m/z, and `0.0001` Da cases pass; golden MIADB unchanged | `test-functions.R` (`feature matrix drops <= 0 ions and scientific fmt`)               | `R/spectra_to_queries.R`, `NEWS.md`                                                           | `air`, `jarl`, `prek`, `testthat` (`functions`: 501, `properties`: 44)                                                                  | `ccd64d2` |
  | Slice 2 | Handle non-finite `precursorMz` and peak values (`G02`–`G04`)            | `NA`/`Inf`/`NaN` `precursorMz` and peak values pass without crashes; golden MIADB unchanged           | `test-functions.R` (`pipeline handles non-finite precursorMz and peak values`)         | `R/spectra_to_queries.R`, `NEWS.md`                                                           | `air`, `jarl`, `prek`, `testthat` (`584` pass)                                                                                          | `be64350` |
  | Slice 3 | Cover remaining boundary branches and drop dead DNF guard (`G05`)        | Dead guard removed; reachable branches covered (`covr` = 100.00%)                                     | `test-properties.R` (`boundary guards cover MCC, empty hits, mixed OR`)                | —                                                                                             | `air`, `jarl`, `prek`, `covr` (100.00%), `testthat` (`594` pass)                                                                        | `c575999` |
  | Slice 4 | Sync docs, changelog, roxygen, and final metrics (`G06`)                 | `roxygenise()`, `spelling`, `R CMD check`, all static/test/coverage gates green                       | —                                                                                      | `R/spectra_to_queries.R`, `man/spectra_to_queries.Rd`, `TESTING.md`, `NEWS.md`, `PROGRESS.md` | `air`, `jarl`, `tombi`, `panache`, `lintr`, `spelling`, `testthat` (`594` pass), `covr` (100.00%), `prek`, `R CMD check` (`Status: OK`) | `c36b446` |

## 4. Metrics Before -> After

Baseline recorded at `34fba77` and post-execution metrics recorded on `c36b446`
on Apple Silicon macOS (R 4.6.2, `Spectra` 1.22.2, `MsBackendMgf` 1.20.1,
`testthat` 3.3.2, `covr` 3.6.5).

  | Metric                                        | Before (`34fba77`)                             | After (`c36b446`)                                                   | Delta                            |
  | ---                                           | ---                                            | ---                                                                 | ---                              |
  | Line coverage (`covr`)                        | 99.02% (11 uncovered lines)                    | 100.00% (0 uncovered lines)                                         | +0.98 pp (-11 uncovered)         |
  | 5-line clone overlap (`R/`)                   | 3.74% (54 / 1,443 code lines; 0 logic clones)  | 4.33% (64 / 1,478 code lines; `air` arg wraps, 0 logic clones)      | +0.59 pp                         |
  | 5-line clone overlap (`tests/testthat/`)      | 7.57% (148 / 1,956 code lines; golden vectors) | 7.21% (158 / 2,192 code lines)                                      | -0.36 pp                         |
  | Cyclomatic complexity (`R/`, max / mean, n)   | 27 / 6.48 (n = 50)                             | 27 / 6.80 (n = 51)                                                  | +0 / +0.32 (+1 helper)           |
  | Runtime `Imports` / `Suggests`                | 4 / 4                                          | 4 / 4                                                               | 0                                |
  | `R CMD build` tarball size                    | 1,084,073 B (Status: OK)                       | 1,086,497 B (Status: OK)                                            | +2,424 B                         |
  | `testthat::test_local()`                      | 552 pass, 0 fail, 0 warn, 0 skip (29.8 s)      | 594 pass, 0 fail, 0 warn, 0 skip (120.4 s)                          | +42 assertions                   |
  | MIADB raw / grouped timing (`MulticoreParam`) | 11.98 s (21 rows) / 11.93 s (17 rows)          | 19.20 s (21 rows) / 13.72 s (17 rows)                               | load-dependent wall time         |

## 5. Behavior Changes

Baseline golden tables (`data/interim/queries.tsv`, 21 rows;
`data/interim/queries-grouped.tsv`, 17 rows) and subset golden expectations in
`tests/testthat/test-properties.R` are preserved unchanged.

Non-golden crash-to-valid transitions:

- `dalton = 0, ppm = 0` on `mia_spectra_df`, `decimals = 0L` with sub-0.5 Da
  neutral losses, and `0.0` m/z peaks drop non-positive rounded features instead
  of raising `stq_input_error` (`Malformed ion token(s): '0_nl'` / `'0_frag'`).
- Spectra with `NA`/`Inf`/`NaN` `precursorMz` or non-finite peak m/z or
  intensity values no longer error during preprocessing, normalization,
  harmonization, or matrix construction; non-finite `precursorMz` spectra still
  contribute `_frag` candidates and matches and are excluded from `_nl`.

## 6. API Changes and Migrations

None. Public exports (`spectra_to_queries()`, `to_massql()`) and datasets
(`mia_spectra_df`, `mia_spectra_grouped_df`) remain unchanged.

## 7. Open Questions

- **OQ-A (`" ; "` separator vs `|||`)**: Only reachable from user-supplied
  disjunctive expressions in `to_massql()`. Options: (1) keep `" ; "`, (2)
  switch to GNPS batch `|||`, (3) return a character list per query.
  Recommendation: switch to `|||` or return structured clauses once target
  MassQL runner convention is confirmed.
- **OQ-B (`mrmr_redundancy_weight = 0.3`)**: Empirical constant in
  `R/select_candidates.R`. Options: (1) keep `0.3` as published heuristic, (2)
  run sensitivity ablation on MIADB and reference libraries. Recommendation: run
  ablation before `0.1.0`.
- **OQ-C (`max(0, intensity) + 1` centroid weighting)**: In
  `R/refine_feature_mzs.R` (matching
  `Spectra::combinePeaksData(..., weighted = TRUE)`). Options: (1) keep `+ 1`, (2)
  switch to pure intensity weights. Recommendation: keep `+ 1` for parity with
  `Spectra::combinePeaksData()`.
- **OQ-D (Discovery vs evaluation normalization base)**: Candidate discovery
  normalizes after precursor peak removal; evaluation normalizes to raw base
  peak (matching MassQL `INTENSITYPERCENT`). Options: (1) keep current parity
  with MassQL, (2) normalize after precursor removal in both. Recommendation:
  keep current MassQL-matching rule.
- **OQ-E (`INTENSITYPERCENT` boundary `>` vs `>=`)**: Discovery filters
  `>= intensity_min`; evaluation filters `> min(intensity_min, 99)` to match
  MassQL. Options: (1) keep current, (2) align discovery to `>`. Recommendation:
  keep current and keep documented in `?spectra_to_queries`.
- **OQ-F (Intermittent fork run observation)**: One concurrent-load test run
  observed `338.1577_frag` instead of `338.1574_frag` on `test-functions.R:896`,
  unreproduced in 12+ subsequent serial, `MulticoreParam(6)`, `covr`, and
  `R CMD check` runs. Options: (1) monitor CI, (2) investigate `MulticoreParam`
  vs `SerialParam` in `Spectra::applyProcessing()`. Recommendation: monitor and
  keep deterministic single-session tests green.
- **OQ-G (Release `0.1.0` readiness)**: Package is at `0.0.0.9002` with
  experimental lifecycle badge. Options: (1) tag `0.1.0` after resolving
  `OQ-A`--`OQ-E`, (2) publish `0.1.0` with current semantics documented.
  Recommendation: maintainer decision on M3 items first.

## 8. Deliberately Not Done

- No changes to `NAMESPACE` exports or runtime `Imports` (`MsBackendMgf`,
  `Spectra`, `stats`, `utils`).
- No change to `" ; "` separator, `mrmr_redundancy_weight = 0.3`, `+ 1` centroid
  weighting, or discovery normalization base without maintainer decision
  (`OQ-A`--`OQ-E`).
- No automated download or scraping of the paywalled/CAPTCHA-gated method
  article (`doi:10.1186/s13321-025-01009-0`).
- No live Python `massql` differential test added (would add Python/MassQL
  dependency outside the R package scope).

## 9. Residual Risk and Debt

- **Upstream `Spectra` preprocessing**: `preprocess_spectra()` and
  `harmonize_mzs()` delegate reduction, deisotoping, and union centroiding to
  `Spectra` / `MetaboCoreUtils` / `BiocParallel`.
- **Unverified live MassQL engine parity**: Parity claims rely on reading MassQL
  source (`msql_engine_filters.py`) and unit tests, not live Python execution.
- **`prune_skeleton_bnb()` complexity (27)**: Retained as one nested loop to
  avoid per-node R function-call overhead inside the Branch-and-Bound search.

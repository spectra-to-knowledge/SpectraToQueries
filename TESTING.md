# Testing Guide for `SpectraToQueries`

This document describes the test structure, error-handling contracts, and
commands used to verify changes in `SpectraToQueries`.

## Test Suite Layout

Tests use `testthat` edition 3 and live under `tests/testthat/`:

- `tests/testthat/test-architecture.R`: Structural and compatibility checks
  covering namespace exports (`spectra_to_queries`, `to_massql`), MIADB subset
  characterization results, absence of internal `@backend@` slot access, public
  `.Rd` inventory in `man/`, clean `basename()` values in bundled `dataOrigin`
  columns, and `DESCRIPTION` `Collate`/`Imports`/`Suggests` synchronization.
- `tests/testthat/test-to_massql.R`: Canonical ion conjunctions, Boolean DNF
  distribution/absorption, `query_sep` / `" ||| "` formatting, tolerance
  modifiers, and MassQL grammar validity.
- `tests/testthat/test-preprocessing.R`: Directory creation, `normalize_peaks`,
  `spectra_to_df`, `create_matrix`, `filter_matrix`, `compute_consensus_peaks`,
  `harmonize_mzs`, `refine_feature_mzs`, `pad_deisotope_sentinels`,
  `filter_finite_mz`, and `preprocess_spectra`.
- `tests/testthat/test-scoring.R`: `parse_query_ions`, `prepare_query_data`,
  `precompute_ion_hits`, `calc_mcc_vec`, `compute_abs_phi_to_cols`,
  `dedup_binary_cols`, candidate selection (`mrmr_redundancy_weight`),
  Branch-and-Bound search, and query summary.
- `tests/testthat/test-pipeline.R`: End-to-end `spectra_to_queries()` execution,
  `discover_skeleton_queries`, `assign_grouped_folds`, cross-validation
  (`cv_folds`/`cv_group`), input validation, `MsBackendDataFrame` and MGF I/O,
  `NA` `TITLE` and `SKELETON` whitespace handling, and non-finite peak/precursor
  edge cases.
- `tests/testthat/test-properties.R`: Embedded MIADB golden-table checks, closed
  tolerance boundary tests, round-trip/idempotence/permutation/ monotonicity
  property tests, and parser/scoring error-path tests.
- `tests/testthat/test-formula.R`: Formula, InChI and adduct parsing, precursor
  ion formula checks, subformula annotation, and formula-mode candidate
  discovery.
- `tests/testthat/test-learn.R`: Exhaustive conjunction search against brute
  force, disjunctive (DNF) rule extension, precursor m/z ranges, rule
  evaluation, and `to_massql(precursor_range = )`.
- `tests/testthat/test-validation.R`: Structure grouping, fold assignment,
  group-level label permutation, planted-marker and random-label validation, RNG
  isolation, background negatives, full report columns, and validation of the
  extended arguments.
- `tests/testthat/helper-spectra.R`: Shared synthetic spectrum builders and
  bundled MIADB dataset loaders (`make_spectra_df()`, `load_miadb_df()`,
  `make_miadb_subset()`, `make_formula_df()`).

## Testing Conventions

1. **Assertion of Independently Expected Results**
   - Assert expected values, types, column names, and ordering explicitly with
     `testthat::expect_identical()` or
     `testthat::expect_equal(..., tolerance = ...)`.
   - Do not compute expected test values by calling the same function under
     test.

2. **Tolerance Boundary Checks**
   - Test numeric thresholds (`dalton`, `ppm`, `intensity_min`, `mcc_min`,
     `precision_min`, `recall_min`) at both sides of the boundary and at exact
     equality where applicable.
   - Prefer exact binary floating-point values (such as `0.25` and `0.5`) when
     testing floating-point boundaries around `dalton + mz * ppm / 1e6`.

3. **Classed Error Conditions**
   - Input validation errors are raised via the internal `abort_input()` helper
     in `R/input_checks.R` with condition class `"stq_input_error"`.
   - Missing input file paths in `load_input_spectra()` raise class
     `"stq_file_not_found_error"`.
   - Assert both condition class and message text:

   ```r
   testthat::expect_error(
     SpectraToQueries::to_massql("100_frag", dalton = -1),
     regexp = "`dalton` must be a single finite non-negative number",
     class = "stq_input_error"
   )
   ```

4. **Temporary Files and Cleanup**
   - Write temporary `.mgf` or `.tsv` files under `tempdir()` using `tempfile()`
     and clean them up with `on.exit(unlink(...), add = TRUE)`.

5. **Regression Tests Before Fixes**
   - Add a failing unit or boundary test reproducing the defect before applying
     a code change, then verify the fix makes the test pass without breaking
     characterization checks.

## Running Tests, Coverage, and Static Checks Locally

```bash
# Run the full testthat suite against the local source tree
Rscript --vanilla -e 'testthat::test_local(stop_on_failure = TRUE)'

# Compute line coverage (CI enforces 100%)
Rscript --vanilla -e '
cov <- covr::package_coverage(quiet = FALSE)
print(cov)
covr::zero_coverage(cov)
pct <- covr::percent_coverage(cov)
if (pct < 100) stop(sprintf("Coverage %.2f%% is below 100%%", pct))
'

# Lint and spell check (load workspace first so lintr resolves internal helpers)
Rscript --vanilla -e '
pkgload::load_all(".", quiet = TRUE)
lints <- lintr::lint_package()
print(lints)
if (length(lints) > 0L) stop("Lint errors found.")
sp <- spelling::spell_check_package()
print(sp)
if (nrow(sp) > 0L) stop("Spelling errors found.")
'

# Formatting, static analysis, and pre-commit hooks
air format --check .
jarl check .
tombi lint .
panache lint .
prek run --all-files

# Clean tarball build and R CMD check
R CMD build .
R CMD check --no-manual SpectraToQueries_*.tar.gz
```

## Optional MassQL Parity Check

`tools/massql_parity.py` runs every query of a full report through the upstream
Python `massql` engine on the library it was learned from, and checks that the
number of matched spectra equals `tp + fp`. It renumbers spectra (`SCANS=1..N`)
on a temporary copy of the MGF, because `massql` otherwise mixes file indices
with explicit `SCANS` values.

```bash
python3 -m venv .massql-venv
.massql-venv/bin/pip install massql
Rscript --vanilla -e '
SpectraToQueries::spectra_to_queries(export = "report.tsv", report = "full")
'
.massql-venv/bin/python tools/massql_parity.py \
  data/source/spectra/export_traitement_python_matchms-squelettes-tries.mgf \
  report.tsv
```

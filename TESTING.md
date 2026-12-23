# Testing Guide for `SpectraToQueries`

Tests use `testthat` edition 3 and live under `tests/testthat/`, one file per
area:

- `test-architecture.R`: exports, `man/` inventory, `DESCRIPTION` consistency,
  no internal `Spectra` slot access.
- `test-to_massql.R`: expression parsing and MassQL emission.
- `test-preprocessing.R`: peak normalization, harmonization, feature matrices.
- `test-scoring.R`: ion matching, MCC, candidate selection, combination search.
- `test-pipeline.R`: end-to-end runs, input validation, I/O, edge cases.
- `test-properties.R`: MIADB reference tables, tolerance boundaries, invariance
  properties.
- `test-formula.R`: formula, InChI and adduct parsing, subformula annotation.
- `test-learn.R`: exhaustive search, disjunctive rules, precursor ranges.
- `test-validation.R`: structure grouping, folds, permutation, bootstrap,
  background negatives.
- `helper-spectra.R`: synthetic spectrum builders and MIADB loaders.

## Conventions

- **Independent expectations.** Assert values, types, names and order with
  `expect_identical()` or `expect_equal(..., tolerance = )`. Never compute the
  expected value with the function under test.

- **Boundaries.** Test numeric thresholds (`dalton`, `ppm`, `intensity_min`,
  `mcc_min`, ...) on both sides and at equality, with binary-exact values such
  as `0.25` where floating point matters.

- **Classed errors.** Input errors have class `"stq_input_error"`, missing files
  `"stq_file_not_found_error"`. Assert the class and the message:

  ```r
  testthat::expect_error(
    SpectraToQueries::to_massql("100_frag", dalton = -1),
    regexp = "`dalton` must be a single finite non-negative number",
    class = "stq_input_error"
  )
  ```

- **Temporary files.** Write under `tempfile()` and remove with
  `on.exit(unlink(...), add = TRUE)`.

- **Test first.** Reproduce a defect with a failing test before fixing it.

- **Reference tables.** `data/interim/*.tsv` are compared with the output of the
  default arguments. When a change alters them on purpose, regenerate them and
  review the diff.

## Running

```bash
# Full suite; add filter = "to_massql" to run one file
Rscript --vanilla -e 'testthat::test_local(stop_on_failure = TRUE)'

# Line coverage (CI enforces 100%)
Rscript --vanilla -e '
cov <- covr::package_coverage()
print(covr::zero_coverage(cov))
stopifnot(covr::percent_coverage(cov) >= 100)
'
```

Formatting, linting and package checks are listed in
[CONTRIBUTING.md](CONTRIBUTING.md).

## MassQL parity check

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

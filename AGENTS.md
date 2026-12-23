# AGENTS.md

Instructions for coding agents working in `SpectraToQueries` (`R >= 4.5.0`).
Human guides are [CONTRIBUTING.md](CONTRIBUTING.md) and
[TESTING.md](TESTING.md); never reference `AGENTS.md` or `.agents/` from human
docs, `R/`, `man/`, or `vignettes/`.

## Verify (cheapest first)

1. `air format --check . && jarl check . && tombi lint .`
2. `Rscript --vanilla -e 'pkgload::load_all(".", quiet = TRUE); stopifnot(length(lintr::lint_package()) == 0L, nrow(spelling::spell_check_package()) == 0L)'`
3. `Rscript --vanilla -e 'testthat::test_local(stop_on_failure = TRUE)'`
   (`filter = "to_massql"` runs one file)
4. `prek run --all-files` (also formats and lints Markdown with `panache`)
5. Before finishing substantial work:
   - `Rscript --vanilla -e 'stopifnot(covr::percent_coverage(covr::package_coverage()) >= 100)'`
   - `R CMD build . && R CMD check --no-manual SpectraToQueries_*.tar.gz`

## Map

- `R/`: source, in the `Collate` order of `DESCRIPTION` (no forward references
  between files). Entry points: `spectra_to_queries()`, `to_massql()`.
- `tests/testthat/`: one file per area, builders in `helper-spectra.R`.
- `data/source/spectra/*.mgf` -> `data-raw/generate_spectra_data.R` ->
  `data/*.rda`.
- `data/interim/*.tsv`: checked-in reference outputs.
- `docs/decisions/`: why the method is the way it is. Read before changing
  matching, selection, or validation.
- `tools/massql_parity.py`: compares emitted queries with upstream `massql`.

## Rules

- `Imports` stays `MsBackendMgf`, `Spectra`, `stats`, `utils`.
- No `browser()`, `debug()`, `debugonce()`, or `print()` in `R/`.
- Follow [the invariants](.agents/architecture-invariants.md).
- Write the failing test first. Never weaken a test to pass a change.
- Never commit `.agent-work/`, tarballs, `.Rcheck/`, or scratch files. Do not
  push unless asked.
- Commits: semantic subject under 72 characters, no AI attribution trailers,
  agent-facing files (`AGENTS.md`, `.agents/`) separate from code and human
  docs.

## Recipes

- **Output changes on purpose**: regenerate the reference tables, read the diff,
  and update the numbers quoted in `README.qmd`, `NEWS.md`, the vignette, and
  `docs/decisions/`:

  ```bash
  Rscript --vanilla -e 'pkgload::load_all(".", quiet = TRUE)
  spectra_to_queries(export = "data/interim/queries.tsv")
  spectra_to_queries("grouped", export = "data/interim/queries-grouped.tsv")
  spectra_to_queries(export = "data/interim/validation.tsv", validate = TRUE)
  spectra_to_queries("grouped", export = "data/interim/validation-grouped.tsv", validate = TRUE)'
  ```

  Then run the parity check described in `TESTING.md`.

- **Roxygen or `R/` file changes**: update `Collate`, run
  `roxygen2::roxygenise()`, and keep internal helpers `@noRd`.

- **Bundled data**: `Rscript --vanilla data-raw/generate_spectra_data.R`.

- **`README.md`**: rendered from `README.qmd` (see `CONTRIBUTING.md`); keep both
  in step when editing by hand.

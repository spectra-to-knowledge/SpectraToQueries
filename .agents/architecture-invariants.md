# Architecture Invariants

Every invariant below is tested in `tests/testthat/`. Do not weaken tests to
pass a change.

## 1. Public Surface and Roxygen Hygiene

- `NAMESPACE` exports only `spectra_to_queries` and `to_massql`.
- `man/` must contain exactly 5 `.Rd` files: `SpectraToQueries-package.Rd`,
  `mia_spectra_df.Rd`, `mia_spectra_grouped_df.Rd`, `spectra_to_queries.Rd`,
  `to_massql.Rd`.
- Mark every non-exported helper `@keywords internal` and `@noRd`. Do not emit
  internal `.Rd` pages.

## 2. DESCRIPTION Sync

- `Collate` in `DESCRIPTION` must match the exact set of `*.R` files in `R/`
  (`test-architecture.R`).
- Every `pkg::fn` reference in `R/` must appear in `Imports`; every `pkg::fn`
  reference in `tests/testthat/` must appear in `Imports` or `Suggests`.
- Keep `.Rbuildignore` sorted in C locale (`prek` `file-contents-sorter` hook).

## 3. Spectra Backend Independence & S4 Error Propagation

- Never access `@backend@` S4 slots anywhere in `R/`. Use public `Spectra`
  getters/methods (`spectraData`, `peaksData`, `precursorMz`, `msLevel`,
  `filterMsLevel`, `filterEmptySpectra`, `addProcessing`, `applyProcessing`,
  `neutralLoss`, `PrecursorMzParam`).
- Always evaluate input/file checks (raising `stq_input_error` or
  `stq_file_not_found_error`) into a variable **before** passing the `Spectra`
  object to an S4 generic such as `Spectra::filterMsLevel()`, because S4 generic
  dispatch wraps conditions thrown from lazy argument evaluation into
  `simpleError`.
- Keep `MsBackendDataFrame` and `MsBackendMemory` tests passing alongside `.mgf`
  inputs.
- Always check `"COL" %in% Spectra::spectraVariables(x)` before accessing
  optional metadata columns with `x$COL` (such as `TITLE`, `PRECURSOR_MZ`, or
  `skeleton`), because `Spectra` `$` throws an error on missing variables
  instead of returning `NULL`.
- `preprocess_spectra()` must drop non-finite `mz` (`NA`/`NaN`/`±Inf`) and sort
  unsorted `mz` via `filter_finite_mz()` before `Spectra::reduceSpectra()` /
  `Spectra::deisotopeSpectra()`, because both upstream methods crash on
  non-finite or unsorted `mz` even though `Spectra::Spectra()` accepts them.
- `preprocess_spectra()` must coerce `TITLE` with `as.character()`, scope
  merging to `(SKELETON, TITLE)`, and namespace real (`"T:"`) vs blank/`NA`
  (`"NA:<idx>"`) grouping keys before `Spectra::combineSpectra()` so distinct
  skeletons cannot merge silently and factor `TITLE` columns do not lose
  `NA`-titled spectra.
- `compute_consensus_peaks()` must stay deterministic, permutation-invariant,
  and bounded-diameter (aggregating exact duplicate m/z values before sweeping
  and keeping every member within `dalton + centroid * ppm / 1e6` of its
  centroid).
- `fit_queries()` is the pure computational core (zero file I/O, zero dataset
  loading, zero global state mutation), reusing `discover_candidates()`,
  `precompute_ion_hits()`, and `learn_rules()`.
- `R/` follows a strictly acyclic 6-layer DAG matching the topological `Collate`
  order in `DESCRIPTION`: zero cross-file cycles and zero forward edges.
- `summarize_best_queries()` and `extend_rule_dnf()` break ties
  deterministically by rounded MCC, fewer ions, higher unrounded MCC, higher
  precision, more fragments, and canonical ion order.
- `assign_grouped_folds()` and `cross_validate_rules()` use zero RNG and keep
  identical non-empty `cv_group` values strictly within one fold.
- `create_dir()` must verify directory creation
  (`dir.create(..., showWarnings = FALSE)`
  - `dir.exists()`) and fail via `abort_input()` instead of emitting a false
    creation message.

## 4. Label Handling and Intensity Filtering

- Flatten named character lists with `rep(names(x), lengths(x))`, never
  `names(unlist(x))` (which corrupts skeleton names ending in digits by
  appending occurrence suffixes).
- Normalize `+` to `.` in `SKELETON` labels only with an explicit collision
  warning (`Distinct SKELETON labels collide after '+' to '.' normalization`).
- `intensity_min` is validated in `[0, 100]` and enforced as `>= intensity_min`
  relative to each raw spectrum's base peak (`0..100`) during
  `prepare_query_data()`, matching MassQL `INTENSITYPERCENT=`. Peaks without
  positive intensity are never matched.
- Filter to `msLevel == 2L` and non-empty `SKELETON` metadata before computing
  `total_spectra` or MCC denominators. Accept lowercase `skeleton` as fallback
  in `load_input_spectra()`.

## 5. Boolean Precedence and MassQL Semantics (`to_massql`)

- Match `_frag` and `_nl` suffixes strictly at token end (`endsWith()`), never
  by unanchored substring search. Malformed or non-positive tokens raise
  `stq_input_error` in `parse_query_ions()`; never drop them silently.
- Parse expressions in `to_massql()` using `parse_massql_dnf()` (explicit env
  cursor state, no `<<-` superassignment), distribute to DNF, apply superset
  absorption, and join independent OR clauses with `query_sep` (default
  `" ||| "`, or return a list of standalone vectors when `query_sep = NULL`).
- Upstream MassQL ignores `TOLERANCEMZ` whenever `TOLERANCEPPM` is present on
  the same condition. Therefore emit a single effective tolerance modifier per
  condition:
  - When `dalton == 0 && ppm > 0`: `:TOLERANCEPPM=ppm`.
  - Otherwise: `:TOLERANCEMZ=` `dalton + mz * ppm / 1e6` rounded up to 1e-6 Da,
    for `MS2PROD` and `MS2NL` alike (the emitted window must contain the
    evaluation window). Never emit less than 1e-6 Da (MassQL bounds are open, so
    `TOLERANCEMZ=0` matches nothing) and never omit the modifier (MassQL
    defaults to 0.1 Da).
  - Factor clauses into `MS2PROD=(a OR b)` / `MS2NL=(a OR b)` only when all
    alternatives take the same modifier; MassQL applies one `TOLERANCEMZ` to the
    whole group.
- `precompute_ion_hits()` must evaluate each ion with the window of the
  condition `to_massql()` emits for it, so reported MCC is reproducible by the
  query: fragments and neutral losses both use `mz_tolerance()` on their own
  value.
- Format numeric literals via `fmt_num()` (`scientific = FALSE`, `trim = TRUE`,
  `digits = 15L`) so values like `1e-04` never enter MassQL queries.

## 6. Dataset Provenance Hygiene

- `spectra_to_df()` in `R/spectra_io.R` must strip directory prefixes from
  non-`NA` `dataOrigin` values with `basename()`.
- Bundled `mia_spectra_df` and `mia_spectra_grouped_df` must never contain `/`
  or `\` in `dataOrigin` (`test-architecture.R`).

## 7. Validation and Opt-In Extensions

- Default arguments of `spectra_to_queries()` must reproduce
  `data/interim/queries.tsv` and `queries-grouped.tsv` byte for byte. Every
  extension (`cv_folds`, `cv_group`, `feature_mode`, `search`, `max_clauses`,
  `precursor_range`, `background`, `report`, `validate`, `class_col`, `control`)
  is opt-in.
- Keep the stages separable: label-free discovery (`discover_candidates()`),
  scoring (`precompute_ion_hits()`), and learning (`learn_rules()`). Permutation
  reuses hit vectors because discovery never reads labels; never make discovery
  label-dependent.
- There is one cross-validation fold scheme: `assign_grouped_folds()`
  (deterministic, no RNG). `cv_folds` / `cv_group` drive it; `validate = TRUE`
  reuses it. Both group by `structure_groups()` when `cv_group` is `NULL`
  (unless `control$cv_grouping = "spectrum"`). Never add a second fold assigner.
- Cross-validation refits discovery, scoring, and learning on each training
  split with `cv_train_n_skel_min()` and must never split a group across folds.
  `cross_validate_rules()` is the single shared CV engine. Permutations shuffle
  labels across all structure groups (majority ties broken alphabetically), and
  bootstrap draws with zero or all positives record `NA` and are omitted from
  quantiles.
- Permutation and bootstrap randomness runs inside
  `with_seed(control$seed, ...)`, which restores the caller's `.Random.seed`.
- Background spectra carry the reserved label `background_label()`. They are
  negatives only: excluded from candidate discovery and from learned classes.
  Library labels equal to it raise `stq_input_error`. `fdr_at_prevalence` must
  come from held-out recall and the held-out background rate
  `(fp + 1) / (n + 1)` computed in `cross_validate_rules()` (`NA` without
  cross-validation), never from in-sample counts.
- Rules evaluated by `rule_hits()` (clauses OR-ed, ions AND-ed, optional
  precursor range) must match the emitted MassQL. Precursor ranges are rounded
  outward to 1e-4 Da and emitted as `MS2PREC=<center>:TOLERANCEMZ=<half-width>`
  with the half-width widened by 1e-6 Da, since MassQL bounds are open (never
  `MS2PREC=X AND X=range()`, which `massql` widens by 0.1 Da).
- Formula mode accepts a precursor ion formula only when its theoretical m/z
  matches `precursorMz` within `control$formula_ppm` + `control$formula_dalton`.
- Advanced settings go in `control` (validated by `stq_control()`), not new
  top-level arguments.

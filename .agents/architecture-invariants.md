# Architecture Invariants

Tested in `tests/testthat/` unless noted. The reasons are in `docs/decisions/`.

## Package surface

- `NAMESPACE` exports only `spectra_to_queries` and `to_massql`; `man/` holds
  their pages, the two dataset pages, and the package page. Internal helpers are
  `@keywords internal` and `@noRd`.
- `Collate` lists exactly the files in `R/`, with no forward references. Every
  `pkg::fn` used in `R/` is in `Imports`; in tests, in `Imports` or `Suggests`.
- New settings go in `control` (validated by `stq_control()`), not new top-level
  arguments. Every option beyond the defaults is opt-in.
- Default arguments reproduce `data/interim/queries.tsv` and
  `queries-grouped.tsv`.

## Spectra handling

- Use public `Spectra` methods only, never `@backend@` slots, so every backend
  works.
- Check `"COL" %in% Spectra::spectraVariables(x)` before `x$COL`: `$` errors on
  missing variables.
- Run input checks before passing an object to an S4 generic: conditions raised
  during lazy argument evaluation lose their class (`stq_input_error`,
  `stq_file_not_found_error`).
- `preprocess_spectra()` drops non-finite m/z and sorts peaks before
  `reduceSpectra()` / `deisotopeSpectra()`, and merges replicates only within
  one `(SKELETON, TITLE)`.
- `compute_consensus_peaks()` is deterministic, permutation-invariant, and keeps
  every peak within `dalton + centroid * ppm / 1e6` of its centroid.
- Flatten named lists with `rep(names(x), lengths(x))`, never
  `names(unlist(x))`, which appends digits to labels.
- `dataOrigin` in bundled data is a bare file name.

## Scoring equals the emitted MassQL

A reported MCC must be reproducible by running the emitted query in upstream
`massql`. Any change to matching changes `to_massql()` too, and the reverse.

- Fragments and neutral losses match within `dalton + value * ppm / 1e6`
  (`mz_tolerance()`); a loss needs `precursor_mz - nl > 0`.
- One tolerance qualifier per condition: `TOLERANCEPPM` when `dalton == 0` and
  `ppm > 0`, otherwise `TOLERANCEMZ` rounded up to 1e-6 Da and never below it.
  `massql` ignores `TOLERANCEMZ` next to `TOLERANCEPPM`, defaults to 0.1 Da
  without a qualifier, and uses open bounds.
- `(a OR b)` groups only when all alternatives take the same qualifier.
- Precursor ranges are `MS2PREC=<center>:TOLERANCEMZ=<half-width + 1e-6>`, never
  `X=range()`, which `massql` widens by 0.1 Da.
- Intensity: peaks need positive intensity and relative intensity
  `>= intensity_min` against the raw base peak (`INTENSITYPERCENT=`).
- Ion tokens end in `_frag` or `_nl`; malformed or non-positive tokens raise
  `stq_input_error`. Numbers are printed with `fmt_num()` (no scientific
  notation).
- Ties between rules break by rounded MCC, fewer ions, unrounded MCC, precision,
  more fragments, then canonical ion order.

## Validation

- Discovery never reads labels; permutation relies on that to reuse hit vectors.
- One fold scheme, `assign_grouped_folds()`: deterministic, no random numbers,
  never splits a group. Groups are `cv_group`, else `structure_groups()`, unless
  `control$cv_grouping = "spectrum"`.
- `cross_validate_rules()` is the only cross-validation engine and refits
  discovery, scoring, and learning on each training split.
- Permutation and bootstrap run inside `with_seed()`, which restores the
  caller's `.Random.seed`.
- Background spectra are negatives only, never candidates or classes.
  `fdr_at_prevalence` comes from held-out recall and the held-out background
  rate `(fp + 1) / (n + 1)`, never from in-sample counts.
- Formula mode accepts a precursor formula only when its theoretical m/z matches
  `precursorMz` within `control$formula_ppm` + `control$formula_dalton`.

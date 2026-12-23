# ADR 0001: MassQL Tolerance and Intensity Parity

## Context

`SpectraToQueries` scores candidate ion conjunctions with Matthews Correlation
Coefficient (MCC) on an input MS2 library and emits MassQL queries via
`to_massql()`. Historically, three mismatches prevented MCC values from matching
queries run in upstream `massql`:

1. `MS2NL` used fragment-derived `(precursor_mz - nl) * ppm / 1e6` rather than
   `massql`'s loss-based `nl * ppm / 1e6` when `dalton == 0`.
2. Emitting both `TOLERANCEMZ` and `TOLERANCEPPM` caused `massql` to ignore
   `TOLERANCEMZ`, and omitting both triggered `massql`'s `0.1` Da default.
3. Multi-clause disjunctions were joined with `" ; "` instead of GNPS/MassQL
   `" ||| "`, and `prepare_query_data()` filtered `> min(intensity_min, 99)`
   while `massql` evaluates `INTENSITYPERCENT=` as closed `>= intensity_min`
   without a `99%` cap.

## Decision

- **Single tolerance modifier per MassQL condition**
  (`format_massql_tolerance()` in `R/to_massql.R`), identical for `MS2PROD` and
  `MS2NL`: `:TOLERANCEPPM=ppm` when `dalton == 0 && ppm > 0`, otherwise
  `:TOLERANCEMZ=` with `mz_tolerance(mz, dalton, ppm)` rounded up to `1e-6` Da.
  The value is at least `1e-6` Da, also when `dalton` and `ppm` are both zero,
  because `massql` bounds are open and `TOLERANCEMZ=0` matches nothing.
- **Matching internal neutral-loss evaluation** (`match_nl_hits()` in
  `R/query_hits.R`): a loss `nl` is matched within `dalton + nl * ppm / 1e6`,
  the same window as a fragment at that value, so `ppm` is honored whether or
  not `dalton` is zero.
- **`OR` groups share one tolerance** (`try_factor_single_or_clause()`):
  `massql` applies one `TOLERANCEMZ` to every alternative of `MS2PROD=(a OR b)`,
  so clauses are factored into an `OR` group only when their alternatives take
  the same modifier (`ppm == 0`, or `dalton == 0`). Otherwise each clause is
  emitted as its own query with its own windows.
- **Closed `INTENSITYPERCENT=` parity** (`prepare_query_data()` in
  `R/query_hits.R`): keep peaks with `100 * (int_v / max_int) >= intensity_min`
  when `intensity_min > 0`.
- **Configurable batch separator** (`to_massql()`): default
  `query_sep = " ||| "` and return a `list` of standalone query vectors when
  `query_sep = NULL`.
- **Positive intensities only** (`prepare_query_data()`): peaks with zero
  intensity are not matched, as in `massql`.
- **Documented upstream difference**: open vs. closed m/z bounds (`>` / `<` in
  `massql` 2026.3.14 vs. `<=` here), which the `1e-6` Da ceiling on
  `TOLERANCEMZ` absorbs, remains documented in `?to_massql`.

## Consequences

- Reported MCC agrees with the emitted MassQL windows and `INTENSITYPERCENT=`
  threshold across `MS2PROD` and `MS2NL`.
- `query_sep = NULL` avoids string splitting for programmatic callers.

## Alternatives Rejected

- Evaluating `MS2NL` with `dalton` alone when `dalton > 0`: reproducible by the
  emitted query, but it silently dropped the `ppm` argument for neutral losses,
  giving them a narrower window than fragments of the same m/z.

- One `OR` group with the window of its largest m/z: the smaller alternatives
  were matched by `massql` with a wider window than the one used to compute MCC.

- Keeping `(precursor_mz - nl) * ppm / 1e6` for `MS2NL`: broke reproducibility
  of reported MCC under emitted `MS2NL` queries.

- Emitting `INTENSITYPERCENT>` in `to_massql()`: `massql` rejects or differs on
  qualifier syntax across versions; `INTENSITYPERCENT=` is canonical.

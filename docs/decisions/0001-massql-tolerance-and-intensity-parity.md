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
  (`format_massql_tolerance()` in `R/to_massql.R`): emit `:TOLERANCEMZ=` when
  `dalton > 0` (`dalton` on `MS2NL`;
  `max(1e-6, ceiling(mz_tolerance(max(mz), dalton, ppm) * 1e6) / 1e6)` on
  `MS2PROD`), `:TOLERANCEPPM=ppm` when `dalton == 0 && ppm > 0`, and
  `:TOLERANCEMZ=0` when both are zero.
- **Matching internal neutral-loss evaluation** (`nl_tolerance()` in
  `R/input_checks.R`): evaluate `MS2NL` with `dalton` when `dalton > 0`, else
  `nl * ppm / 1e6`.
- **Closed `INTENSITYPERCENT=` parity** (`prepare_query_data()` in
  `R/query_hits.R`): keep peaks with `100 * (int_v / max_int) >= intensity_min`
  when `intensity_min > 0`.
- **Configurable batch separator** (`to_massql()`): default
  `query_sep = " ||| "` and return a `list` of standalone query vectors when
  `query_sep = NULL`.
- **Positive intensities only** (`prepare_query_data()`): peaks with zero
  intensity are not matched, as in `massql`.
- **Documented upstream differences**: open vs. closed m/z bounds (`>` / `<` in
  `massql` 2026.3.14 vs. `<=` here) and the `1e-6` Da ceiling and `OR`-group
  max-m/z window on `MS2PROD` remain documented in `?to_massql`.

## Consequences

- Reported MCC agrees with the emitted MassQL windows and `INTENSITYPERCENT=`
  threshold across `MS2PROD` and `MS2NL`.
- `query_sep = NULL` avoids string splitting for programmatic callers.

## Alternatives Rejected

- Keeping `(precursor_mz - nl) * ppm / 1e6` for `MS2NL`: broke reproducibility
  of reported MCC under emitted `MS2NL` queries.
- Emitting `INTENSITYPERCENT>` in `to_massql()`: `massql` rejects or differs on
  qualifier syntax across versions; `INTENSITYPERCENT=` is canonical.

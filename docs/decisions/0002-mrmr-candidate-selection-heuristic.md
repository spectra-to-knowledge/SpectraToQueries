# ADR 0002: Candidate Selection and Centroid Weighting

## Context

Exhaustive search over all combinations of every detected fragment and neutral
loss per skeleton is intractable. `spectra_to_queries()` uses three pipeline
heuristics and a consensus peak weighting rule:

1. Redundancy penalty `mrmr_redundancy_weight` (default `0.3`) in forward mRMR
   selection (`select_forward_mrmr_ions()` in `R/select_candidates.R`).
2. Incremental conjunction-gain rule `bk <- which.max(mccs_k)` with
   `mccs_k[bk] > active_mccs[bk]`.
3. Consensus m/z centroid weighting `max(0, intensity) + 1` in
   `refine_feature_mzs()` (`R/refine_feature_mzs.R`).
4. Discovery intensity normalization after precursor removal vs. raw base-peak
   normalization in `prepare_query_data()`.

## Decision

- **Expose `mrmr_redundancy_weight = 0.3` as a validated parameter**
  (`spectra_to_queries()`): weights in `[0.1, 0.3]` yield parsimonious MIADB
  queries while `0` disables redundancy penalization.
- **Retain `which.max(mccs_k)` + `mccs_k[bk] > active_mccs[bk]`**: keeps the
  `0.1.0` MIADB query set intact while updating `update_conj_cache()` via
  incremental column indexing.
- **Match `Spectra::combinePeaksData(..., weighted = TRUE)` weights**:
  `compute_consensus_peaks()` calls `Spectra::combinePeaksData(weighted = TRUE)`
  which uses `w + 1` weights; `refine_feature_mzs()` clamps negative intensities
  at `0` (`max(0, intensity) + 1`) so weights remain `>= 1`.
- **Preserve discovery-after-precursor-removal normalization**: removing
  precursor peaks cannot increase a spectrum's base peak, so non-precursor peaks
  retained during evaluation (`prepare_query_data()`) form a subset of discovery
  peaks (`preprocess_spectra()`).

## Consequences

- `0.1.0` MIADB raw and grouped reference tables remain unchanged.
- Discovery never misses a candidate ion that passes evaluation `intensity_min`.

## Alternatives Rejected

- Switching `select_forward_mrmr_ions()` to `max_{k: mccs_k > active_mcc[k]}`:
  changed 4 raw and 3 grouped MIADB skeletons (dropping `Corynanthean` MCC from
  `0.3872` to `0.3288`) without theoretical superiority for a greedy heuristic.
- Pure `intensity` weights (without `+ 1`) in `refine_feature_mzs()`: would
  diverge from `Spectra::combinePeaksData(..., weighted = TRUE)` used in
  `harmonize_mzs()` and alter reported m/z centroids.

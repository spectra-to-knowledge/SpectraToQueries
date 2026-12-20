# ADR 0002: Candidate Selection and Centroid Weighting

## Context

Exhaustive search over all combinations of every detected fragment and neutral
loss per skeleton is intractable. `spectra_to_queries()` uses three pipeline
heuristics and a consensus peak weighting rule:

1. Redundancy penalty `mrmr_redundancy_weight` (default `0.3`) in forward mRMR
   selection (`select_forward_mrmr_ions()` in `R/select_candidates.R`).
2. Incremental conjunction-gain rule selecting the highest MCC strictly above
   each candidate's currently active conjunction MCC (`mccs_k > active_mccs`).
3. Consensus m/z centroid weighting `max(0, intensity) + 1` in
   `compute_consensus_peaks()` (`R/preprocess_spectra.R`) and
   `refine_feature_mzs()` (`R/feature_matrix.R`).
4. Discovery intensity normalization after precursor removal vs. raw base-peak
   normalization in `prepare_query_data()`.

## Decision

- **Expose `mrmr_redundancy_weight = 0.3` as a validated parameter**
  (`spectra_to_queries()`): weights in `[0.1, 0.3]` yield parsimonious MIADB
  queries while `0` disables redundancy penalization.
- **Filter strictly improving conjunctions before ranking**:
  `select_forward_mrmr_ions()` selects the best candidate among those where
  `mccs_k > active_mccs` so a non-improving higher-MCC ion cannot shadow a
  genuinely improving ion, updating `update_conj_cache()` incrementally.
- **Use a bounded-diameter consensus clusterer with `max(0, intensity) + 1`
  weights**: `compute_consensus_peaks()` aggregates exact duplicate m/z values
  first (permutation-invariant) and keeps every peak in a cluster within
  `dalton + centroid * ppm / 1e6` of its cluster centroid, replacing
  single-linkage chaining from `Spectra::combinePeaksData()`.
  `refine_feature_mzs()` uses the same `max(0, intensity) + 1` weights
  (`consensus_weight_offset`).
- **Preserve discovery-after-precursor-removal normalization**: removing
  precursor peaks cannot increase a spectrum's base peak, so non-precursor peaks
  retained during evaluation (`prepare_query_data()`) form a subset of discovery
  peaks (`preprocess_spectra()`).

## Consequences

- `Corynanthean` reports MCC `0.3288` on the checked-in MIADB reference table
  (`data/interim/queries.tsv`) under strict improvement filtering.
- Consensus centroids are deterministic, permutation-invariant, and immune to
  single-linkage m/z drift.
- Discovery never misses a candidate ion that passes evaluation `intensity_min`.

## Alternatives Rejected

- Retaining `which.max(mccs_k)` prior to checking
  `mccs_k[bk] > active_mccs[bk]`: allowed an already-saturated ion to mask a
  genuinely improving partner in the greedy forward step.
- Single-linkage `Spectra::combinePeaksData(..., weighted = TRUE)`: could chain
  closely spaced peaks beyond the declared tolerance radius and depended on
  input peak ordering.
- Pure `intensity` weights (without `+ 1`): would discard zero-intensity peaks
  and diverge from `consensus_weight_offset`.

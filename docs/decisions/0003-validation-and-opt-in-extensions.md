# ADR 0003: Validation and Opt-In Scientific Extensions

## Context

Up to 0.1.0, `spectra_to_queries()` reported one MCC per class: the best of a
large search (about 1,450 candidate ions on MIADB), scored on the same spectra
used to choose it. Only the other library classes served as negatives. MIADB has
321 spectra from 274 structures (distinct InChI formula, connectivity and
hydrogen layers, the grouping `structure_groups()` uses; 271 by formula and
connectivity alone). Only 21 classes have at least 5 spectra, and three of those
rest on three structures. No out-of-sample estimate, null model, or
false-positive estimate on non-target compounds was available.

## Decision

- **Staged pipeline.** `spectra_to_queries()` is split into stages:
  - label-free discovery: `discover_mz_ions()` or `discover_formula_ions()`;
  - scoring: `precompute_ion_hits()`;
  - learning: `learn_rules()`.

  Validation can therefore refit or rerun each stage. Default arguments run the
  0.1.0 method; the bundled reference tables differ from 0.1.0 only through the
  neutral-loss window of ADR 0001.

- **Cross-validation by structure** (`cross_validate_rules()`):
  - It builds on the `cv_folds` / `cv_group` API: folds come from the
    deterministic `assign_grouped_folds()`, and `validate = TRUE` uses
    `cv_folds` when given (else `control$cv_folds`).
  - Without `cv_group`, spectra that share an InChIKey first block, the InChI
    formula, connectivity and hydrogen layers (stereo ignored), or a SMILES form
    one group, also when linked through a third spectrum, for `cv_folds` and
    `validate = TRUE` alike. Placeholders such as `N/A` count as missing.
  - Discovery, scoring and learning are refit on each training split. The
    threshold `n_skel_min` is scaled by `(k - 1) / k` (at least 2) so classes
    near the threshold still learn a rule. Both `cv_folds` and `validate = TRUE`
    share `cross_validate_rules()`, so both paths return identical `cv_mcc`
    values and support all rule options.
  - Background structures are dealt to folds round-robin, so replicates of one
    background compound are held out together. Cross-validation uses no random
    numbers.
  - `control$cv_grouping = "spectrum"` gives the optimistic replicate-level
    estimate for comparison. It changes the folds only: permutation and
    bootstrap still resample structures.

- **Permutation null** (`permutation_test_rules()`):
  - Labels are permuted across all structure groups without restricting to
    equal-size groups (majority-label ties within a group are broken
    alphabetically), keeping replicates of one structure together.
  - The full selection is rerun on the label-free hit vectors.
  - Discovery is not repeated, because it does not use labels.
  - Only classes with at least `n_skel_min` spectra are reported, so the null of
    a class uses only the permutations that also give it `n_skel_min` spectra
    (`n_eligible`). Counting the others as MCC 0 gave false-positive rates of
    29% to 72% at `perm_p <= 0.05` for the three raw MIADB classes made of three
    structures with replicates.
  - `perm_p = (1 + #(null >= observed)) / (n_eligible + 1)`, then
    Benjamini-Hochberg across classes. Classes with few eligible permutations
    cannot reach a small `perm_p` unless `control$n_perm` is raised.

- **Bootstrap intervals** resample structure groups for the selected rule only.
  Draws with zero or all positives record `NA` and are omitted from percentile
  quantiles. They describe sampling noise of the in-sample MCC and do not
  account for selection; the documentation says so.

- **Random number isolation.** Permutation and bootstrap run under
  `with_seed()`, which restores the caller's `.Random.seed` (or its absence).

- **Extensions are opt-in:** `feature_mode`, `search`, `max_clauses`,
  `precursor_range`, `background`, `report`, `validate`, `class_col`, `control`.
  Advanced numeric settings live in one validated `control` list instead of more
  top-level arguments.

- **Formula annotation** reads the structure formula from `FORMULA` or the InChI
  main layer (with `/q` and `/p`), applies the adduct, and requires the
  theoretical precursor m/z to match `precursorMz` within
  `formula_ppm + formula_dalton`. Spectra that fail this check contribute no
  candidates. On MIADB, 317 of 321 spectra pass, with a median precursor error
  of 1.5 ppm. Conditions match within `dalton` and `ppm`, wider than the
  annotation window by default, so `combined_formulas` lists every formula
  assigned to a library peak a condition matches, the queried one first.

- **Precursor range** is emitted as `MS2PREC=<center>:TOLERANCEMZ=<half-width>`,
  with range bounds rounded outward to 1e-4 Da and the half-width widened by
  1e-6 Da, because `massql` bounds are open. Unknown precursors (missing or 0)
  do not contribute to the range. The variable form
  `MS2PREC=X AND X=range(min=, max=)` is not used: upstream `massql` matches
  every in-range precursor value with its default 0.1 Da tolerance, so
  precursors up to 0.1 Da outside the range also match.

- **MassQL parity.** `tools/massql_parity.py` runs the emitted queries with
  upstream `massql` and compares hit counts with `tp + fp` (21 of 21 for the
  default raw MIADB queries and 17 of 17 for the grouped ones).

- **Expected FDR from held-out data.** With `background`, `fdr_at_prevalence`
  combines the pooled out-of-fold recall with the out-of-fold background
  false-positive rate, estimated as `(fp + 1) / (n + 1)` like `perm_p`, so a
  rule with no background hit does not report an FDR of zero. It is `NA` when no
  cross-validation runs. `bg_fpr` remains the in-sample ratio.

## Consequences

- Validated reports show the in-sample MCC is optimistic. On raw MIADB, mean MCC
  is 0.69 in-sample, 0.30 with spectrum-level CV, and about 0.20 with
  structure-level CV.
- Richer options raise in-sample MCC but not cross-validated MCC. Exhaustive
  search with at most 3 ions reaches a mean in-sample MCC of 0.716, above mRMR
  plus Branch-and-Bound with up to 10 ions (0.695), yet its cross-validated MCC
  is lower (0.182 vs 0.198). Exhaustive search is also expensive in validation
  because every permutation reruns it.

## Alternatives Rejected or Deferred

- **Exported `validate_queries()` / `stq_control()`:** the public API is limited
  to two exports, so validation is reached through arguments.
- **Compiled bitset kernel (Rcpp):** would add a runtime dependency. At library
  sizes of 10^2 to 10^4 spectra, logical `colSums()` is not the bottleneck.
- **SMILES parsing for formulas:** needs a cheminformatics dependency. InChI and
  `FORMULA` cover the bundled data and most public libraries.
- **Peak-pair delta (`X`, `X+delta`) and k-of-n rules:** MassQL offers a single
  variable `X`, which precursor ranges already use. k-of-n needs a combinatorial
  DNF expansion. Both are deferred.
- **Per-spectrum permutation:** it breaks replicate structure and overstates
  significance when a class consists of a few structures measured several times.

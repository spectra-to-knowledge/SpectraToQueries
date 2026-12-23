<!-- README.md is generated from README.qmd. Please edit that file -->

# SpectraToQueries <img src='https://raw.githubusercontent.com/spectra-to-knowledge/SpectraToQueries/main/man/figures/logo.svg' align="right" height="139" />

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/spectra-to-knowledge/SpectraToQueries/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/spectra-to-knowledge/SpectraToQueries/actions/workflows/R-CMD-check.yaml)
[![r-universe
badge](https://spectra-to-knowledge.r-universe.dev/SpectraToQueries/badges/version?&color=blue&style=classic)](https://spectra-to-knowledge.r-universe.dev/SpectraToQueries)
[![Codecov test
coverage](https://codecov.io/gh/spectra-to-knowledge/SpectraToQueries/graph/badge.svg)](https://app.codecov.io/gh/spectra-to-knowledge/SpectraToQueries)
<!-- badges: end -->

`SpectraToQueries` discovers diagnostic MS/MS fragment (`_frag`) and
neutral-loss (`_nl`) ion combinations from annotated tandem mass spectrometry
libraries and translates them into
[MassQL](https://mwang87.github.io/MassQueryLanguage_Documentation/) queries.
Candidate queries for each chemical class are ranked by Matthews Correlation
Coefficient (MCC), selecting the smallest ion combination tied at the highest
score.

## Requirements

- **R (\>= 4.5.0)** with `MsBackendMgf` and `Spectra`.
- **MS2 spectra with class metadata**: an `.mgf` file, a `Spectra` object, or a
  compatible `data.frame` containing MS2 scans, `precursorMz` values, and a
  class column (`SKELETON` by default, configurable via `class_col`; lowercase
  `skeleton` is accepted as a fallback). Skeleton classes with fewer than
  `n_skel_min` MS2 spectra are skipped.
- Optional metadata for validation and formula annotation: `INCHIKEY`, `INCHI`,
  or `SMILES` (used for structure-level cross-validation grouping when
  `cv_group` is `NULL`), plus `FORMULA`/`INCHI` and `ADDUCT` for
  `feature_mode = "formula"`.

## Installation

`SpectraToQueries` is distributed via r-universe:

```r
install.packages(
  "SpectraToQueries",
  repos = c(
    "https://spectra-to-knowledge.r-universe.dev",
    "https://cran.r-universe.dev",
    "https://bioc.r-universe.dev"
  )
)
```

## Usage

Run on the bundled raw Monoterpene Indole Alkaloids Database (`mia_spectra_df`):

```r
SpectraToQueries::spectra_to_queries(export = NULL)
```

Run on the bundled grouped skeleton dataset (`mia_spectra_grouped_df`):

```r
SpectraToQueries::spectra_to_queries(spectra = "grouped", export = NULL)
```

Generate queries from your own `.mgf` library and save the TSV output:

```r
SpectraToQueries::spectra_to_queries(
  spectra = "path/to/library.mgf",
  export = "results/queries.tsv"
)
```

Pass `export = NULL` to return the `data.frame` without writing a file to disk.
For small libraries (\< 1,000 spectra), calling
`BiocParallel::register(BiocParallel::SerialParam())` beforehand avoids parallel
fork overhead.

### Parameters

```r
SpectraToQueries::spectra_to_queries(
  spectra = NULL,
  export = "data/interim/queries.tsv",
  dalton = 0.01,
  decimals = 4L,
  intensity_min = 0.0,
  ions_max = 10L,
  n_skel_min = 5L,
  n_spec_min = 3L,
  ppm = 30.0,
  mcc_min = 0.0,
  precision_min = 0.0,
  recall_min = 0.0,
  zero_val = 0.0,
  mrmr_redundancy_weight = 0.3,
  verbose = FALSE,
  cv_folds = NULL,
  cv_group = NULL,
  class_col = "SKELETON",
  feature_mode = c("mz", "formula"),
  search = c("mrmr", "exhaustive"),
  max_clauses = 1L,
  precursor_range = FALSE,
  background = NULL,
  report = c("basic", "full"),
  validate = FALSE,
  control = list()
)
```

### Output, MassQL translation, and known behavior

`spectra_to_queries()` returns (and optionally exports as TSV) one row per
qualifying skeleton class:

- `skeleton`: chemical class identifier.
- `mcc`: Matthews Correlation Coefficient on the input MS2 library.
- `cv_mcc`: optional pooled out-of-fold MCC when `cv_folds` is supplied
  (deterministic, stratified, and grouped by `cv_group`, or by structure when
  `cv_group` is `NULL`).
- `combined_ions`: conjunction (`&`) of fragments (`_frag`, m/z) and neutral
  losses (`_nl`, Da).
- `massql`: executable
  [MassQL](https://mwang87.github.io/MassQueryLanguage_Documentation/) query
  (`QUERY scaninfo(MS2DATA) WHERE ...`).

With `report = "full"` (or `validate = TRUE`), the output adds `n_pos`,
`n_structures`, `tp`, `fp`, `fn`, `tn`, `precision`, and `recall`, plus
option-specific columns: `combined_formulas` (`feature_mode = "formula"`),
`prec_lo` / `prec_hi` (`precursor_range = TRUE`), `bg_n` / `bg_fp` / `bg_fpr` /
`cv_bg_fpr` / `fdr_at_prevalence` (`background` supplied), `search_complete`
(`search = "exhaustive"`), and validation metrics `cv_mcc`, `cv_mcc_sd`,
`cv_precision`, `cv_recall`, `perm_p`, `perm_q`, `mcc_ci_lo`, and `mcc_ci_hi`
(`validate = TRUE`).

Ion expressions, including disjunctions, can be converted directly with
`to_massql()`:

```r
SpectraToQueries::to_massql(
  "108.0804_frag & (241.095_nl | 144.0807_frag)",
  dalton = 0.01,
  ppm = 30.0
)
```

Notes on query semantics:

- Queries encode peak presence after base-peak normalization (`0` to `100`) and
  `intensity_min` filtering; intensity ratios between peaks are not encoded.
- Tolerance modifiers, and the boundary cases where the emitted MassQL differs
  from the matching used to compute `mcc`, are documented in `?to_massql`.
- `+` characters in `SKELETON` labels are replaced with `.` for internal
  grouping (a warning is emitted if distinct labels collide).

### Validating queries

The reported `mcc` is an in-sample value: the best of many candidate
combinations, scored on the library that selected it. Pass `validate = TRUE` to
add grouped cross-validation (`cv_mcc`, with spectra of one structure kept in
the same fold), a label-permutation test (`perm_p`, `perm_q`), and bootstrap
intervals. `cv_folds` alone adds only `cv_mcc`, from the same folds:

```r
SpectraToQueries::spectra_to_queries(export = NULL, validate = TRUE)
```

On the raw MIADB library, the default queries average an in-sample MCC of 0.69
but a cross-validated MCC of 0.20 (`data/interim/validation.tsv`).

Opt-in options:

- `feature_mode = "formula"`: subformula-annotated features.
- `background`: non-target negatives, with a cross-validated expected false
  discovery rate.
- `precursor_range = TRUE`: precursor m/z window.
- `max_clauses`: disjunctive rules.
- `search = "exhaustive"`: no heuristic candidate preselection.

Default arguments reproduce `data/interim/queries.tsv`.

### Example data

The package ships two MIADB datasets as portable `data.frame` objects (with `mz`
and `intensity` list columns):

- `mia_spectra_df`: 321 MS/MS spectra across 81 skeletons (24,255 peaks total).
- `mia_spectra_grouped_df`: 321 MS/MS spectra across 53 grouped skeleton
  classes.

```r
utils::data(mia_spectra_df, package = "SpectraToQueries")
utils::data(mia_spectra_grouped_df, package = "SpectraToQueries")
```

## Contributing

Bug reports, tests, and pull requests are welcome. See
[CONTRIBUTING.md](CONTRIBUTING.md) for local setup and check commands, and
[TESTING.md](TESTING.md) for testing conventions and error-handling contracts.

## Main Citation

Translating community-wide spectral library into actionable chemical knowledge:
a proof of concept with monoterpene indole alkaloids:
<https://doi.org/10.1186/s13321-025-01009-0>

## Additional software credits

  | Package          | Version | Citation                                                                 |
  | :---             | :---    | :---                                                                     |
  | base             | 4.6.2   | R Core Team (2026)                                                       |
  | BiocManager      | 1.30.27 | Morgan and Ramos (2025)                                                  |
  | BiocVersion      | 3.23.1  | Morgan (2025)                                                            |
  | grateful         | 0.3.1   | Rodriguez-Sanchez and Jackson (2025)                                     |
  | MsBackendMgf     | 1.20.1  | Gatto et al. (2026)                                                      |
  | Spectra          | 1.22.2  | Rainer et al. (2022)                                                     |
  | SpectraToQueries | 0.1.0   | <span class="nocase">Szwarc et al.</span> (2025); Rutz and Szwarc (2026) |

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-MsBackendMgf" class="csl-entry">

Gatto, Laurent, Johannes Rainer, and Sebastian Gibb. 2026.
*MsBackendMgf: Mass Spectrometry Data Backend for Mascot Generic Format
(Mgf) Files*. <https://github.com/RforMassSpectrometry/MsBackendMgf>.

</div>

<div id="ref-BiocVersion" class="csl-entry">

Morgan, Martin. 2025. *BiocVersion: Set the Appropriate Version of
Bioconductor Packages*.

</div>

<div id="ref-BiocManager" class="csl-entry">

Morgan, Martin, and Marcel Ramos. 2025. *BiocManager: Access the
Bioconductor Project Package Repository*.
<https://doi.org/10.32614/CRAN.package.BiocManager>.

</div>

<div id="ref-base" class="csl-entry">

R Core Team. 2026. *R: A Language and Environment for Statistical
Computing*. R Foundation for Statistical Computing.
<https://doi.org/10.32614/R.manuals>.

</div>

<div id="ref-Spectra" class="csl-entry">

Rainer, Johannes, Andrea Vicini, Liesa Salzer, et al. 2022. “A Modular
and Expandable Ecosystem for Metabolomics Data Annotation in r.”
*Metabolites* 12: 173. <https://doi.org/10.3390/metabo12020173>.

</div>

<div id="ref-grateful" class="csl-entry">

Rodriguez-Sanchez, Francisco, and Connor P. Jackson. 2025.
*<span class="nocase">grateful</span>: Facilitate Citation of R
Packages*. <https://pakillo.github.io/grateful/>.

</div>

<div id="ref-SpectraToQueries2026" class="csl-entry">

Rutz, Adriano, and Sarah Szwarc. 2026. *SpectraToQueries: Spectra to
Queries*.

</div>

<div id="ref-SpectraToQueries2025" class="csl-entry">

<span class="nocase">Szwarc, Sarah, Adriano Rutz, Kyungha Lee, et
al.</span> 2025. “Translating Community-Wide Spectral Library into
Actionable Chemical Knowledge: A Proof of Concept with Monoterpene
Indole Alkaloids.” *J. Cheminform.* 17.
<https://doi.org/10.1186/s13321-025-01009-0>.

</div>

</div>

# Construct Cross-Fitting and Cross-Validation Sample Splits

Constructs outer cross-fitting fold indices and optional inner
cross-validation fold indices, respecting cluster identifiers and
optional treatment stratification.

## Usage

``` r
get_sample_splits(
  cluster_variable,
  sample_folds = 10,
  cv_folds = NULL,
  D = NULL,
  stratify = FALSE,
  subsamples = NULL,
  subsamples_byD = NULL,
  cv_subsamples = NULL,
  cv_subsamples_byD = NULL
)
```

## Arguments

- cluster_variable:

  A vector of cluster indices.

- sample_folds:

  Number of cross-fitting folds.

- cv_folds:

  Number of folds used for cross-validation in ensemble construction.

- D:

  Optional treatment vector for stratified or per-arm splits.

- stratify:

  Logical; if `TRUE`, stratifies folds across levels of `D` (requires
  `D` to be constant within clusters). Default `FALSE`.

- subsamples:

  Optional pre-specified list of outer fold index vectors.

- subsamples_byD:

  Optional pre-specified per-arm outer fold lists.

- cv_subsamples:

  Optional pre-specified inner CV fold lists.

- cv_subsamples_byD:

  Optional pre-specified per-arm inner CV fold lists.

## Value

A list with components `subsamples`, `subsamples_byD`, `cv_subsamples`,
`cv_subsamples_byD`, and `aux_indx`.

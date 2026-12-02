# Predictions using Short-Stacking

Predictions using short-stacking.

## Usage

``` r
shortstacking(
  y,
  X,
  learners,
  sample_folds = 2,
  ensemble_type = "average",
  custom_ensemble_weights = NULL,
  cluster_variable = seq_len(NROW(y)),
  subsamples = NULL,
  silent = FALSE,
  auxiliary_X = NULL,
  parallel = NULL,
  loss = stack_loss_mse()
)
```

## Arguments

- y:

  Outcome vector of length \\n\\ (or an \\n\\-row numeric matrix for
  vector-valued losses).

- X:

  A (sparse) matrix of predictive variables with \\n\\ rows.

- learners:

  A single learner list with elements `what` and optional `args`, or a
  list of learner lists, each containing:

  `what`

  :   The base learner function. The function must be such that it
      predicts a named input `y` using a named input `X`.

  `args`

  :   Optional arguments to be passed to `what`.

  `assign_X`

  :   An optional vector of column indices corresponding to variables in
      `X` that are passed to the base learner.

  Omission of the `args` element results in default arguments being used
  in `what`. Omission of `assign_X` results in inclusion of all
  predictive variables in `X`.

- sample_folds:

  Number of cross-fitting folds.

- ensemble_type:

  Ensemble method to combine base learners into final estimate of the
  conditional expectation functions. Possible values are:

  `"nnls"`

  :   Non-negative least squares.

  `"nnls1"`

  :   Non-negative least squares with the constraint that all weights
      sum to one.

  `"singlebest"`

  :   Select base learner with minimum mean squared prediction error
      (MSPE, or evaluation loss).

  `"ols"`

  :   Ordinary least squares.

  `"average"`

  :   Simple average over base learners.

  Multiple ensemble types may be passed as a vector of strings.

- custom_ensemble_weights:

  A numerical matrix with user-specified ensemble weights. Each column
  corresponds to a custom ensemble specification, each row corresponds
  to a base learner in `learners` (in chronological order). Optional
  column names are used to name the estimation results corresponding to
  the custom ensemble specification.

- cluster_variable:

  A vector of cluster indices.

- subsamples:

  List of vectors with sample indices for cross-fitting.

- silent:

  Boolean to silence estimation updates.

- auxiliary_X:

  An optional list of matrices of length `sample_folds`, each containing
  additional observations to calculate predictions for.

- parallel:

  An optional named list with parallel processing options. When `NULL`
  (the default), computation is sequential. Supported fields:

  `cores`

  :   Number of cores to use.

  `export`

  :   Character vector of object names to export to parallel workers
      (for custom learners that reference global objects).

  `packages`

  :   Character vector of additional package names to load on workers
      (for custom learners that use packages not imported by `ddml`).

- loss:

  A
  [`stack_loss`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  object specifying the stacking loss. Default is
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md).

## Value

`shortstacking` returns a list containing the following components:

- `cf_fitted`:

  A matrix (or 3D array) of out-of-sample predictions, one column/slice
  per ensemble type (in chronological order).

- `weights`:

  A matrix providing the weight assigned to each base learner (in
  chronological order) by the ensemble procedures.

- `mspe`:

  A numeric vector of out-of-sample mean losses (mean squared prediction
  errors under default `loss`) for each base learner and ensemble.

- `r2`:

  A numeric vector of out-of-sample \\R^2\\ values for each base learner
  and ensemble (see
  [`crossval`](https://thomaswiemann.com/ddml/dev/reference/crossval.md)
  for the definition; `NA` when `loss` takes negative values).

- `auxiliary_fitted`:

  When `auxiliary_X` is not `NULL`, a list of matrices with additional
  predictions.

- `cf_fitted_bylearner`:

  A matrix (or 3D array) of out-of-sample predictions, one column/slice
  per base learner (in chronological order).

- `cf_loss_bylearner`:

  A matrix of per-observation out-of-sample losses, each column
  corresponding to a base learner.

- `cf_resid_bylearner`:

  A matrix of per-learner out-of-sample residuals
  (`y - cf_fitted_bylearner`), or `NULL` when predictions are
  vector-valued (\\d \> 1\\).

- `auxiliary_fitted_bylearner`:

  When `auxiliary_X` is not `NULL`, a list of matrices with additional
  predictions for each learner.

## Details

Given data \\\\(y_i, X_i)\\\_{i=1}^{n}\\, a \\K\\-fold partition
\\\\I_k\\\_{k=1}^{K}\\ (`sample_folds`) with training complements
\\I_k^c = \\1, \ldots, n\\ \setminus I_k\\, and \\M\\ base learners
(`length(learners)`), each learner \\j \in \\1, \ldots, M\\\\ is fitted
once per training set \\I_k^c\\ to form pooled out-of-fold predictions
\\\hat{f}\_{j,-k(i)}(X_i)\\, where \\k(i)\\ denotes the fold containing
\\i\\. Unlike
[`crosspred`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
which runs inner cross-validation inside every \\I_k^c\\,
`shortstacking` solves a single pooled weight problem minimizing
\\n^{-1}\sum\_{i=1}^{n} L(y_i, \sum\_{j=1}^{M} w_j
\hat{f}\_{j,-k(i)}(X_i))\\ under `loss` \\L\\ and `ensemble_type` (see
[`ensemble_weights`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md)),
and forms \\\hat\eta\_{-k(i)}(X_i) = \sum\_{j=1}^{M} \hat{w}\_j
\hat{f}\_{j,-k(i)}(X_i)\\.

## References

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). "Model averaging
and double machine learning." Journal of Applied Econometrics, 40(3):
249-269.

Wolpert D H (1992). "Stacked generalization." Neural Networks, 5(2),
241-259.

## See also

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
[`ddml()`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`ensemble_weights()`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md),
[`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)

## Examples

``` r
# Construct variables from the included Angrist & Evans (1998) data
y <- AE98[, "worked"]
X <- AE98[, c("morekids", "age","agefst","black","hisp","othrace","educ")]

# Compute predictions using shortstacking with base learners ols and lasso.
#     Three stacking approaches are simultaneously computed: equal weights
#     ("average"), simplex-constrained ("nnls1"), and single-best
#     ("singlebest"). Predictions for each learner are also calculated.
shortstack_res <- shortstacking(y, X,
                                learners = list(list(what = ols),
                                                list(what = mdl_glmnet)),
                                ensemble_type = c("average",
                                                  "nnls1",
                                                  "singlebest"),
                                sample_folds = 2,
                                silent = TRUE)
dim(shortstack_res$cf_fitted) # = length(y) by length(ensemble_type)
#> [1] 5000    3
dim(shortstack_res$cf_fitted_bylearner) # = length(y) by length(learners)
#> [1] 5000    2
```

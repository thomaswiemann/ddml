# Compute Stacking Weights for Base Learners

Computes the stacking weights for an ensemble of base learners using
cross-validated out-of-sample predictions.

## Usage

``` r
ensemble_weights(
  y,
  X = NULL,
  type = "average",
  learners = NULL,
  cv_folds = 5,
  cv_subsamples = NULL,
  cv_results = NULL,
  custom_weights = NULL,
  silent = FALSE,
  loss = stack_loss_mse()
)
```

## Arguments

- y:

  The outcome variable.

- X:

  The feature matrix.

- type:

  A character string or vector indicating the type(s) of ensemble
  weights to compute. Default is `"average"`.

- learners:

  Optional list of base learners. Required when `cv_results` is not
  supplied (learners are needed to run cross-validation). When
  `cv_results` is supplied, `learners` may be omitted; the number of
  learners is inferred from the cross-validation residuals. See
  [`ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md)
  for the full specification.

- cv_folds:

  Number of cross-validation folds.

- cv_subsamples:

  Optional list of subsamples for cross-validation.

- cv_results:

  Optional pre-computed cross-validation results.

- custom_weights:

  Optional custom weights matrix.

- silent:

  A boolean indicating whether to suppress progress messages.

- loss:

  A
  [`stack_loss`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  object specifying the stacking loss. Default is
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md).

## Value

A list containing:

- `weights`:

  A matrix of computed ensemble weights.

- `cv_results`:

  Cross-validation results used for computing weights.

## Details

Given \\M\\ base learners and cross-validated out-of-fold predictions
\\\hat{f}\_{j,-v}(X_i)\\ (\\j = 1, \ldots, M\\; \\i \in I_v\\, \\v = 1,
\ldots, K\_{\mathrm{cv}}\\), solves \\\min\_{w} n^{-1}
\sum\_{v=1}^{K\_{\mathrm{cv}}} \sum\_{i \in I_v} L(y_i, \sum\_{j=1}^{M}
w_j \hat{f}\_{j,-v}(X_i))\\ under `loss` \\L\\ subject to the constraint
selected by `type`: `"average"` (\\w_j = 1/M\\), `"singlebest"` (unit
weight on the minimum-loss learner), `"ols"` (unconstrained \\w \in
\mathbb{R}^M\\), `"nnls"` (\\w_j \ge 0\\), or `"nnls1"` (\\w_j \ge 0\\,
\\\sum\_{j=1}^{M} w_j = 1\\).

## See also

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
[`ddml()`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md),
[`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)

## Examples

``` r
# \donttest{
y <- AE98[, "worked"]
X <- AE98[, c("age","agefst","black","hisp","othrace")]

# Compute stacking weights via NNLS
ew <- ensemble_weights(y, X,
                       type = "nnls",
                       learners = list(list(what = ols),
                                       list(what = mdl_glmnet)),
                       cv_folds = 5,
                       silent = TRUE)
ew$weights
#>           nnls
#> [1,] 0.0000000
#> [2,] 0.9983013
# }
```

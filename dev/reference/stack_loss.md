# Specify a Stacking Loss

Constructs a loss specification for general stacking and short-stacking
over scalar or vector-valued base learner predictions.

## Usage

``` r
stack_loss(fun, grad = NULL, domain = c(-Inf, Inf), name = "custom")

stack_loss_mse()
```

## Arguments

- fun:

  Function `fun(y, pred)` returning a numeric vector of length \\n\\
  (the number of observations) with per-observation losses \\L(y_i,
  \hat{f}\_i)\\, where `pred` is an \\n \times d\\ numeric matrix of
  \\d\\-dimensional predictions \\\hat{f}\_i\\.

- grad:

  Optional function `grad(y, pred)` returning an \\n \times d\\ numeric
  matrix with entries \\\partial L(y_i, f) / \partial f\_{r} \vert\_{f =
  \hat{f}\_i}\\ for coordinate \\r \in \\1, \ldots, d\\\\. When `NULL`,
  stacking solvers compute gradients numerically.

- domain:

  Numeric vector `c(lower, upper)` giving the valid domain of linear
  combinations \\\sum\_{j=1}^M w_j \hat{f}\_{j}(X_i)\\ across \\M\\ base
  learners. Finite bounds restrict data-driven weights to convex
  combinations (`"nnls1"`, `"singlebest"`, `"average"`). Default
  `c(-Inf, Inf)`.

- name:

  Character label for diagnostics output. Default `"custom"`.

## Value

An object of S3 class `"stack_loss"`.

## See also

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
[`ddml()`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`ensemble_weights()`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md),
[`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md)

## Examples

``` r
# Logistic deviance on probability predictions in (0, 1)
eps <- 1e-12
logloss <- stack_loss(
  fun = function(y, pred) {
    p <- pmin(pmax(pred[, 1], eps), 1 - eps)
    -(y * log(p) + (1 - y) * log(1 - p))
  },
  grad = function(y, pred) {
    p <- pmin(pmax(pred[, 1], eps), 1 - eps)
    matrix((p - y) / (p * (1 - p)), ncol = 1)
  },
  domain = c(0, 1),
  name = "logloss")
```

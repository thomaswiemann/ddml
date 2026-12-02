# Construct a `ddml` Object

Build a `c("ddml", "ral")` object from user-supplied score components.
All built-in `ddml_*` estimators return objects of this structure;
calling `ddml()` directly enables custom DML estimators that inherit all
`ddml` and [`ral`](https://thomaswiemann.com/ddml/dev/reference/ral.md)
S3 methods. See
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md)
for the underlying mathematical framework.

## Usage

``` r
ddml(
  coefficients,
  scores,
  J,
  inf_func,
  nobs,
  coef_names,
  estimator_name,
  ensemble_type = colnames(coefficients),
  cluster_variable = seq_len(nobs),
  sample_folds = NULL,
  cv_folds = NULL,
  shortstack = FALSE,
  ensemble_weights = NULL,
  mspe = NULL,
  r2 = NULL,
  fitted = NULL,
  splits = NULL,
  call = match.call(),
  subclass = NULL,
  dinf_dtheta = NULL,
  dfbeta = NULL,
  loss = NULL,
  ...
)
```

## Arguments

- coefficients:

  A \\p \times\\ `nfit` matrix of estimated target parameters (\\p =
  \dim\theta_0\\; `nfit = ncol(coefficients)` is the number of ensemble
  specifications). Rows correspond to components of \\\theta\\, columns
  to ensemble types.

- scores:

  A 3D array of evaluated Neyman orthogonal scores of dimension \\n
  \times p \times\\ `nfit` (\\n =\\ `nobs`).

- J:

  A 3D array of evaluated Jacobians of dimension \\p \times p \times\\
  `nfit`.

- inf_func:

  A 3D array of evaluated influence functions \\\hat\phi_i\\ of
  dimension \\n \times p \times\\ `nfit`.

- nobs:

  Number of observations.

- coef_names:

  Character vector of coefficient names (length \\p\\).

- estimator_name:

  Character string identifying the estimator (e.g.,
  `"My Custom Estimator"`).

- ensemble_type, sample_folds, cv_folds, shortstack, call:

  Optional estimation metadata stored on the returned object for display
  and
  [`glance.ddml`](https://thomaswiemann.com/ddml/dev/reference/glance.ddml.md)
  (`ensemble_type` defaults to `colnames(coefficients)`; `shortstack` to
  `FALSE`; `call` to
  [`match.call()`](https://rdrr.io/r/base/match.call.html)).

- cluster_variable:

  Vector of cluster identifiers (length \\n\\). Defaults to
  `seq_len(nobs)`.

- ensemble_weights, mspe, r2, fitted, splits, loss:

  Optional per-equation stacking diagnostics and cross-fitting
  pass-through objects stored on the returned fit (used by
  [`summary.ddml`](https://thomaswiemann.com/ddml/dev/reference/summary.ddml.md),
  [`diagnostics`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
  and `fitted`/`splits` re-estimation; see
  [`ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md)).

- subclass:

  Optional character string prepended to the class vector, giving
  `c(subclass, "ddml", "ral")`.

- dinf_dtheta:

  Optional 4D array of dimension \\n \times p \times p \times\\ `nfit`.
  The derivative \\\hat{A}\_i = \partial \hat\phi_i / \partial
  \theta^\top\\ (see
  [`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md)
  and
  [`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)),
  used by `hatvalues` and `dfbeta`.

- dfbeta:

  Optional pre-computed 3D array of dimension \\n \times p \times\\
  `nfit` of one-step leave-one-out coefficient changes
  \\\Delta_i\hat\theta\\; see
  [`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md).
  When `NULL` (default),
  [`dfbeta()`](https://rdrr.io/r/stats/influence.measures.html) computes
  these on demand from `dinf_dtheta`.

- ...:

  Additional named components passed through onto the returned object.

## Value

An object of S3 class `c("ddml", "ral")` (or
`c(subclass, "ddml", "ral")`) storing `nfit` (`ncol(coefficients)`),
`fit_labels` (`colnames(coefficients)`), and all supplied arguments and
`...` elements under the same names.

## S3 methods

The following generic methods are available for all `ddml` objects:
[`summary.ddml`](https://thomaswiemann.com/ddml/dev/reference/summary.ddml.md),
[`coef.ral`](https://thomaswiemann.com/ddml/dev/reference/coef.ral.md),
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md),
[`confint.ral`](https://thomaswiemann.com/ddml/dev/reference/confint.ral.md),
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
[`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
[`nobs.ral`](https://thomaswiemann.com/ddml/dev/reference/nobs.ral.md),
[`tidy.ddml`](https://thomaswiemann.com/ddml/dev/reference/tidy.ddml.md),
[`glance.ddml`](https://thomaswiemann.com/ddml/dev/reference/glance.ddml.md),
[`as.list.ddml`](https://thomaswiemann.com/ddml/dev/reference/as.list.ddml.md),
and
[`diagnostics`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md).

## See also

[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md),
[`ral`](https://thomaswiemann.com/ddml/dev/reference/ral.md)

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`ensemble_weights()`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md),
[`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md),
[`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)

## Examples

``` r
# A minimal example: construct a ddml object from pre-computed
#     score components for a simple mean estimator.
n <- 100
y <- rnorm(n)
theta <- mean(y)

scores <- array(y - theta, dim = c(n, 1, 1))
J <- array(-1, dim = c(1, 1, 1))
inf_func <- array(y - theta, dim = c(n, 1, 1))
dinf_dtheta <- array(-1, dim = c(n, 1, 1, 1))
coef <- matrix(theta, 1, 1, dimnames = list("mean", "custom"))

fit <- ddml(coefficients = coef, scores = scores, J = J,
        inf_func = inf_func, nobs = n, coef_names = "mean",
        dinf_dtheta = dinf_dtheta,
        estimator_name = "Sample Mean")
summary(fit)
#> DDML estimation: Sample Mean 
#> Obs: 100   Folds:
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> mean   0.0241     0.1109    0.22     0.83
```

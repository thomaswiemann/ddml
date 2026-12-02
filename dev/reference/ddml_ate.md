# Estimator for the Average Treatment Effect

Estimator for the average treatment effect and the average treatment
effect on the treated.

## Usage

``` r
ddml_ate(
  y,
  D,
  X,
  learners,
  learners_DX = learners,
  sample_folds = 10,
  ensemble_type = "nnls",
  shortstack = FALSE,
  cv_folds = 10,
  custom_ensemble_weights = NULL,
  custom_ensemble_weights_DX = custom_ensemble_weights,
  cluster_variable = seq_along(y),
  stratify = FALSE,
  trim = 0.01,
  silent = FALSE,
  parallel = NULL,
  fitted = NULL,
  splits = NULL,
  save_crossval = TRUE,
  ...
)

ddml_att(
  y,
  D,
  X,
  learners,
  learners_DX = learners,
  sample_folds = 10,
  ensemble_type = "nnls",
  shortstack = FALSE,
  cv_folds = 10,
  custom_ensemble_weights = NULL,
  custom_ensemble_weights_DX = custom_ensemble_weights,
  cluster_variable = seq_along(y),
  stratify = FALSE,
  trim = 0.01,
  silent = FALSE,
  parallel = NULL,
  fitted = NULL,
  splits = NULL,
  save_crossval = TRUE,
  ...
)
```

## Arguments

- y:

  The outcome variable.

- D:

  The binary endogenous variable of interest.

- X:

  A (sparse) matrix of control variables.

- learners:

  May take one of two forms, depending on whether a single learner or
  stacking with multiple learners is used for estimation of the
  conditional expectation functions. If a single learner is used,
  `learners` is a list with two named elements:

  `what`

  :   The base learner function. The function must be such that it
      predicts a named input `y` using a named input `X`.

  `args`

  :   Optional arguments to be passed to `what`.

  If stacking with multiple learners is used, `learners` is a list of
  lists, each containing three named elements:

  `what`

  :   The base learner function. The function must be such that it
      predicts a named input `y` using a named input `X`.

  `args`

  :   Optional arguments to be passed to `what`.

  `assign_X`

  :   An optional vector of column indices corresponding to control
      variables in `X` that are passed to the base learner.

  Omission of the `args` element results in default arguments being used
  in `what`. Omission of `assign_X` results in inclusion of all
  variables in `X`.

- learners_DX:

  Optional argument to allow for different estimators of \\E\[D\|X\]\\.
  Setup is identical to `learners`.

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

- shortstack:

  Boolean to use short-stacking.

- cv_folds:

  Number of folds used for cross-validation in ensemble construction.

- custom_ensemble_weights:

  A numerical matrix with user-specified ensemble weights. Each column
  corresponds to a custom ensemble specification, each row corresponds
  to a base learner in `learners` (in chronological order). Optional
  column names are used to name the estimation results corresponding to
  the custom ensemble specification.

- custom_ensemble_weights_DX:

  Optional argument to allow for different custom ensemble weights for
  `learners_DX`. Setup is identical to `custom_ensemble_weights`. Note:
  `custom_ensemble_weights` and `custom_ensemble_weights_DX` must have
  the same number of columns.

- cluster_variable:

  A vector of cluster indices.

- stratify:

  Boolean for stratified cross-fitting: if `TRUE`, subsamples are
  balanced across treatment levels. Default `FALSE`.

- trim:

  Number in (0, 1) for trimming the estimated propensity scores at
  `trim` and `1-trim`.

- silent:

  Boolean to silence estimation updates.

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

- fitted:

  An optional named list of per-equation cross-fitted predictions,
  typically obtained from a previous fit via `fit$fitted`. When supplied
  (together with `splits`), base learners are not re-fitted; only
  ensemble weights are recomputed. This allows fast re-estimation with a
  different `ensemble_type`.

- splits:

  An optional list of sample split objects, keyed by equation name
  (`y_X_D0`, `y_X_D1`, `D_X` for `ddml_ate`; `y_X_D0`, `D_X`, `D` for
  `ddml_att`), typically obtained from `fit$splits`.

- save_crossval:

  Logical indicating whether to store the inner cross-validation
  residuals used for ensemble weight computation. Default `TRUE`. When
  `TRUE`, subsequent pass-through calls with data-driven ensembles
  (e.g., `"nnls"`) reproduce per-fold weights exactly. Set to `FALSE` to
  reduce object size at the cost of approximate weight recomputation.

- ...:

  Additional arguments passed to internal methods.

## Value

`ddml_ate` and `ddml_att` return objects of S3 class
`c("ddml_ate", "ddml", "ral")` and `c("ddml_att", "ddml", "ral")`,
respectively. See
[`ddml`](https://thomaswiemann.com/ddml/dev/reference/ddml.md) for the
common output structure. Additional pass-through fields: `learners`,
`learners_DX`.

## Details

**Parameter of Interest:** Given outcome \\Y\\, binary treatment \\D \in
\\0, 1\\\\, and controls \\X\\, `ddml_ate` and `ddml_att` estimate the
average treatment effect (ATE) and the average treatment effect on the
treated (ATT), respectively. Under conditional unconfoundedness and
overlap, the ATE is identified by

\$\$\theta_0^{\textrm{ATE}} = E\[E\[Y \mid D = 1, X\] - E\[Y \mid D = 0,
X\]\],\$\$

and the ATT is identified by

\$\$\theta_0^{\textrm{ATT}} = E\[Y \mid D = 1\] - E\[E\[Y \mid D = 0,
X\] \mid D = 1\],\$\$

where \\W \equiv (Y, D, X)\\ is the observed random vector.

**Nuisance Parameters:** The nuisance parameters are \\\eta = (\ell, r,
\pi)\\ taking true values \\\ell_0(d, X) = E\[Y \mid D = d, X\]\\ for
\\d \in \\0, 1\\\\, \\r_0(X) = \Pr(D = 1 \mid X)\\, and \\\pi_0 = \Pr(D
= 1)\\.

**Neyman Orthogonal Score:** The Neyman orthogonal scores are:

\$\$m^{\textrm{ATE}}(W; \theta, \eta) = \frac{D(Y - \ell(1, X))}{r(X)} -
\frac{(1 - D)(Y - \ell(0, X))}{1 - r(X)} + \ell(1, X) - \ell(0, X) -
\theta\$\$

\$\$m^{\textrm{ATT}}(W; \theta, \eta) = \frac{D(Y - \ell(0, X))}{\pi} -
\frac{r(X)(1 - D)(Y - \ell(0, X))}{\pi(1 - r(X))} -
\frac{D}{\pi}\theta\$\$

**Jacobian:**

\$\$J^{\textrm{ATE}} = -1\$\$

\$\$J^{\textrm{ATT}} = -1\$\$

See
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md)
for how the influence function and inference are derived from these
components.

## See also

Other ddml estimators:
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md),
[`ddml_apo()`](https://thomaswiemann.com/ddml/dev/reference/ddml_apo.md),
[`ddml_attgt()`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md),
[`ddml_fpliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_fpliv.md),
[`ddml_late()`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md),
[`ddml_pliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_pliv.md),
[`ddml_plm()`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md),
[`ddml_policy()`](https://thomaswiemann.com/ddml/dev/reference/ddml_policy.md)

## Examples

``` r
# Construct variables from the included Angrist & Evans (1998) data
y <- AE98[, "worked"]
D <- AE98[, "morekids"]
X <- AE98[, c("age","agefst","black","hisp","othrace","educ")]

# Estimate the average treatment effect using a single base learner, ridge.
ate_fit <- ddml_ate(y, D, X,
                    learners = list(what = mdl_glmnet,
                                    args = list(alpha = 0)),
                    sample_folds = 2,
                    silent = TRUE)
summary(ate_fit)
#> DDML estimation: Average Treatment Effect 
#> Obs: 5000   Folds: 2
#> 
#>     Estimate Std. Error z value Pr(>|z|)    
#> ATE  -0.1446     0.0153   -9.46   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Estimate the average treatment effect using short-stacking with base
#     learners ols, lasso, and ridge. We can also use custom_ensemble_weights
#     to estimate the ATE using every individual base learner.
weights_everylearner <- diag(1, 3)
colnames(weights_everylearner) <- c("mdl:ols", "mdl:lasso", "mdl:ridge")
ate_fit <- ddml_ate(y, D, X,
                    learners = list(list(what = ols),
                                    list(what = mdl_glmnet),
                                    list(what = mdl_glmnet,
                                         args = list(alpha = 0))),
                    ensemble_type = 'nnls',
                    custom_ensemble_weights = weights_everylearner,
                    shortstack = TRUE,
                    sample_folds = 2,
                    silent = TRUE)
summary(ate_fit)
#> DDML estimation: Average Treatment Effect 
#> Obs: 5000   Folds: 2  Stacking: short-stack
#> 
#> Ensemble type: nnls
#>     Estimate Std. Error z value Pr(>|z|)    
#> ATE  -0.1424     0.0157   -9.08   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Ensemble type: mdl:ols
#>     Estimate Std. Error z value Pr(>|z|)    
#> ATE   -0.141      0.016   -8.86   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Ensemble type: mdl:lasso
#>     Estimate Std. Error z value Pr(>|z|)    
#> ATE  -0.1423     0.0159   -8.97   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Ensemble type: mdl:ridge
#>     Estimate Std. Error z value Pr(>|z|)    
#> ATE  -0.1421     0.0157   -9.07   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

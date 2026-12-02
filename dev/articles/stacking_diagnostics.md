# Stacking Diagnostics and Cross-Validation Criteria

## Introduction

In Double/Debiased Machine Learning, the estimation of nuisance
parameters (e.g., conditional expectation functions) can be
substantially improved by adaptively combining multiple machine learners
via stacking or short-stacking.

While stacking is primarily used to minimize the out-of-sample mean
squared prediction error (MSPE) of the nuisance functions, it is often
useful to inspect learner performance directly: Which machine learner
performs best out of sample, and are the differences in loss
statistically distinguishable from sample-splitting noise?

This article demonstrates
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md)
for inspecting out-of-sample fit and stacking weights, and
Cross-Validation Criteria (CVC; Lei, 2020; Ahrens et al., 2025) for
testing equal predictive ability across base learners.

*(Note: If you are interested in the computational benefits of the
short-stacking approach used here compared to standard stacking, see
`vignette("stacking")`.)*

## Setup and Estimation

We use the included random subsample of 5,000 observations from Angrist
& Evans (1998) to estimate the local average treatment effect (LATE) of
having more than two children (`morekids`) on mother’s labor supply
(`worked`), instrumenting with same-sex first two children (`samesex`).
See [`?AE98`](https://thomaswiemann.com/ddml/dev/reference/AE98.md) for
details.

``` r

library(ddml)
set.seed(84210)

# Construct variables
y <- AE98[, "worked"]
D <- AE98[, "morekids"]
Z <- AE98[, "samesex"]
X <- AE98[, c("age", "agefst", "black", "hisp", "othrace", "educ")]
```

We estimate the LATE with linear regression, lasso, and two
gradient-boosted tree specifications combined under
`ensemble_type = "nnls1"` (non-negative weights summing to one):

``` r

# Specify multiple base learners
learners <- list(
  list(what = ols),
  list(what = mdl_glmnet),
  list(what = mdl_xgboost, args = list(nrounds = 10, max_depth = 1)),
  list(what = mdl_xgboost, args = list(nrounds = 100, max_depth = 2))
)

# Estimate LATE with short-stacking
late_fit <- ddml_late(
  y, D, Z, X,
  learners = learners,
  ensemble_type = "nnls1",
  shortstack = TRUE,
  sample_folds = 5,
  stratify = TRUE,
  silent = TRUE
)
```

## Basic Diagnostics

[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md)
summarizes out-of-sample performance for each reduced-form equation
estimated during cross-fitting:

``` r

diag <- diagnostics(late_fit)
print(diag)
#> Stacking diagnostics: Local Average Treatment Effect 
#> Obs: 5000 
#> 
#>   y_X_Z0:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2412 0.0306       0.8551
#>  learner_2 0.2413 0.0300       0.0000
#>  learner_3 0.2449 0.0155       0.0408
#>  learner_4 0.2472 0.0062       0.1041
#>      nnls1 0.2411 0.0310           NA
#> 
#>   y_X_Z1:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2417 0.0326       0.8226
#>  learner_2 0.2417 0.0324       0.0000
#>  learner_3 0.2458 0.0161       0.0789
#>  learner_4 0.2475 0.0095       0.0985
#>      nnls1 0.2415 0.0331           NA
#> 
#>   D_X_Z0:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2091 0.0799       0.6555
#>  learner_2 0.2091 0.0799       0.0000
#>  learner_3 0.2144 0.0566       0.0999
#>  learner_4 0.2125 0.0647       0.2446
#>      nnls1 0.2085 0.0823           NA
#> 
#>   D_X_Z1:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2233 0.0824       0.0000
#>  learner_2 0.2232 0.0828       0.7243
#>  learner_3 0.2296 0.0562       0.0440
#>  learner_4 0.2266 0.0685       0.2317
#>      nnls1 0.2228 0.0843           NA
#> 
#>   Z_X:
#>    learner   mspe      r2 weight_nnls1
#>  learner_1 0.2502 -0.0014       0.0000
#>  learner_2 0.2499 -0.0003       0.7551
#>  learner_3 0.2500 -0.0008       0.2449
#>  learner_4 0.2549 -0.0205       0.0000
#>      nnls1 0.2499 -0.0003           NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

For each reduced form (e.g., $`E[Y|Z=0, X]`$), the table reports:

- **learner:** Base learner or ensemble label.
- **mspe:** Out-of-sample mean squared prediction error (or mean
  evaluation loss for custom `stack_loss` specifications).
- **r2:** Out-of-sample $`R^2`$ relative to a cross-fitted constant
  (intercept-only) benchmark under the active loss.
- **weight:** Stacking weight assigned by the active `ensemble_type`.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) converts the
diagnostic tables into a flat `data.frame` suitable for programmatic
inspection or LaTeX table generation:

``` r

head(tidy(diag))
#>   equation   learner      mspe          r2 weight_nnls1
#> 1   y_X_Z0 learner_1 0.2411523 0.030607150   0.85514148
#> 2   y_X_Z0 learner_2 0.2413031 0.030000676   0.00000000
#> 3   y_X_Z0 learner_3 0.2449094 0.015504224   0.04080846
#> 4   y_X_Z0 learner_4 0.2472246 0.006197443   0.10405005
#> 5   y_X_Z0     nnls1 0.2410521 0.031009841           NA
#> 6   y_X_Z1 learner_1 0.2416671 0.032627401   0.82255734
```

## Testing Equal Predictive Ability via CVC

To test whether differences in out-of-sample loss are statistically
distinguishable from sample-splitting noise, set `cvc = TRUE` in
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md).
This runs a multiplier bootstrap over out-of-sample learner loss
differentials following Lei (2020):

``` r

diag_cvc <- diagnostics(late_fit, cvc = TRUE, bootnum = 1000)
print(diag_cvc)
#> Stacking diagnostics: Local Average Treatment Effect 
#> Obs: 5000 
#> 
#>   y_X_Z0:
#>    learner   mspe     r2 weight_nnls1 cvc_pval
#>  learner_1 0.2412 0.0306       0.8551    0.992
#>  learner_2 0.2413 0.0300       0.0000    0.300
#>  learner_3 0.2449 0.0155       0.0408    0.003
#>  learner_4 0.2472 0.0062       0.1041    0.001
#>      nnls1 0.2411 0.0310           NA       NA
#> 
#>   y_X_Z1:
#>    learner   mspe     r2 weight_nnls1 cvc_pval
#>  learner_1 0.2417 0.0326       0.8226    0.982
#>  learner_2 0.2417 0.0324       0.0000    0.437
#>  learner_3 0.2458 0.0161       0.0789    0.005
#>  learner_4 0.2475 0.0095       0.0985    0.001
#>      nnls1 0.2415 0.0331           NA       NA
#> 
#>   D_X_Z0:
#>    learner   mspe     r2 weight_nnls1 cvc_pval
#>  learner_1 0.2091 0.0799       0.6555    0.725
#>  learner_2 0.2091 0.0799       0.0000    0.970
#>  learner_3 0.2144 0.0566       0.0999    0.001
#>  learner_4 0.2125 0.0647       0.2446    0.026
#>      nnls1 0.2085 0.0823           NA       NA
#> 
#>   D_X_Z1:
#>    learner   mspe     r2 weight_nnls1 cvc_pval
#>  learner_1 0.2233 0.0824       0.0000    0.329
#>  learner_2 0.2232 0.0828       0.7243    0.999
#>  learner_3 0.2296 0.0562       0.0440    0.000
#>  learner_4 0.2266 0.0685       0.2317    0.013
#>      nnls1 0.2228 0.0843           NA       NA
#> 
#>   Z_X:
#>    learner   mspe      r2 weight_nnls1 cvc_pval
#>  learner_1 0.2502 -0.0014       0.0000    0.253
#>  learner_2 0.2499 -0.0003       0.7551    0.945
#>  learner_3 0.2500 -0.0008       0.2449    0.609
#>  learner_4 0.2549 -0.0205       0.0000    0.000
#>      nnls1 0.2499 -0.0003           NA       NA
#> 
#> Note: CVC compares individual base learners.
#>        Shortstacked ensemble CVC is not available.
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

The additional `cvc_pval` column reports the p-value for the null
hypothesis that a given learner’s population risk is no larger than that
of every competing learner. Learners with `cvc_pval` above a chosen
level $`\alpha`$ form a $`(1 - \alpha)`$ model confidence set.

## References

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). “An Introduction to Double/Debiased Machine Learning.” Journal
of Economic Literature, 64(4), 1263-1313.

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). “Model averaging
and double machine learning.” Journal of Applied Econometrics, 40(3):
249-269.

Angrist J, Evans W (1998). “Children and Their Parents’ Labor Supply:
Evidence from Exogenous Variation in Family Size.” American Economic
Review, 88(3), 450-477.

Lei J (2020). “Cross-Validation With Confidence.” Journal of the
American Statistical Association, 115(532), 1978-1997.

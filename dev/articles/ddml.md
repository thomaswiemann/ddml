# Get Started

## Introduction

This article is an introduction to Double/Debiased Machine Learning
using short-stacking in R. Topics discussed below include:

1.  Estimation with a single machine learner
2.  Estimation with multiple machine learners & short-stacking
3.  Inspecting learner performance
4.  Estimation using different types of short-stacking
5.  Generalizing to other causal models
6.  Robust inference via repeated resampling

## Estimation with a Single Machine Learner

For illustration, we apply `ddml` to the included random subsample of
5,000 observations from the data of Angrist & Evans (1998). The data
contains information on the labor supply of mothers, their children, as
well as demographic data. See
[`?AE98`](https://thomaswiemann.com/ddml/dev/reference/AE98.md) for
details.

``` r

# Load ddml and set seed
library(ddml)
set.seed(35611)

# Construct variables from the included Angrist & Evans (1998) data
y <- AE98[, "worked"]
D <- AE98[, "morekids"]
Z <- AE98[, "samesex"]
X <- AE98[, c("age","agefst","black","hisp","othrace","educ")]
```

`ddml_late` estimates the local average treatment effect (LATE) using
Double/Debiased Machine Learning (see
[`?ddml_late`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md)).
The high-dimensional nuisance parameters arising in the estimate of the
LATE are conditional expectation functions of the control variables
$`X`$. In particular, we require first step estimates of the reduced
forms $`E[Y|Z=z, X], E[D|Z=z, X]`$ for $`z=0,1`$ and $`E[Z|X]`$. In the
absence of functional form assumptions, these conditional expectations
need to be estimated nonparametrically.

Here, we consider gradient boosting from the popular
[xgboost](https://CRAN.R-project.org/package=xgboost) package to
estimate the nuisance parameters. The function `mdl_xgboost` is a
wrapper for `xgboost`, allowing to specify all parameters of the
original function. See
[`?mdl_xgboost`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md)
for details and take a look at `vignette("new_ml_wrapper")` to learn how
to write a wrapper for a different machine learner yourself.

``` r

# Specify a single learner
learners_single <- list(what = mdl_xgboost,
                        args = list(nrounds = 10,
                                    max_depth = 1))
```

Double/Debiased Machine Learning relies on cross-fitting to avoid large
bias from overfitting when estimating the nuisance parameters. The
argument `sample_folds = 3` implies that 2/3 of the observations – about
3,333 observations – are used to train the machine learner in each
cross-fitting sample fold.

``` r

# Estimate the local average treatment effect using xgboost.
late_fit <- ddml_late(y, D, Z, X,
                      learners = learners_single,
                      sample_folds = 3,
                      stratify = TRUE,
                      silent = TRUE)
summary(late_fit)
#> DDML estimation: Local Average Treatment Effect 
#> Obs: 5000   Folds: 3
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.242      0.195   -1.24     0.21
```

(Note that estimation here is based on a random subsample of 5,000
observations. The results can thus not readily be compared to those in
Angrist & Evans (1998).)

## Estimation with Multiple Machine Learners & Short-Stacking

Since the statistical properties of machine learners depend heavily on
the underlying (unknown!) structure of the data, adaptive combination of
multiple machine learners can increase robustness. In the below snippet,
`ddml_late` estimates the LATE with short-stacking based on three *base*
learners:

- linear regression (see
  [`?ols`](https://thomaswiemann.com/ddml/dev/reference/ols.md))
- lasso (see
  [`?mdl_glmnet`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md))
- gradient boosting (see
  [`?mdl_xgboost`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md))

``` r

learners_multiple <- list(list(what = ols),
                          list(what = mdl_glmnet),
                          list(what = mdl_xgboost,
                               args = list(nrounds = 10,
                                           max_depth = 1)))
```

Short-stacking is a computationally convenient variant of stacking
originally introduced by Wolpert (1992). Stacking constructs linear
combinations of base learners to minimize the out-of-sample mean squared
error of a particular reduced form (e.g., $`E[Z|X]`$). Short-stacking
uses the out-of-sample predictions that naturally arise in computation
of Double/Debiased Machine Learning estimates due to cross-fitting,
which substantially reduces the computational burden (see
`vignette("stacking")`).

In finite samples, regularizing the linear combination of base learners
as constructed via (short-)stacking can improve statistical properties.
This can be specified via the `ensemble_type` argument. Below,
`ddml_late` estimates the nuisance parameters via linear combinations of
the three base learners with linear coefficients that are constrained to
be non-negative and sum to one.

``` r

# Estimate the local average treatment effect using short-stacking with base
#     learners ols, lasso, and xgboost.
late_fit <- ddml_late(y, D, Z, X,
                      learners = learners_multiple,
                      ensemble_type = 'nnls1',
                      shortstack = TRUE,
                      sample_folds = 3,
                      stratify = TRUE,
                      silent = TRUE)
summary(late_fit)
#> DDML estimation: Local Average Treatment Effect 
#> Obs: 5000   Folds: 3  Stacking: short-stack
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.231      0.189   -1.22     0.22
```

## Inspecting Learner Performance

It is often insightful to see which base learners contribute the most to
the final reduced form estimates. The
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md)
function provides a compact summary of each learner’s out-of-sample mean
squared prediction error (MSPE), $`R^2`$, and the stacking weight
assigned by the chosen ensemble type:

``` r

diagnostics(late_fit)
#> Stacking diagnostics: Local Average Treatment Effect 
#> Obs: 5000 
#> 
#>   y_X_Z0:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2410 0.0303       0.8845
#>  learner_2 0.2410 0.0303       0.0000
#>  learner_3 0.2444 0.0169       0.1155
#>      nnls1 0.2410 0.0306           NA
#> 
#>   y_X_Z1:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2422 0.0298       0.8753
#>  learner_2 0.2422 0.0298       0.0000
#>  learner_3 0.2464 0.0129       0.1247
#>      nnls1 0.2422 0.0301           NA
#> 
#>   D_X_Z0:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2095 0.0773       0.8784
#>  learner_2 0.2095 0.0773       0.0000
#>  learner_3 0.2150 0.0533       0.1216
#>      nnls1 0.2094 0.0777           NA
#> 
#>   D_X_Z1:
#>    learner   mspe     r2 weight_nnls1
#>  learner_1 0.2238 0.0801       0.0000
#>  learner_2 0.2237 0.0805       0.9564
#>  learner_3 0.2307 0.0519       0.0436
#>      nnls1 0.2237 0.0806           NA
#> 
#>   Z_X:
#>    learner   mspe      r2 weight_nnls1
#>  learner_1 0.2503 -0.0019            0
#>  learner_2 0.2499 -0.0001            1
#>  learner_3 0.2502 -0.0016            0
#>      nnls1 0.2499 -0.0001           NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

For formal statistical tests of whether learner performance differences
are significant, see `vignette("stacking_diagnostics")`.

## Estimation using Different Types of Short-Stacking

`ddml` supports multiple schemes for constructing linear combinations of
base learners. Since each of them relies on the out-of-sample
predictions of the base learners, it is computationally cheap to compute
them simultaneously. The below snippet estimates the LATE using the base
learners in four different linear combinations:

- `'nnls'` constrains the coefficients of each base learner to be
  non-negative
- `'singlebest'` selects the single MSPE-minimizing base learner
- `'ols'` constructs unconstrained linear combinations of base learners
- `'average'` computes an unweighted average of base learners

``` r

# Estimate the local average treatment effect using short-stacking with base
#     learners ols, lasso, and xgboost.
late_fit <- ddml_late(y, D, Z, X,
                      learners = learners_multiple,
                      ensemble_type = c('nnls', 'singlebest',
                                        'ols', 'average'),
                      shortstack = TRUE,
                      sample_folds = 3,
                      stratify = TRUE,
                      silent = TRUE)
summary(late_fit)
#> DDML estimation: Local Average Treatment Effect 
#> Obs: 5000   Folds: 3  Stacking: short-stack
#> 
#> Ensemble type: nnls
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.223      0.188   -1.19     0.24
#> 
#> Ensemble type: singlebest
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.226      0.189    -1.2     0.23
#> 
#> Ensemble type: ols
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.224      0.186    -1.2     0.23
#> 
#> Ensemble type: average
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.226      0.190   -1.19     0.23
```

## Other Causal Models

The learner interface and stacking workflow are identical across all
`ddml` estimators. For example, the partially linear model (PLM)
estimates the effect of `D` on `y` while nonparametrically controlling
for `X` – without requiring an instrument. The same set of base learners
can be reused directly:

``` r

plm_fit <- ddml_plm(y, D, X,
                     learners = learners_multiple,
                     ensemble_type = 'nnls1',
                     shortstack = TRUE,
                     sample_folds = 3,
                     silent = TRUE)
summary(plm_fit)
#> DDML estimation: Partially Linear Model 
#> Obs: 5000   Folds: 3  Stacking: short-stack
#> 
#>              Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.147597   0.014712  -10.03   <2e-16 ***
#> (Intercept) -0.000236   0.006873   -0.03     0.97    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Beyond `ddml_late` and `ddml_plm`, the package supports several other
estimands:

- `ddml_ate` – average treatment effect (see
  [`?ddml_ate`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md))
- `ddml_att` – average treatment effect on the treated (see
  [`?ddml_att`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md))
- `ddml_apo` – average potential outcome (see
  [`?ddml_apo`](https://thomaswiemann.com/ddml/dev/reference/ddml_apo.md))
- `ddml_policy` – multi-action policy value (see
  [`?ddml_policy`](https://thomaswiemann.com/ddml/dev/reference/ddml_policy.md))
- `ddml_attgt` – group-time average treatment effects for staggered DiD
  (see
  [`?ddml_attgt`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md))
- `ddml_pliv` – partially linear IV model (see
  [`?ddml_pliv`](https://thomaswiemann.com/ddml/dev/reference/ddml_pliv.md))
- `ddml_fpliv` – flexible partially linear IV model (see
  [`?ddml_fpliv`](https://thomaswiemann.com/ddml/dev/reference/ddml_fpliv.md))

## Robust Inference via Repeated Resampling

Because Double/Debiased Machine Learning relies on random sample splits,
point estimates contain *splitting variance*. To stabilize results,
[`ddml_replicate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_replicate.md)
repeats the cross-fitting procedure multiple times and aggregates the
estimates (see Ahrens et al., 2024):

``` r

plm_rep <- ddml_replicate(ddml_plm,
                           y = y, D = D, X = X,
                           learners = learners_multiple,
                           ensemble_type = 'nnls1',
                           shortstack = TRUE,
                           sample_folds = 3,
                           resamples = 5,
                           silent = TRUE)
summary(plm_rep)
#> DDML estimation: Partially Linear Model 
#> Obs: 5000   Folds: 3   Resamples: 5   Aggregation: median  Stacking: short-stack
#> 
#>              Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.147454   0.014739  -10.00   <2e-16 ***
#> (Intercept) -0.000116   0.006885   -0.02     0.99    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

For a detailed discussion of aggregation methods and the `ddml_rep`
class, see `vignette("repeated_resampling")`.

## Where to Go Next

Additional articles are available on the [package
website](https://thomaswiemann.com/ddml/):

- `vignette("stacking")` discusses computational benefits of
  short-stacking
- `vignette("stacking_diagnostics")` shows how to evaluate base learners
  and test for equal predictive ability
- `vignette("repeated_resampling")` demonstrates robust inference via
  repeated cross-fitting
- `vignette("modelsummary_integration")` illustrates integration with
  `broom` and `modelsummary`
- `vignette("new_ml_wrapper")` shows how to write user-provided base
  learners
- `vignette("sparse")` illustrates support of sparse matrices (see
  `?Matrix`)
- `vignette("did")` covers difference-in-differences estimation, dynamic
  aggregation, and uniform inference via `ddml_attgt` and `lincom`

For additional applied examples, see:

- `vignette("example_401k")` on the effect of 401k participation on
  retirement savings
- `vignette("example_BLP95")` on flexible demand estimation with
  endogenous prices

## References

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). “An Introduction to Double/Debiased Machine Learning.” Journal
of Economic Literature, 64(4), 1263-1313.

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2024). “ddml:
Double/debiased machine learning in Stata.” Stata Journal, 24(1), 3-45.

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). “Model averaging
and double machine learning.” Journal of Applied Econometrics, 40(3):
249-269.

Angrist J, Evans W (1998). “Children and Their Parents’ Labor Supply:
Evidence from Exogenous Variation in Family Size.” American Economic
Review, 88(3), 450-477.

Wolpert D H (1992). “Stacked generalization.” Neural Networks, 5(2),
241-259.

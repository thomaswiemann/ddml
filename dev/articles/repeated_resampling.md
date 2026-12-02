# Robust Inference and Repeated Resampling

## Introduction

Cross-fitting in Double/Debiased Machine Learning partitions the sample
at random, introducing finite-sample *splitting variance*: two runs with
different random seeds yield slightly different point estimates and
standard errors. Repeating cross-fitting across independent random
splits and aggregating the resulting estimates stabilizes finite-sample
inference while accounting for between-split dispersion (Chernozhukov et
al., 2018; Ahrens et al., 2024).

`ddml` implements repeated cross-fitting through
[`ddml_replicate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_replicate.md)
and the `ddml_rep` class.

``` r

library(ddml)
set.seed(847291)
```

## Single vs. Repeated Fits

We use a 1,000-observation subsample of `AE98` to compare a single
cross-fit against repeated cross-fitting:

``` r

sub_idx <- sample(seq_len(nrow(AE98)), 1000)
y <- AE98[sub_idx, "worked"]
D <- AE98[sub_idx, "morekids"]
X <- AE98[sub_idx, c("age", "agefst", "black", "hisp", "othrace", "educ")]

learners <- list(
  list(what = ols),
  list(what = mdl_glmnet)
)
```

A single `ddml_plm` fit:

``` r

fit_single <- ddml_plm(
  y = y, D = D, X = X,
  learners = learners,
  shortstack = TRUE,
  sample_folds = 5,
  silent = TRUE
)

summary(fit_single)
#> DDML estimation: Partially Linear Model 
#> Obs: 1000   Folds: 5  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.11972    0.03307   -3.62  0.00029 ***
#> (Intercept)  0.00426    0.01541    0.28  0.78239    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

[`ddml_replicate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_replicate.md)
evaluates the estimator across `resamples` independent sample splits:

``` r

fit_rep <- ddml_replicate(
  ddml_plm,
  y = y, D = D, X = X,
  learners = learners,
  shortstack = TRUE,
  sample_folds = 5,
  resamples = 5,
  silent = TRUE
)

class(fit_rep)
#> [1] "ddml_rep" "ral_rep"
```

## Inference on `ddml_rep` Objects

`ddml_rep` objects support
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
[`glance()`](https://generics.r-lib.org/reference/glance.html). By
default, `ddml_rep` applies **median** aggregation (Chernozhukov et al.,
2018), taking the coordinate-wise median of the split-specific point
estimates and inflating the covariance matrix by the squared deviation
from the aggregated estimate before taking the entry-wise median:

``` r

fit_rep
#> DDML replicated fits: Partially Linear Model 
#>   Resamples: 5   Obs: 1000   Folds: 5 
#> 
#> Use summary() for aggregated inference.
#> Use x[[i]] to access individual fits.

summary(fit_rep)
#> DDML estimation: Partially Linear Model 
#> Obs: 1000   Folds: 5   Resamples: 5   Aggregation: median  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.11834    0.03328   -3.56  0.00038 ***
#> (Intercept)  0.00227    0.01538    0.15  0.88251    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

coef(fit_rep)
#>           D1  (Intercept) 
#> -0.118338394  0.002272646

confint(fit_rep, type = "HC3")
#>                   2.5 %      97.5 %
#> D1          -0.18366912 -0.05300767
#> (Intercept) -0.02789706  0.03244235
#> attr(,"crit_val")
#> [1] 1.959964
```

Setting `aggregation = "mean"` uses arithmetic-mean aggregation across
splits:

``` r

summary(fit_rep, aggregation = "mean")
#> DDML estimation: Partially Linear Model 
#> Obs: 1000   Folds: 5   Resamples: 5   Aggregation: mean  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.11741    0.03320   -3.54  0.00041 ***
#> (Intercept)  0.00368    0.01553    0.24  0.81250    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

### Inspecting Split-to-Split Variation

Individual fits are stored in `fit_rep$fits` and indexed via `[[`:

``` r

split_estimates <- vapply(fit_rep$fits, function(fit) coef(fit)[1], numeric(1))
print(split_estimates)
#> [1] -0.1146423 -0.1188249 -0.1183384 -0.1147730 -0.1204726

var(split_estimates)
#> [1] 6.714413e-06
```

### Multi-Parameter Covariance Aggregation

With multiple treatment variables,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) aggregates the full joint
covariance matrix across splits:

``` r

fit_rep_multi <- ddml_replicate(
  ddml_plm,
  y = y,
  D = AE98[sub_idx, c("morekids", "boy2nd")],
  X = X,
  learners = learners,
  shortstack = TRUE,
  sample_folds = 5,
  resamples = 5,
  silent = TRUE
)

vcov(fit_rep_multi)
#>                  morekids        boy2nd   (Intercept)
#> morekids     1.093935e-03 -2.263608e-05 -6.718231e-06
#> boy2nd      -2.263608e-05  9.463608e-04  1.144589e-05
#> (Intercept) -6.718231e-06  1.144589e-05  2.371665e-04
```

### Accessing Individual Resamples

Each element `fit_rep[[r]]` is a standard `ddml` object with its own
diagnostics and methods:

``` r

run_3 <- fit_rep[[3]]
class(run_3)
#> [1] "ddml_plm" "ddml"     "ral"

diagnostics(run_3)
#> Stacking diagnostics: Partially Linear Model 
#> Obs: 1000 
#> 
#>   y_X:
#>    learner   mspe     r2 weight_nnls
#>  learner_1 0.2421 0.0349      0.9888
#>  learner_2 0.2424 0.0339      0.0000
#>       nnls 0.2421 0.0351          NA
#> 
#>   D1_X:
#>    learner   mspe     r2 weight_nnls
#>  learner_1 0.2186 0.0753      0.9913
#>  learner_2 0.2187 0.0748      0.0000
#>       nnls 0.2185 0.0753          NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

## Manual Construction from Parallel Runs

Because resamples are independent, fits computed externally (e.g., via
[`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html) or
cluster job arrays) can be combined directly with
[`ddml_rep()`](https://thomaswiemann.com/ddml/dev/reference/ddml_rep.md):

``` r

fits_list <- lapply(1:3, function(r) {
  ddml_plm(
    y = y, D = D, X = X,
    learners = learners,
    shortstack = TRUE,
    sample_folds = 5,
    silent = TRUE
  )
})#LAPPLY

manual_rep <- ddml_rep(fits_list)
class(manual_rep)
#> [1] "ddml_rep" "ral_rep"

summary(manual_rep)
#> DDML estimation: Partially Linear Model 
#> Obs: 1000   Folds: 5   Resamples: 3   Aggregation: median  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1          -0.11719    0.03306   -3.55  0.00039 ***
#> (Intercept)  0.00348    0.01541    0.23  0.82132    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## References

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). “An Introduction to Double/Debiased Machine Learning.” Journal
of Economic Literature, 64(4), 1263-1313.

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2024). “ddml:
Double/debiased machine learning in Stata.” Stata Journal, 24(1), 3-45.

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). “Model averaging
and double machine learning.” Journal of Applied Econometrics, 40(3):
249-269.

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C, Newey W,
Robins J (2018). “Double/debiased machine learning for treatment and
structural parameters.” The Econometrics Journal, 21(1), C1-C68.

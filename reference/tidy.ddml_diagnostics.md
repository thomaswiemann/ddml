# Tidy Stacking Diagnostics

Returns a flat data.frame of per-learner stacking diagnostics for all
nuisance equations. Suitable for table creation with `kable()`, `gt()`,
or `modelsummary::datasummary()`.

## Usage

``` r
# S3 method for class 'ddml_diagnostics'
tidy(x, ...)
```

## Arguments

- x:

  An object of class `ddml_diagnostics`.

- ...:

  Currently unused.

## Value

A `data.frame` with columns `equation`, `learner`, `mspe`, `r2`,
`weight` (single base learner) or `weight_<ensemble>` (one column per
ensemble scheme), and optionally `cvc_pval`.

## Examples

``` r
# \donttest{
y <- AE98[, "worked"]
D <- AE98[, "morekids"]
X <- AE98[, c("age","agefst","black","hisp","othrace")]
learners <- list(list(what = ols),
                 list(what = mdl_glmnet))
plm_fit <- ddml_plm(y, D, X,
                    learners = learners,
                    sample_folds = 2, silent = TRUE)
tidy(diagnostics(plm_fit, cvc = TRUE))
#>   equation   learner      mspe         r2 weight_nnls cvc_pval
#> 1      y_X learner_1 0.2437039 0.02233136   0.7592313    0.960
#> 2      y_X learner_2 0.2437542 0.02212965   0.2386643    0.070
#> 3      y_X      nnls 0.2437249 0.02224727          NA       NA
#> 4     D1_X learner_1 0.2178612 0.07992247   0.9966214    0.722
#> 5     D1_X learner_2 0.2178934 0.07978651   0.0000000    0.302
#> 6     D1_X      nnls 0.2178591 0.07993139          NA       NA
# }
```

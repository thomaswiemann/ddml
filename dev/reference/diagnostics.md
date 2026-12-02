# Stacking Diagnostics for DDML Estimators

Computes per-learner diagnostics including out-of-sample mean squared
prediction error (MSPE, or evaluation loss), out-of-sample \\R^2\\ (see
[`crossval`](https://thomaswiemann.com/ddml/dev/reference/crossval.md)),
ensemble weights, and optionally cross-validation with confidence (CVC;
Lei, 2020) p-values for each nuisance equation.

## Usage

``` r
diagnostics(object, cvc = FALSE, bootnum = 500, ...)
```

## Arguments

- object:

  An object of class `ddml`.

- cvc:

  Logical. Compute CVC p-values via multiplier bootstrap? Default
  `FALSE`. CVC tests whether each learner is significantly outperformed
  by the others.

- bootnum:

  Number of bootstrap replications for CVC. Default 500. Ignored when
  `cvc = FALSE`.

- ...:

  Currently unused.

## Value

An object of class `ddml_diagnostics` containing per-equation learner
diagnostics. Use [`print()`](https://rdrr.io/r/base/print.html) for
formatted output or
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) for a flat
data.frame.

## References

Lei J (2020). "Cross-Validation With Confidence." Journal of the
American Statistical Association, 115(532), 1978-1997.

## See also

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
[`ddml()`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`ensemble_weights()`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md),
[`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md),
[`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)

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
diagnostics(plm_fit, cvc = TRUE)
#> Stacking diagnostics: Partially Linear Model 
#> Obs: 5000 
#> 
#>   y_X:
#>    learner   mspe     r2 weight_nnls cvc_pval
#>  learner_1 0.2433 0.0239      0.8232    0.884
#>  learner_2 0.2435 0.0232      0.1752    0.096
#>       nnls 0.2434 0.0237          NA       NA
#> 
#>   D1_X:
#>    learner   mspe     r2 weight_nnls cvc_pval
#>  learner_1 0.2194 0.0752      0.4984    0.054
#>  learner_2 0.2193 0.0756      0.4983    0.966
#>       nnls 0.2194 0.0751          NA       NA
#> 
tidy(diagnostics(plm_fit, cvc = TRUE))
#>   equation   learner      mspe         r2 weight_nnls cvc_pval
#> 1      y_X learner_1 0.2433297 0.02391164   0.8232020    0.922
#> 2      y_X learner_2 0.2434968 0.02324141   0.1752209    0.114
#> 3      y_X      nnls 0.2433719 0.02374235          NA       NA
#> 4     D1_X learner_1 0.2194129 0.07516920   0.4984165    0.040
#> 5     D1_X learner_2 0.2193150 0.07558168   0.4982895    0.954
#> 6     D1_X      nnls 0.2194227 0.07512788          NA       NA
# }
```

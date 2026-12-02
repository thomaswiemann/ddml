# Wrapper for xgboost::xgboost()

Simple wrapper for
[`xgboost::xgboost()`](https://rdrr.io/pkg/xgboost/man/xgboost.html)
with some changes to the default arguments.

## Usage

``` r
mdl_xgboost(y, X, nrounds = 500, nthreads = 1L, verbosity = 0, ...)

# S3 method for class 'mdl_xgboost'
predict(object, newdata = NULL, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The (sparse) feature matrix.

- nrounds:

  Number of boosting iterations / rounds.

  Note that the number of default boosting rounds here is not
  automatically tuned, and different problems will have vastly different
  optimal numbers of boosting rounds.

- nthreads:

  Number of parallel threads to use. If passing zero, will use all CPU
  threads.

- verbosity:

  Verbosity of printing messages. Valid values of 0 (silent), 1
  (warning), 2 (info), and 3 (debug).

- ...:

  Additional arguments passed to
  [`xgboost::xgboost()`](https://rdrr.io/pkg/xgboost/man/xgboost.html)
  or
  [`predict.xgb.Booster`](https://rdrr.io/pkg/xgboost/man/predict.xgb.Booster.html).

- object:

  A fitted `mdl_xgboost` object.

- newdata:

  A (sparse) feature matrix for prediction.

## Value

`mdl_xgboost` returns an object of S3 class `mdl_xgboost` as a simple
mask to the return object of
[`xgboost::xgboost()`](https://rdrr.io/pkg/xgboost/man/xgboost.html).

`predict.mdl_xgboost` returns a numeric vector of predicted values.

## References

Chen T, Guestrin C (2011). "Xgboost: A Scalable Tree Boosting System."
Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge
Discovery and Data Mining, 785-794.

## See also

[`xgboost::xgboost()`](https://rdrr.io/pkg/xgboost/man/xgboost.html)

Other ml_wrapper:
[`mdl_bigGlm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md),
[`mdl_glm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md),
[`mdl_glmnet()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md),
[`mdl_ranger()`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md),
[`ols()`](https://thomaswiemann.com/ddml/dev/reference/ols.md)

## Examples

``` r
X <- matrix(rnorm(150), 50, 3)
xgboost_fit <- mdl_xgboost(rnorm(50), X, nrounds = 1)
class(xgboost_fit)
#> [1] "mdl_xgboost" "xgboost"     "xgb.Booster"
head(predict(xgboost_fit, newdata = X))
#> [1] 0.30877972 0.32531548 0.14543749 0.02506215 0.30877972 0.30877972
```

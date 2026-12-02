# Wrapper for ranger::ranger()

Simple wrapper for
[`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md).
Supports regression (default) and probability forests (set
`probability = TRUE`).

## Usage

``` r
mdl_ranger(y, X, num.threads = 1L, ...)

# S3 method for class 'mdl_ranger'
predict(object, newdata = NULL, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The feature matrix.

- num.threads:

  Number of threads used for tree growing. Default `1L`.

- ...:

  Additional arguments passed to
  [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  or
  [`predict.ranger`](http://imbs-hl.github.io/ranger/reference/predict.ranger.md).

- object:

  A fitted `mdl_ranger` object.

- newdata:

  A feature matrix for prediction.

## Value

`mdl_ranger` returns an object of S3 class `mdl_ranger` as a simple mask
of the return object of
[`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md).

`predict.mdl_ranger` returns a numeric vector of predicted values
(probabilities for probability forests, point predictions for regression
forests).

## References

Wright M N, Ziegler A (2017). "ranger: A fast implementation of random
forests for high dimensional data in C++ and R." Journal of Statistical
Software 77(1), 1-17.

## See also

[`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md)

Other ml_wrapper:
[`mdl_bigGlm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md),
[`mdl_glm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md),
[`mdl_glmnet()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md),
[`mdl_xgboost()`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md),
[`ols()`](https://thomaswiemann.com/ddml/dev/reference/ols.md)

## Examples

``` r
X <- matrix(rnorm(1000), 100, 10)
ranger_fit <- mdl_ranger(rnorm(100), X)
class(ranger_fit)
#> [1] "mdl_ranger" "ranger"    
head(predict(ranger_fit, newdata = X))
#> [1] -0.3351522 -0.2322522 -0.6406835 -0.2268025 -0.9935481 -0.4988096
```

# Wrapper for glmnet::bigGlm()

Simple wrapper for
[`glmnet::bigGlm()`](https://glmnet.stanford.edu/reference/bigGlm.html),
designed for sparse matrices.

## Usage

``` r
mdl_bigGlm(y, X, ...)

# S3 method for class 'mdl_bigGlm'
predict(object, newdata = NULL, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The (sparse) feature matrix.

- ...:

  Additional arguments passed to
  [`glmnet::bigGlm()`](https://glmnet.stanford.edu/reference/bigGlm.html)
  (unused by `predict.mdl_bigGlm`).

- object:

  A fitted `mdl_bigGlm` object.

- newdata:

  A (sparse) feature matrix for prediction.

## Value

`mdl_bigGlm` returns an object of S3 class `mdl_bigGlm`.

`predict.mdl_bigGlm` returns a numeric vector of predicted values.

## See also

[`glmnet::bigGlm()`](https://glmnet.stanford.edu/reference/bigGlm.html)

Other ml_wrapper:
[`mdl_glm()`](https://thomaswiemann.com/ddml/reference/mdl_glm.md),
[`mdl_glmnet()`](https://thomaswiemann.com/ddml/reference/mdl_glmnet.md),
[`mdl_ranger()`](https://thomaswiemann.com/ddml/reference/mdl_ranger.md),
[`mdl_xgboost()`](https://thomaswiemann.com/ddml/reference/mdl_xgboost.md),
[`ols()`](https://thomaswiemann.com/ddml/reference/ols.md)

## Examples

``` r
X <- matrix(rnorm(1000), 100, 10)
bigglm_fit <- mdl_bigGlm(rnorm(100), X)
class(bigglm_fit)
#> [1] "mdl_bigGlm" "list"      
head(predict(bigglm_fit, newdata = X))
#> [1] -0.3188268  0.5269979  0.1448586 -1.0258678 -0.3104363 -0.1916211
```

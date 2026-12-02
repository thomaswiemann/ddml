# Wrapper for glmnet::glmnet()

Simple wrapper for
[`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html)
and
[`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html).

## Usage

``` r
mdl_glmnet(y, X, cv = TRUE, ...)

# S3 method for class 'mdl_glmnet'
predict(object, newdata = NULL, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The (sparse) feature matrix.

- cv:

  Boolean to indicate use of lasso with cross-validated penalty.

- ...:

  Additional arguments passed to
  [`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html),
  [`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html),
  or
  [`predict.glmnet`](https://glmnet.stanford.edu/reference/predict.glmnet.html).

- object:

  A fitted `mdl_glmnet` object.

- newdata:

  A (sparse) feature matrix for prediction.

## Value

`mdl_glmnet` returns an object of S3 class `mdl_glmnet` as a simple mask
of the return object of
[`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html)
or
[`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html).

`predict.mdl_glmnet` returns a numeric matrix of predicted values.

## References

Friedman J, Hastie T, Tibshirani R (2010). "Regularization Paths for
Generalized Linear Models via Coordinate Descent." Journal of
Statistical Software, 33(1), 1-22.

Simon N, Friedman J, Hastie T, Tibshirani R (2011). "Regularization
Paths for Cox's Proportional Hazards Model via Coordinate Descent."
Journal of Statistical Software, 39(5), 1-13.

## See also

[`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html),[`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html)

Other ml_wrapper:
[`mdl_bigGlm()`](https://thomaswiemann.com/ddml/reference/mdl_bigGlm.md),
[`mdl_glm()`](https://thomaswiemann.com/ddml/reference/mdl_glm.md),
[`mdl_ranger()`](https://thomaswiemann.com/ddml/reference/mdl_ranger.md),
[`mdl_xgboost()`](https://thomaswiemann.com/ddml/reference/mdl_xgboost.md),
[`ols()`](https://thomaswiemann.com/ddml/reference/ols.md)

## Examples

``` r
X <- matrix(rnorm(1000), 100, 10)
glmnet_fit <- mdl_glmnet(rnorm(100), X)
class(glmnet_fit)
#> [1] "mdl_glmnet" "cv.glmnet" 
head(predict(glmnet_fit, newdata = X))
#>      s=0.06174453
#> [1,]   -0.3093533
#> [2,]    0.3133955
#> [3,]   -0.1756139
#> [4,]    0.2719398
#> [5,]   -0.1509730
#> [6,]   -0.3728769
```

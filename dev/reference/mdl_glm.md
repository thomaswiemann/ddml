# Wrapper for stats::glm()

Simple wrapper for [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

## Usage

``` r
mdl_glm(y, X, ...)

# S3 method for class 'mdl_glm'
predict(object, newdata, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The feature matrix.

- ...:

  Additional arguments passed to
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) or
  [`predict.glm`](https://rdrr.io/r/stats/predict.glm.html).

- object:

  A fitted `mdl_glm` object.

- newdata:

  A feature matrix for prediction.

## Value

`mdl_glm` returns an object of S3 class `mdl_glm` as a simple mask of
the return object of [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

`predict.mdl_glm` returns a numeric vector of predicted response values.

## See also

[`stats::glm()`](https://rdrr.io/r/stats/glm.html)

Other ml_wrapper:
[`mdl_bigGlm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md),
[`mdl_glmnet()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md),
[`mdl_ranger()`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md),
[`mdl_xgboost()`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md),
[`ols()`](https://thomaswiemann.com/ddml/dev/reference/ols.md)

## Examples

``` r
X <- matrix(rnorm(1000), 100, 10)
glm_fit <- mdl_glm(sample(0:1, 100, replace = TRUE), X, family = binomial())
class(glm_fit)
#> [1] "mdl_glm" "glm"     "lm"     
head(predict(glm_fit, newdata = X))
#>         1         2         3         4         5         6 
#> 0.5515379 0.6374277 0.3644381 0.3722359 0.4613378 0.6301760 
```

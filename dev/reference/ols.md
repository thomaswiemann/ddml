# Ordinary Least Squares

Simple implementation of ordinary least squares that computes with
sparse feature matrices.

## Usage

``` r
ols(y, X, const = TRUE, w = NULL)

# S3 method for class 'ols'
predict(object, newdata = NULL, ...)
```

## Arguments

- y:

  The outcome variable.

- X:

  The feature matrix.

- const:

  Boolean equal to `TRUE` if a constant should be included.

- w:

  A vector of weights for weighted least squares.

- object:

  A fitted `ols` object.

- newdata:

  A feature matrix for prediction. If `NULL`, returns fitted values from
  the training data.

- ...:

  Currently unused.

## Value

`ols` returns an object of S3 class `ols`. An object of class `ols` is a
list containing the following components:

- `coef`:

  A vector with the regression coefficients.

- `y`, `X`, `const`, `w`:

  Pass-through of the user-provided arguments. See above.

`predict.ols` returns a numeric matrix of predicted values.

## See also

Other ml_wrapper:
[`mdl_bigGlm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_bigGlm.md),
[`mdl_glm()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md),
[`mdl_glmnet()`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md),
[`mdl_ranger()`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md),
[`mdl_xgboost()`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md)

## Examples

``` r
X <- matrix(rnorm(200), 100, 2)
ols_fit <- ols(rnorm(100), X, const = TRUE)
ols_fit$coef
#>              [,1]
#> [1,] -0.004178529
#> [2,]  0.099654545
#> [3,]  0.185989832
head(predict(ols_fit, newdata = X))
#>            [,1]
#> [1,] -0.2269581
#> [2,] -0.1285641
#> [3,] -0.1268234
#> [4,]  0.1855725
#> [5,]  0.1712236
#> [6,] -0.2445773
```

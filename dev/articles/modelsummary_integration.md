# Integration with modelsummary and broom

## Introduction

`ddml` implements
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) methods
(re-exported from `generics`) for `ddml`, `ddml_rep`, and
`ddml_diagnostics` objects. These methods return standard data frames
for programmatic extraction and integrate directly with regression-table
packages such as `modelsummary`.

``` r

library(ddml)
library(broom)
library(modelsummary)
set.seed(351789)
```

## Baseline Setup

We draw a 1,000-observation subsample from `AE98` and compare OLS
against a partially linear model (`ddml_plm`) estimated with two
stacking schemes:

``` r

sub_idx <- sample(seq_len(nrow(AE98)), 1000)
y <- AE98[sub_idx, "worked"]
D <- AE98[sub_idx, "morekids"]
X <- AE98[sub_idx, c("age", "agefst", "black", "hisp", "othrace", "educ")]

ols_fit <- lm(y ~ D + X)

ddml_fit <- ddml_plm(
  y = y, D = D, X = X,
  learners = list(
    list(what = ols),
    list(what = mdl_glmnet)
  ),
  ensemble_type = c("nnls", "singlebest"),
  shortstack = TRUE,
  sample_folds = 5,
  silent = TRUE
)
```

## `tidy()` and `glance()`

### `tidy()` for Coefficient Estimates

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns
estimates, standard errors, test statistics, and p-values in a
`data.frame`. By default,
[`tidy.ddml()`](https://thomaswiemann.com/ddml/dev/reference/tidy.ddml.md)
reports the first fitted ensemble (`ensemble_idx = 1`); set
`ensemble_idx = NULL` to stack all fitted ensemble types:

``` r

tidy(ols_fit)
#> # A tibble: 8 × 5
#>   term        estimate std.error statistic       p.value
#>   <chr>          <dbl>     <dbl>     <dbl>         <dbl>
#> 1 (Intercept)   0.108    0.150       0.719 0.472        
#> 2 D            -0.189    0.0326     -5.79  0.00000000965
#> 3 Xage          0.0280   0.00493     5.67  0.0000000186 
#> 4 Xagefst      -0.0285   0.00642    -4.44  0.0000101    
#> 5 Xblack        0.256    0.0629      4.08  0.0000495    
#> 6 Xhisp         0.0679   0.0992      0.684 0.494        
#> 7 Xothrace      0.127    0.0910      1.40  0.162        
#> 8 Xeduc         0.0187   0.00685     2.73  0.00651

tidy(ddml_fit, ensemble_idx = 1)
#>          term     estimate  std.error  statistic      p.value ensemble_type
#> 1          D1 -0.185180119 0.03225768 -5.7406520 9.431272e-09          nnls
#> 2 (Intercept)  0.003856843 0.01530052  0.2520726 8.009849e-01          nnls
```

Confidence intervals and uniform bands can be requested via
`conf.int = TRUE` (and `uniform = TRUE`):

``` r

tidy(ddml_fit, ensemble_idx = 2, conf.int = TRUE)
#>          term     estimate  std.error   statistic      p.value ensemble_type
#> 1          D1 -0.185701288 0.03222096 -5.76336967 8.245093e-09    singlebest
#> 2 (Intercept) -0.001076671 0.01530238 -0.07035975 9.439073e-01    singlebest
#>      conf.low   conf.high
#> 1 -0.24885320 -0.12254937
#> 2 -0.03106878  0.02891544
```

### `glance()` for Model Metadata

[`glance()`](https://generics.r-lib.org/reference/glance.html) returns a
single-row summary with observation count, sample-splitting
configuration, and estimator metadata:

``` r

glance(ddml_fit)
#>   nobs sample_folds shortstack    ensemble_type model_type
#> 1 1000            5       TRUE nnls, singlebest   ddml_plm
#>           estimator_name
#> 1 Partially Linear Model
```

## Regression Tables with `modelsummary`

Because `ddml` objects implement
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html), they can
be passed directly to `modelsummary::msummary()` alongside `lm`, `glm`,
or [`AER::ivreg`](https://rdrr.io/pkg/AER/man/ivreg.html) fits:

``` r

model_list <- list(
  "OLS" = ols_fit,
  "DDML (NNLS)" = as.list(ddml_fit)[["nnls"]]
)

msummary(model_list,
         stars = TRUE,
         coef_rename = c("D" = "Treatment (D)"),
         gof_omit = "AIC|BIC|Log.Lik.|F|RMSE")
```

[TABLE]

### Splitting Multi-Ensemble Fits with `as.list()`

When multiple `ensemble_type` values are estimated in a single call,
[`as.list()`](https://rdrr.io/r/base/list.html) splits the `ddml` object
into a named list of single-ensemble `ddml` objects — one column per
ensemble scheme:

``` r

ensemble_list <- as.list(ddml_fit)
names(ensemble_list)
#> [1] "nnls"       "singlebest"

tidy(ensemble_list[["nnls"]])
#>          term     estimate  std.error  statistic      p.value ensemble_type
#> 1          D1 -0.185180119 0.03225768 -5.7406520 9.431272e-09          nnls
#> 2 (Intercept)  0.003856843 0.01530052  0.2520726 8.009849e-01          nnls
tidy(ensemble_list[["singlebest"]])
#>          term     estimate  std.error   statistic      p.value ensemble_type
#> 1          D1 -0.185701288 0.03222096 -5.76336967 8.245093e-09    singlebest
#> 2 (Intercept) -0.001076671 0.01530238 -0.07035975 9.439073e-01    singlebest
```

``` r

msummary(
  c(list("OLS" = ols_fit), as.list(ddml_fit)),
  stars = TRUE,
  coef_rename = c("D" = "Treatment (D)"),
  gof_omit = "AIC|BIC|Log.Lik.|F|RMSE"
)
```

[TABLE]

## Repeated Resampling Support

`ddml_rep` objects returned by
[`ddml_replicate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_replicate.md)
provide matching
[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`glance()`](https://generics.r-lib.org/reference/glance.html), and
[`as.list()`](https://rdrr.io/r/base/list.html) methods:

``` r

repl_fit <- ddml_replicate(
  ddml_plm,
  y = y, D = D, X = X,
  learners = list(
    list(what = ols),
    list(what = mdl_glmnet)
  ),
  ensemble_type = c("nnls", "singlebest"),
  shortstack = TRUE,
  resamples = 3,
  sample_folds = 5,
  silent = TRUE
)

tidy(repl_fit)
#>          term     estimate  std.error statistic      p.value ensemble_type
#> 1          D1 -0.187474432 0.03228277 -5.807260 6.350364e-09          nnls
#> 2 (Intercept)  0.003413114 0.01523759  0.223993 8.227627e-01          nnls
#>   aggregation
#> 1      median
#> 2      median

msummary(list("Single Split" = as.list(ddml_fit)[["nnls"]],
              "Repeated (3x)" = as.list(repl_fit)[["nnls"]]),
         stars = TRUE)
```

[TABLE]

``` r

msummary(as.list(repl_fit), stars = TRUE)
```

[TABLE]

## Stacking Diagnostics Tables

`tidy(diagnostics(fit))` flattens learner-level MSPE, out-of-sample
$`R^2`$, stacking weights, and optional CVC p-values across equations
into a single `data.frame`:

``` r

diag_fit <- diagnostics(ddml_fit)
head(tidy(diag_fit), 5)
#>   equation    learner      mspe         r2 weight_nnls weight_singlebest
#> 1      y_X  learner_1 0.2413624 0.02797211   0.4186534                 0
#> 2      y_X  learner_2 0.2413187 0.02814819   0.5734605                 1
#> 3      y_X       nnls 0.2412722 0.02833565          NA                NA
#> 4      y_X singlebest 0.2413187 0.02814819          NA                NA
#> 5     D1_X  learner_1 0.2206689 0.05419655   0.7208025                 1
```

## LaTeX Export

Set `output = "latex"` (or a `.tex` path) in `msummary()` to export
LaTeX tables:

``` r

msummary(c(list("OLS" = ols_fit), as.list(ddml_fit)),
         output = "latex",
         stars = TRUE,
         title = "Treatment Effect Estimates",
         gof_omit = "AIC|BIC|Log.Lik.|F|RMSE")

msummary(c(list("OLS" = ols_fit), as.list(ddml_fit)),
         output = "tables/estimates.tex",
         stars = TRUE)
```

For diagnostics tables, format `tidy(diagnostics(ddml_fit))` with
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) or
`kableExtra`:

``` r

library(kableExtra)
tidy(diagnostics(ddml_fit)) |>
  kbl(format = "latex", booktabs = TRUE, digits = 4,
      caption = "Base Learner Performance") |>
  kable_styling(latex_options = "hold_position") |>
  save_kable("tables/diagnostics.tex")
```

## References

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). “Model averaging
and double machine learning.” *Journal of Applied Econometrics*, 40(3):
249-269.

Arel-Bundock V (2022). “modelsummary: Data and Model Summaries in R.”
*Journal of Statistical Software*, 103(1), 1-23.

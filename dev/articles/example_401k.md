# Example on the Effect of 401k Participation

## Introduction

This article illustrates key features of `ddml` by estimating the effect
of 401k participation on retirement savings. In particular, the example
showcases the following features:

- Estimation using a single machine learner
- Estimation using multiple machine learners via short-stacking
- Estimation using multiple machine learners *and* different sets of
  control variables
- Estimation using different sets of machine learners for continuous and
  binary outcome and treatment variables

After introduction of the data, the article illustrates each above
feature in turn.

``` r

library(ddml)
set.seed(2410072)
```

## Data Construction

The 401K data considered here is from the Survey of Income and Program
Participation (SIPP) from the year 1991. We use the data taken from the
application in [Chernozhukov et
al. (2018)](https://doi.org/10.1111/ectj.12097).

``` r

SIPP91 <- readRDS("data/SIPP91.rds")
```

The endogenous variable of interest is an indicator equal to 1 if the
person participates in a 401k. We are interested in estimating its
effect on net financial assets and control for various individual
characteristics (e.g., age and income).

``` r

nobs <- nrow(SIPP91)
y <- as.matrix(SIPP91$net_tfa)
D <- as.matrix(SIPP91$p401)
X <- as.matrix(SIPP91[, c("age", "inc", "educ", "fsize",
                      "marr", "twoearn", "db", "pira", "hown")])
```

## Estimation using a Single Machine Learner

The simplest Double/Debiased Machine Learning estimator for the causal
effect of 401k participation on financial assets considers a single
machine learner to (nonparametrically) control for individual
characteristics. We consider gradient boosting in the code snippet below
(see
[`?ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md)
and
[`?mdl_xgboost`](https://thomaswiemann.com/ddml/dev/reference/mdl_xgboost.md)
for details).

A comparison with a simple multiple linear regression estimate indicates
a difference in the point estimates of about 1.5 standard errors,
suggesting that there are at least some non-linearities present in the
data.

``` r

# PLM with gradient boosting
xgboost_fit <- ddml_plm(y = y, D = D, X = X,
                        learners = list(what = mdl_xgboost,
                                        args = list(nrounds = 50)),
                        sample_folds = 5,
                        silent = TRUE)
summary(xgboost_fit)
#> DDML estimation: Partially Linear Model 
#> Obs: 9915   Folds: 5
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1             13916       1544    9.01   <2e-16 ***
#> (Intercept)     -541        636   -0.85      0.4    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Comparison to multiple linear regression
lm_fit <- lm(y ~ D + X)
summary(lm_fit)
#> 
#> Call:
#> lm(formula = y ~ D + X)
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -507235  -17014   -2134   10406 1430000 
#> 
#> Coefficients:
#>               Estimate Std. Error t value Pr(>|t|)    
#> (Intercept) -3.343e+04  4.265e+03  -7.837  5.1e-15 ***
#> D            1.160e+04  1.345e+03   8.624  < 2e-16 ***
#> Xage         6.351e+02  5.938e+01  10.696  < 2e-16 ***
#> Xinc         9.143e-01  3.015e-02  30.330  < 2e-16 ***
#> Xeduc       -6.190e+02  2.278e+02  -2.717 0.006597 ** 
#> Xfsize      -1.007e+03  4.487e+02  -2.245 0.024776 *  
#> Xmarr        9.172e+02  1.791e+03   0.512 0.608532    
#> Xtwoearn    -1.936e+04  1.572e+03 -12.312  < 2e-16 ***
#> Xdb         -4.915e+03  1.335e+03  -3.683 0.000232 ***
#> Xpira        2.892e+04  1.464e+03  19.748  < 2e-16 ***
#> Xhown        8.830e+02  1.320e+03   0.669 0.503420    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Residual standard error: 55580 on 9904 degrees of freedom
#> Multiple R-squared:  0.2352, Adjusted R-squared:  0.2344 
#> F-statistic: 304.6 on 10 and 9904 DF,  p-value: < 2.2e-16
```

## Estimation using Multiple Machine Learners

Instead of considering just a single – and possibly ill-tuned – machine
learner to control for covariates, it is often helpful to combine a
diverse set of learners. The code snippet below considers a set of six
learners (see
[`?ols`](https://thomaswiemann.com/ddml/dev/reference/ols.md),
[`?mdl_glmnet`](https://thomaswiemann.com/ddml/dev/reference/mdl_glmnet.md),
[`?mdl_ranger`](https://thomaswiemann.com/ddml/dev/reference/mdl_ranger.md)
for details). The learners are combined to minimize out-of-sample mean
square prediction error in the reduced form of the outcome and the
endogenous variable on the controls, respectively. To reduce the
computational burden, we consider short-stacking (see also
`vignette("stacking")`).

The estimate is nearly identical to the estimate using just gradient
boosting.

``` r

# Specify set of learners
learners <- list(list(what = ols),
                 list(what = mdl_glmnet),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 4)),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 8)),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 50)),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 150)))

# PLM with short-stacking
stacking_fit <- ddml_plm(y = y, D = D, X = X,
                         learners = learners,
                         ensemble_type = "nnls",
                         sample_folds = 5,
                         shortstack = TRUE,
                         silent = TRUE)
summary(stacking_fit)
#> DDML estimation: Partially Linear Model 
#> Obs: 9915   Folds: 5  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1             13602       1549    8.78   <2e-16 ***
#> (Intercept)    -1458        538   -2.71   0.0067 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

To better understand which machine learners contribute to the final
estimate, we can inspect the stacking diagnostics. The weights show that
random forests contribute the most in both reduced forms, followed by
linear regression, while lasso and gradient boosting receive little or
zero weight.

``` r

diagnostics(stacking_fit)
#> Stacking diagnostics: Partially Linear Model 
#> Obs: 9915 
#> 
#>   y_X:
#>    learner       mspe      r2 weight_nnls
#>  learner_1 3118239018  0.2273      0.2394
#>  learner_2 3118343935  0.2273      0.0000
#>  learner_3 3025768737  0.2503      0.1096
#>  learner_4 2926464999  0.2749      0.7020
#>  learner_5 3700513325  0.0831      0.0383
#>  learner_6 4039541400 -0.0009      0.0000
#>       nnls 2903727573  0.2805          NA
#> 
#>   D1_X:
#>    learner   mspe      r2 weight_nnls
#>  learner_1 0.1725  0.1073      0.2865
#>  learner_2 0.1725  0.1073      0.0000
#>  learner_3 0.1719  0.1102      0.1720
#>  learner_4 0.1714  0.1131      0.5387
#>  learner_5 0.1855  0.0397      0.0164
#>  learner_6 0.2047 -0.0591      0.0000
#>       nnls 0.1709  0.1154          NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

## Estimation with Different Sets of Control Variables

The large weight assigned to random forests suggests that
non-linearities and potential interactions may be important. While
random forests and gradient boosting adaptively constructs such
non-linearities, linear methods such as the lasso need to pre-specify
these variables to capture more complex patterns in the data. A better
set of machine learners to consider would thus consider different sets
of variables for different machine learners:

- linear regression and lasso with an extended set of control variables
- random forests and gradient boosting with the original set of control
  variables

We extend the control variables using a simple third-order polynomial
expansion of the non-binary control variables (with interactions). These
are combined with the original control variables. In addition, we
construct two sets of indices that reference the two sets of controls.

``` r

X_series <- poly(X[, c("age", "inc", "educ", "fsize")], degree = 3)
X_c <- cbind(X, X_series)
X_baseline <- 1:dim(X)[2] # baseline variables and indicators
X_extended <- 5:dim(X_c)[2] # indicators & series expansion
```

`ddml` supports passing different sets of control variables to different
base learners via the `assign_X` argument, which includes the
column-indices corresponding to the desired variables of the control
matrix.

``` r

# Specify base learners with different sets of controls
learners <- list(list(what = ols,
                      assign_X = X_baseline),
                 list(what = ols,
                      assign_X = X_extended),
                 list(what = mdl_glmnet,
                      assign_X = X_extended),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 4),
                      assign_X = X_baseline),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 8),
                      assign_X = X_baseline),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 50),
                      assign_X = X_baseline),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 150),
                      assign_X = X_baseline))

# PLM with short-stacking
stacking_fit <- ddml_plm(y = y, D = D, X = X_c,
                         learners = learners,
                         ensemble_type = "nnls",
                         sample_folds = 5,
                         shortstack = TRUE,
                         silent = TRUE)
summary(stacking_fit)
#> DDML estimation: Partially Linear Model 
#> Obs: 9915   Folds: 5  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1             13986       1473    9.49   <2e-16 ***
#> (Intercept)    -1084        534   -2.03    0.042 *  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

To assess whether the additional effort in expanding the control
variables had an effect on the composition of the reduced form
estimates, we can again inspect the stacking diagnostics. In the outcome
reduced form, the new base learner combining lasso with the polynomial
expansion receives the largest weight, followed by the random forest
estimators; in the treatment reduced form, random forests and OLS with
the polynomial expansion receive the largest weights.

``` r

diagnostics(stacking_fit)
#> Stacking diagnostics: Partially Linear Model 
#> Obs: 9915 
#> 
#>   y_X:
#>    learner       mspe      r2 weight_nnls
#>  learner_1 3126964015  0.2253      0.0000
#>  learner_2 2925677868  0.2751      0.0000
#>  learner_3 2880664167  0.2863      0.6750
#>  learner_4 3031506856  0.2489      0.1684
#>  learner_5 2964186562  0.2656      0.1441
#>  learner_6 3768202498  0.0664      0.0734
#>  learner_7 4207977710 -0.0426      0.0000
#>       nnls 2854386881  0.2928          NA
#> 
#>   D1_X:
#>    learner   mspe      r2 weight_nnls
#>  learner_1 0.1726  0.1068      0.0960
#>  learner_2 0.1716  0.1119      0.3013
#>  learner_3 0.1714  0.1130      0.0403
#>  learner_4 0.1718  0.1106      0.0950
#>  learner_5 0.1711  0.1146      0.4026
#>  learner_6 0.1832  0.0516      0.0418
#>  learner_7 0.2018 -0.0446      0.0307
#>       nnls 0.1705  0.1175          NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

## Estimation with Continuous and Binary Outcome and Treatment Variables

Thus far, we have considered the same set of base learners for the
reduced form of the outcome on controls and the reduced form of the
endogenous variable on the controls. In contrast to net financial assets
which is (approximately) continuous, participating in a 401k is a binary
indicator. It may thus be sensible to consider reduced form estimators
with support on the unit-interval for the latter reduced form. For
example, we could consider logistic regression instead of linear
regression.

Equipped with the included `mdl_glm` wrapper for generalized linear
models (see also
[`?mdl_glm`](https://thomaswiemann.com/ddml/dev/reference/mdl_glm.md)),
we now specify a second set of base-learners for the reduced form of the
binary endogenous variable of interest on the controls. As in the
previous section, we consider different sets of control variables as
well. When estimating the Double/Debiased Machine Learning estimator, we
pass the second set of base learners via the `learners_DX` argument.

``` r

# Specify an additional set of learners for the reduced form E[D|X]
learners_DX <- list(list(what = mdl_glm,
                         args = list(family = "binomial"),
                      assign_X = X_baseline),
                 list(what = mdl_glm,
                         args = list(family = "binomial"),
                      assign_X = X_extended),
                 list(what = mdl_glmnet,
                      args = list(family = "binomial"),
                      assign_X = X_extended),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 4),
                      assign_X = X_baseline),
                 list(what = mdl_ranger,
                      args = list(num.trees = 100,
                                  max.depth = 8),
                      assign_X = X_baseline),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 50),
                      assign_X = X_baseline),
                 list(what = mdl_xgboost,
                      args = list(nrounds = 150),
                      assign_X = X_baseline))

# PLM with short-stacking and different sets of learners
stacking_fit <- ddml_plm(y = y, D = D, X = X_c,
                         learners = learners,
                         learners_DX = learners_DX,
                         ensemble_type = "nnls",
                         sample_folds = 5,
                         shortstack = TRUE,
                         silent = TRUE)
summary(stacking_fit)
#> DDML estimation: Partially Linear Model 
#> Obs: 9915   Folds: 5  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1             13784       1493    9.23   <2e-16 ***
#> (Intercept)     -790        530   -1.49     0.14    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Inspecting the stacking diagnostics shows that in the treatment reduced
form, random forests and logistic regression with the polynomial
expansion receive the vast majority of the weight, and the resulting
point estimate remains very close to the linear-probability
specification above:

``` r

diagnostics(stacking_fit)
#> Stacking diagnostics: Partially Linear Model 
#> Obs: 9915 
#> 
#>   y_X:
#>    learner       mspe      r2 weight_nnls
#>  learner_1 3136388071  0.2228      0.0000
#>  learner_2 2868248126  0.2893      0.5410
#>  learner_3 2890623998  0.2837      0.0000
#>  learner_4 3040238105  0.2466      0.0000
#>  learner_5 2882946894  0.2856      0.4263
#>  learner_6 3665921164  0.0916      0.0766
#>  learner_7 4127279298 -0.0227      0.0000
#>       nnls 2818188256  0.3017          NA
#> 
#>   D1_X:
#>    learner   mspe      r2 weight_nnls
#>  learner_1 0.1737  0.1012      0.0570
#>  learner_2 0.1720  0.1100      0.2615
#>  learner_3 0.1717  0.1116      0.0194
#>  learner_4 0.1720  0.1102      0.0000
#>  learner_5 0.1709  0.1159      0.6376
#>  learner_6 0.1847  0.0444      0.0271
#>  learner_7 0.2026 -0.0485      0.0000
#>       nnls 0.1706  0.1174          NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

## Refitting with Stored Cross-Fitted Predictions

Cross-fitting multiple machine learners can be computationally
expensive. To evaluate an alternative ensemble scheme such as
`singlebest` after fitting `stacking_fit` with `nnls`, pass the stored
cross-fitted predictions and sample splits via `fitted` and `splits` to
skip refitting the base learners:

``` r

stacking_refit <- ddml_plm(
  y = y, D = D, X = X_c,
  learners = learners,
  learners_DX = learners_DX,
  ensemble_type = "singlebest",
  sample_folds = 5,
  fitted = stacking_fit$fitted, # Pass the predictions directly
  splits = stacking_fit$splits, # Pass the splits used directly
  silent = TRUE
)
summary(stacking_refit)
#> DDML estimation: Partially Linear Model 
#> Obs: 9915   Folds: 5
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1           13975.4     1507.1    9.27   <2e-16 ***
#> (Intercept)     78.3      534.8    0.15     0.88    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Bonus: Instrumental Variable Estimation

Instead of considering the partially linear regression model, we may
also be interested in an instrumental variable approach. A commonly used
instrument for participation in a 401k is 401k *eligibility*.

The below code-snippet estimates the partially linear IV model using the
two sets of machine learners introduced in previous sections. Because
the instrument is binary, we use the generalized linear models to
estimate the reduced form of 401k eligibility on the controls.

``` r

# 401k eligibility as the instrument
Z <- as.matrix(SIPP91$e401)

# PLIV with short-stacking and different sets of learners
stacking_IV_fit <- ddml_pliv(y = y, D = D, Z = Z, X = X_c,
                         learners = learners,
                         learners_DX = learners_DX,
                         learners_ZX = learners_DX,
                         ensemble_type = "nnls",
                         sample_folds = 5,
                         shortstack = TRUE,
                         silent = TRUE)
summary(stacking_IV_fit)
#> DDML estimation: Partially Linear IV Model 
#> Obs: 9915   Folds: 5  Stacking: short-stack
#> 
#>             Estimate Std. Error z value Pr(>|z|)    
#> D1             12860       1915    6.72  1.9e-11 ***
#> (Intercept)     -856        532   -1.61     0.11    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

The stacking diagnostics for the IV model:

``` r

diagnostics(stacking_IV_fit)
#> Stacking diagnostics: Partially Linear IV Model 
#> Obs: 9915 
#> 
#>   y_X:
#>    learner       mspe      r2 weight_nnls
#>  learner_1 3120300741  0.2267      0.0000
#>  learner_2 2877015705  0.2870      0.0000
#>  learner_3 2853698426  0.2928      0.7159
#>  learner_4 3039884887  0.2466      0.0000
#>  learner_5 2929687687  0.2739      0.2931
#>  learner_6 3732725671  0.0749      0.0411
#>  learner_7 4077586807 -0.0105      0.0000
#>       nnls 2831996765  0.2982          NA
#> 
#>   D1_X:
#>    learner   mspe      r2 weight_nnls
#>  learner_1 0.1734  0.1026      0.0416
#>  learner_2 0.1715  0.1126      0.2481
#>  learner_3 0.1712  0.1141      0.2029
#>  learner_4 0.1719  0.1105      0.0007
#>  learner_5 0.1711  0.1148      0.4864
#>  learner_6 0.1849  0.0433      0.0170
#>  learner_7 0.2035 -0.0530      0.0087
#>       nnls 0.1705  0.1178          NA
#> 
#>   Z1_X:
#>    learner   mspe      r2 weight_nnls
#>  learner_1 0.2011  0.1386      0.0000
#>  learner_2 0.1970  0.1561      0.2654
#>  learner_3 0.1968  0.1572      0.1749
#>  learner_4 0.1978  0.1527      0.0000
#>  learner_5 0.1964  0.1589      0.5580
#>  learner_6 0.2119  0.0925      0.0052
#>  learner_7 0.2337 -0.0008      0.0000
#>       nnls 0.1957  0.1619          NA
#> 
#> Note: Ensemble MSPE and R2 for short-stacking rely on full-sample weights
#>        and represent in-sample fit over cross-fitted base predictions.
```

## References

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). “Double/debiased machine learning for treatment and
structural parameters.” The Econometrics Journal, 21(1), C1-C68.

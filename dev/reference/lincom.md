# Linear Combinations of DDML Coefficients

Computes linear combinations \\R^\top\hat\theta\\ of DDML coefficient
estimates.

## Usage

``` r
lincom(fit, R, ...)

# S3 method for class 'ddml'
lincom(fit, R, fit_idx = NULL, labels = NULL, inf_func_R = NULL, ...)

# S3 method for class 'ddml_rep'
lincom(fit, R, fit_idx = NULL, labels = NULL, inf_func_R = NULL, ...)

# S3 method for class 'lincom'
print(x, ...)

# S3 method for class 'lincom_rep'
print(x, ...)
```

## Arguments

- fit:

  A `ddml` or `ddml_rep` object.

- R:

  A \\(p \times q)\\ contrast matrix (each column defines one linear
  combination), or a weight list returned by
  [`lincom_weights_did`](https://thomaswiemann.com/ddml/dev/reference/lincom_weights_did.md).

- ...:

  Additional arguments passed to methods.

- fit_idx:

  Integer index of the fit to use, or `NULL` (default) for all ensemble
  types. When `NULL`, the output carries all ensembles from the parent
  fit.

- labels:

  Optional character vector of length \\q\\ naming the linear
  combinations. Defaults to column names of `R`, or `"lc1"`, `"lc2"`,
  etc.

- inf_func_R:

  An optional \\(n \times p \times q)\\ array of influence functions
  \\\hat\Psi\_{R,i}\\ for an estimated contrast matrix \\\hat{R}\\.
  Slice `[,,k]` contains the influence functions for column \\k\\ of
  \\\hat{R}\\. When `NULL` (default), \\R\\ is treated as fixed.

- x:

  A `lincom` or `lincom_rep` object.

## Value

An object of class `"lincom"` (inheriting from `"ral"`) for `ddml`
input, or `"lincom_rep"` (inheriting from `"ral_rep"`) for `ddml_rep`
input.

## Details

Let \\n\\ denote the sample size and \\\hat\theta\\ the
\\p\\-dimensional parameter estimate from `fit` with estimated influence
function \\\hat\phi\_{\theta,i} \equiv \hat\phi_i\\ (see
[`ral`](https://thomaswiemann.com/ddml/dev/reference/ral.md)). For a
fixed \\(p \times q)\\ contrast matrix \\R\\, the linear combination is
\\\hat\gamma = R^\top\hat\theta\\ with estimated influence function
\\\hat\phi\_{\gamma,i} = R^\top\hat\phi\_{\theta,i}\\.

When the contrast matrix \\\hat{R}\\ is itself estimated (\\\hat\gamma =
\hat{R}^\top\hat\theta\\), a delta-method expansion accounts for
estimation uncertainty in \\\hat{R}\\. Writing \\\hat\Psi\_{R,i}\\ for
the \\(p \times q)\\ matrix of influence functions of \\\hat{R}\\ at
observation \\i\\ (slice `[i, , ]` of `inf_func_R`),

\$\$\hat\phi\_{\gamma,i} = \hat{R}^\top \hat\phi\_{\theta,i} +
\hat\Psi\_{R,i}^\top \hat\theta.\$\$

Deletion diagnostics (`hatvalues` and `dfbeta`) are propagated when
available; see
[`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)
and
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md)
for HC3 inference.

The resulting `lincom` object inherits from `ral` and supports all
standard inference methods: `vcov`, `confint`, `summary`, `tidy`,
`dfbeta`, and `hatvalues`. For `ddml_rep` objects, `lincom` returns a
`lincom_rep` inheriting from `ral_rep`.

## References

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). "Double/debiased machine learning for treatment and
structural parameters." The Econometrics Journal, 21(1), C1-C68.

## See also

[`lincom_weights_did`](https://thomaswiemann.com/ddml/dev/reference/lincom_weights_did.md)
for constructing DiD aggregation weights,
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
and
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md).

Other ddml inference:
[`summary.ddml()`](https://thomaswiemann.com/ddml/dev/reference/summary.ddml.md)

## Examples

``` r
# \donttest{
set.seed(42)
n <- 200; T_ <- 4
X <- matrix(rnorm(n * 2), n, 2)
G <- sample(c(3, 4, Inf), n, replace = TRUE,
            prob = c(0.3, 0.3, 0.4))
y <- matrix(rnorm(n * T_), n, T_)
for (i in seq_len(n)) {
  if (is.finite(G[i])) {
    for (j in seq_len(T_)) {
      if (j >= G[i]) y[i, j] <- y[i, j] + 1
    }
  }
}
fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                learners = list(what = ols),
                sample_folds = 2,
                stratify = TRUE,
                silent = TRUE)
#> Warning: One of the crossfitting subsamples only uses 28 observations for training. Consider increasing ``sample_folds`` if possible.
# Simple contrast: first cell minus second
p <- nrow(fit$coefficients)
R <- matrix(0, p, 1)
R[1, 1] <- 1; R[2, 1] <- -1
lc <- lincom(fit, R = R, labels = "ATT1-ATT2")
summary(lc)
#> RAL estimation: Linear Combination 
#> Obs: 200
#> 
#>           Estimate Std. Error z value Pr(>|z|)    
#> ATT1-ATT2   -1.165      0.238    -4.9  9.6e-07 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# }
```

# Confidence Intervals for RAL Estimators

Computes confidence intervals for one or more parameters.

## Usage

``` r
# S3 method for class 'ral'
confint(
  object,
  parm = NULL,
  level = 0.95,
  fit_idx = 1,
  type = "HC1",
  uniform = FALSE,
  bootstraps = 999L,
  ...
)
```

## Arguments

- object:

  An object inheriting from class `ral`.

- parm:

  A specification of which parameters are to be given confidence
  intervals, either a vector of numbers or a vector of names. If
  missing, all parameters are considered.

- level:

  Confidence level. Default 0.95.

- fit_idx:

  Integer index of the fit. Defaults to 1.

- type:

  Character. HC type. Default `"HC1"`.

- uniform:

  Logical. If `TRUE`, computes uniform confidence bands using the
  multiplier bootstrap. Default `FALSE`.

- bootstraps:

  Integer number of bootstrap draws. Only used when `uniform = TRUE`.
  Default 999.

- ...:

  Currently unused.

## Value

A matrix with columns for lower and upper bounds. When `uniform = TRUE`,
the attribute `"crit_val"` contains the critical value.

## Details

For component \\k \in \\1, \ldots, p\\\\ and significance level \\\alpha
= 1 -\\ `level`, pointwise intervals take the form \\\hat\theta_k \pm
z\_{1 - \alpha/2}\\\mathrm{SE}(\hat\theta_k)\\, where \\z\_{1 -
\alpha/2}\\ is the \\(1 - \alpha/2)\\ standard normal quantile and
standard errors come from
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md).
When `uniform = TRUE`, simultaneous critical values over `parm` are
computed via the Gaussian multiplier bootstrap of Chernozhukov et al.
(2013), applied to \\\hat\phi_i\\ for `type = "HC0"` or `"HC1"` and to
\\\tilde\phi_i = n\\\Delta_i\hat\theta\\ (see
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md))
for `type = "HC3"` (aggregated to cluster level when `cluster_variable`
identifies \\G \< n\\ clusters).

## References

Chernozhukov V, Chetverikov D, Kato K (2013). "Gaussian approximations
and multiplier bootstrap for maxima of sums of high-dimensional random
vectors." Annals of Statistics, 41(6), 2786-2819.

## See also

[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md)

# Variance-Covariance Matrix for RAL Rep Objects

Aggregates per-resample variance-covariance matrices across
replications, accounting for split variability.

## Usage

``` r
# S3 method for class 'ral_rep'
vcov(
  object,
  fit_idx = 1,
  aggregation = c("median", "mean", "spectral"),
  type = "HC1",
  ...
)
```

## Arguments

- object:

  An object inheriting from class `ral_rep`.

- fit_idx:

  Integer index of the fit. Defaults to 1.

- aggregation:

  Character string: `"median"` (default), `"mean"`, or `"spectral"`.

- type:

  Character. HC type. Default `"HC1"`.

- ...:

  Currently unused.

## Value

A \\p \times p\\ variance-covariance matrix.

## Details

Let \\\hat\theta_s\\ and \\\hat{V}\_s\\ denote the coefficient estimate
and variance-covariance matrix (from
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md))
in replication \\s = 1, \ldots, S\\, and let \\\tilde\theta\\ be the
aggregated point estimate
([`coef.ral_rep`](https://thomaswiemann.com/ddml/dev/reference/coef.ral_rep.md)).
Each replication's covariance is inflated for across-split variation via

\$\$V_s = \hat{V}\_s + (\hat\theta_s - \tilde\theta)(\hat\theta_s -
\tilde\theta)^\top,\$\$

and summarized across \\s = 1, \ldots, S\\ to form \\\tilde{V}\\ by the
element-wise median (`"median"`, default), arithmetic mean (`"mean"`),
or operator-norm geometric median \\\arg\min\_{V \succeq 0}
\sum\_{s=1}^{S} \\V_s - V\\\_{\mathrm{op}}\\ (`"spectral"`).

## References

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). "An Introduction to Double/Debiased Machine Learning." Journal
of Economic Literature, 64(4), 1263-1313.

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). "Double/debiased machine learning for treatment and
structural parameters." The Econometrics Journal, 21(1), C1-C68.

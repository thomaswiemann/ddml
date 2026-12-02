# Variance-Covariance Matrix for RAL Estimators

Computes a heteroskedasticity-robust variance-covariance matrix.

## Usage

``` r
# S3 method for class 'ral'
vcov(object, fit_idx = 1, type = "HC1", ...)
```

## Arguments

- object:

  An object inheriting from class `ral`.

- fit_idx:

  Integer index of the fit. Defaults to 1.

- type:

  Character. One of `"HC1"` (default), `"HC0"`, or `"HC3"`.

- ...:

  Currently unused.

## Value

A \\p \times p\\ variance-covariance matrix.

## Details

Let \\n\\ denote the sample size, \\p = \dim\hat\theta\\ the parameter
dimension, \\I_p\\ the \\p \times p\\ identity matrix, \\\hat\phi_i\\
the estimated influence function at observation \\i\\, and
\\\Delta_i\hat\theta\\ the one-step leave-one-out change in
\\\hat\theta\\ (see
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)).
Three finite-sample covariance estimators are available:

**HC0**: \$\$\hat{V}\_{\mathrm{HC0}} = \frac{1}{n^2}\sum\_{i=1}^{n}
\hat\phi_i\\\hat\phi_i^\top\$\$

**HC1** (default): \$\$\hat{V}\_{\mathrm{HC1}} = \frac{n}{n -
p}\\\hat{V}\_{\mathrm{HC0}}\$\$

**HC3**: \$\$\hat{V}\_{\mathrm{HC3}} = \sum\_{i=1}^{n}
(\Delta_i\hat\theta)\\(\Delta_i\hat\theta)^\top =
\frac{1}{n^2}\sum\_{i=1}^{n} \tilde\phi_i\\\tilde\phi_i^\top,\$\$

where \\\tilde\phi_i = n\\\Delta_i\hat\theta = (I_p -
\hat{H}\_i)^{-1}\hat\phi_i\\ is the jackknife influence function with
observation hat matrix \\\hat{H}\_i\\ (see
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md);
constructed holding cross-fitted nuisances and sample Jacobian
\\\hat{J}\\ fixed for DML estimators, see
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md)).
For unclustered joint linear/IV estimators where \\\hat{H}\_i\\ has rank
one along \\\hat\phi_i\\, \\\tilde\phi_i = \hat\phi_i / (1 -
\hat{h}\_i)\\ with scalar leverage \\\hat{h}\_i =
\mathrm{tr}(\hat{H}\_i)\\; see
[`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md).

**Cluster-robust inference.** When `cluster_variable` is non-`NULL` and
identifies \\G \< n\\ clusters \\C_1, \ldots, C_G\\, observation-level
quantities are summed within clusters to

\$\$\hat\Phi_g = \frac{G}{n} \sum\_{i \in C_g} \hat\phi_i, \qquad
\tilde\Phi_g = \frac{G}{n} \sum\_{i \in C_g} \tilde\phi_i =
G\\\Delta_g\hat\theta,\$\$

where \\\Delta_g\hat\theta = \sum\_{i \in C_g} \Delta_i\hat\theta =
\frac{1}{G}(I_p - \hat{H}\_g)^{-1} \hat\Phi_g\\ with cluster hat matrix
\\\hat{H}\_g\\ (see
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)),
giving

\$\$\hat{V}\_{\mathrm{HC0}} = \frac{1}{G^2} \sum\_{g=1}^{G}
\hat\Phi_g\\\hat\Phi_g^\top, \qquad \hat{V}\_{\mathrm{HC1}} =
\frac{G}{G - p}\\\hat{V}\_{\mathrm{HC0}}, \qquad \hat{V}\_{\mathrm{HC3}}
= \frac{1}{G^2} \sum\_{g=1}^{G} \tilde\Phi_g\\\tilde\Phi_g^\top =
\sum\_{g=1}^{G} (\Delta_g\hat\theta)\\(\Delta_g\hat\theta)^\top.\$\$

## See also

[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
[`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
[`confint.ral`](https://thomaswiemann.com/ddml/dev/reference/confint.ral.md)

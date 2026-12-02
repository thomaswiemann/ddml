# Deletion Diagnostics for RAL Estimators

Computes leave-one-out deletion diagnostics (hat values and coefficient
changes; see
[`influence.measures`](https://rdrr.io/r/stats/influence.measures.html))
for a `ral` object.

## Usage

``` r
# S3 method for class 'ral'
hatvalues(model, fit_idx = 1, ...)

# S3 method for class 'ral'
dfbeta(model, fit_idx = 1, ...)
```

## Arguments

- model:

  An object inheriting from class `ral`.

- fit_idx:

  Integer index of the fit to extract diagnostics for. Defaults to 1.

- ...:

  Currently unused.

## Value

`hatvalues` returns a numeric vector of length \\n\\ containing the hat
values. `dfbeta` returns a numeric \\n \times p\\ matrix whose \\i\\-th
row gives the one-step change in the estimated coefficients when
observation \\i\\ is dropped.

## Details

Let \\n\\ denote the sample size, \\p = \dim\hat\theta\\ the parameter
dimension, \\I_p\\ the \\p \times p\\ identity matrix, and
\\\hat\phi_i\\ the estimated influence function (`inf_func`). From the
observation-level derivative \\\hat{A}\_i = \partial \hat\phi_i /
\partial \theta^\top\\ stored in `dinf_dtheta`, define the \\p \times
p\\ observation hat matrix \\\hat{H}\_i = -\hat{A}\_i / n\\. For DML
estimators with \\\phi(W_i; \theta, \eta, J) = -J^{-1}\\m(W_i; \theta,
\eta)\\ (see
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md),
where \\k(i)\\ denotes the cross-fitting fold containing observation
\\i\\), holding \\J\\ fixed gives

\$\$A_i(\theta, \eta, J) = \frac{\partial \phi(W_i; \theta, \eta, J)}
{\partial \theta^\top} = -J^{-1}\frac{\partial m(W_i; \theta, \eta)}
{\partial \theta^\top},\$\$

so \\\hat{H}\_i = \frac{1}{n}\\\hat{J}^{-1}\\\partial m(W_i; \hat\theta,
\hat\eta\_{-k(i)}) / \partial \theta^\top\\.

**Hat values (`hatvalues`).** The scalar leverage for observation \\i\\
is the trace of \\\hat{H}\_i\\:

\$\$\hat{h}\_i = \mathrm{tr}(\hat{H}\_i) =
-\frac{1}{n}\\\mathrm{tr}(\hat{A}\_i).\$\$

**Coefficient changes (`dfbeta`).** Writing \\\hat\theta^{(-i)}\\ for
the one-step estimate obtained when observation \\i\\ is dropped, the
change in the estimated coefficients is

\$\$\Delta_i\hat\theta = \hat\theta - \hat\theta^{(-i)} =
\frac{1}{n}\\(I_p - \hat{H}\_i)^{-1}\hat\phi_i.\$\$

When `cluster_variable` identifies \\G \< n\\ clusters \\C_1, \ldots,
C_G\\, observation \\i\\ uses the cluster hat matrix \\\hat{H}\_g =
-\frac{1}{n}\sum\_{j \in C_g} \hat{A}\_j\\ for its cluster \\g = g(i)\\:

\$\$\Delta_i\hat\theta = \frac{1}{n}\\(I_p -
\hat{H}\_{g(i)})^{-1}\hat\phi_i,\$\$

so summing within cluster \\g\\ recovers the one-step change
\\\Delta_g\hat\theta = \sum\_{i \in C_g} \Delta_i\hat\theta =
\hat\theta - \hat\theta^{(-g)}\\ when cluster \\C_g\\ is dropped.

## See also

[`influence.measures`](https://rdrr.io/r/stats/influence.measures.html),
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md),
[`lincom`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)

# Difference-in-Differences Aggregation Weights for lincom

Constructs aggregation weights and weight influence functions for
group-time average treatment effects from
[`ddml_attgt`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md),
for direct use in
[`lincom`](https://thomaswiemann.com/ddml/dev/reference/lincom.md).

## Usage

``` r
lincom_weights_did(
  fit,
  type = c("dynamic", "group", "simple", "calendar"),
  min_e = -Inf,
  max_e = Inf
)
```

## Arguments

- fit:

  A `ddml_attgt` or `ddml_rep` object whose underlying fits are
  `ddml_attgt`.

- type:

  Aggregation type: `"dynamic"` (default), `"group"`, `"simple"`, or
  `"calendar"`.

- min_e, max_e:

  Event-time range filter (dynamic only). Cells with event time outside
  `[min_e, max_e]` are excluded.

## Value

A list (passable directly to
[`lincom`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)) with
elements:

- `R`:

  A \\(C \times q)\\ estimated contrast matrix \\\hat{R}\\, where \\C\\
  is the number of GT cells.

- `inf_func_R`:

  An \\(n \times C \times q)\\ array of influence functions
  \\\hat\Psi\_{R,i}\\ for \\\hat{R}\\. Slice `[,,k]` contains the
  influence functions for column \\k\\.

- `dfbeta_R`:

  An \\(n \times C \times q)\\ array of leave-one-out weight changes
  propagated by
  [`lincom`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)
  when `type = "HC3"` is requested (see
  [`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)).

- `labels`:

  Character vector of length \\q\\ naming the aggregated quantities.

## Details

Let \\n\\ denote the sample size, \\G_i\\ unit \\i\\'s first treatment
period (`0` or `Inf` if never treated), \\\mathcal{T}\\ the set of
observed time periods, and \\\theta^{(g,t)}\_0\\ the GT-ATTs from
[`ddml_attgt`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md)
across \\C\\ estimated cells indexed by \\c \in \\1, \ldots, C\\\\ with
cohort \\g_c\\ and period \\t_c\\. Write \\\pi^g = \Pr(G_i = g)\\ for
the population share of cohort \\g\\. `"group"`, `"calendar"`, and
`"simple"` aggregate over post-treatment cells (\\t \ge g\\), while
`"dynamic"` aggregates by event time \\e = t - g\\ across both pre- and
post-treatment cells.

**Dynamic** (`type = "dynamic"`): aggregates by event time \\e = t -
g\\. For each \\e\\:

\$\$\theta_0(e) = \sum\_{g:\\ g + e \in \mathcal{T}} \frac{\Pr(G_i =
g)}{\sum\_{g':\\ g' + e \in \mathcal{T}} \Pr(G_i = g')}\\ \theta^{(g,\\
g+e)}\_0.\$\$

**Group** (`type = "group"`): aggregates by cohort \\g\\. For each
\\g\\:

\$\$\theta_0(g) = \frac{1}{\|\mathcal{T}\_g\|} \sum\_{t \in
\mathcal{T}\_g} \theta^{(g,t)}\_0,\$\$

where \\\mathcal{T}\_g = \\t \in \mathcal{T} : t \ge g\\\\ and the
weights reduce to uniform within each cohort.

**Calendar** (`type = "calendar"`): aggregates by time period \\t\\. For
each \\t\\:

\$\$\theta_0(t) = \sum\_{g:\\ g \le t} \frac{\Pr(G_i = g)}{\sum\_{g':\\
g' \le t} \Pr(G_i = g')}\\ \theta^{(g,t)}\_0.\$\$

**Simple** (`type = "simple"`): a single weighted average across all
post-treatment cells:

\$\$\theta_0^{\textrm{ATT}} = \sum\_{(g,t):\\ t \ge g} \frac{\Pr(G_i =
g)}{\sum\_{(g',t'):\\ t' \ge g'} \Pr(G_i = g')}\\ \theta^{(g,t)}\_0.\$\$

**Weight influence functions.** Let \\q\\ denote the number of
aggregated target parameters. For column \\k \in \\1, \ldots, q\\\\ with
active cell index set \\\mathcal{K}\_k \subseteq \\1, \ldots, C\\\\ (the
cells receiving nonzero weight in column \\k\\), define \\\hat\pi^g =
\frac{1}{n}\sum\_{i=1}^{n} \mathbf{1}\\G_i = g\\\\, \\b\_{i,c} =
\mathbf{1}\\G_i = g_c\\\\ for \\c \in \mathcal{K}\_k\\, \\a\_{i,k} =
\sum\_{c' \in \mathcal{K}\_k} b\_{i,c'}\\, and \\\hat{S}\_k = \sum\_{c'
\in \mathcal{K}\_k} \hat\pi^{g\_{c'}} = \frac{1}{n}\sum\_{i=1}^{n}
a\_{i,k}\\. The estimated weight \\\hat{R}\_{c,k} = \hat\pi^{g_c} /
\hat{S}\_k\\ solves \\\frac{1}{n}\sum\_{i=1}^{n}(b\_{i,c} - a\_{i,k}
R\_{c,k}) = 0\\, yielding the influence function (`inf_func_R`)

\$\$\hat\Psi\_{R,i,c,k} = \frac{b\_{i,c} -
a\_{i,k}\\\hat{R}\_{c,k}}{\hat{S}\_k}.\$\$

Single-cohort aggregations (such as `type = "group"`) have deterministic
uniform weights with zero `inf_func_R`.

## References

Callaway B, Sant'Anna P H C (2021). "Difference-in-Differences with
multiple time periods." Journal of Econometrics, 225(2), 200-230.

## See also

[`lincom`](https://thomaswiemann.com/ddml/dev/reference/lincom.md)

## Examples

``` r
# \donttest{
set.seed(42)
n <- 200; T_ <- 4
X <- matrix(rnorm(n * 2), n, 2)
G <- sample(c(3, 4, Inf), n, replace = TRUE,
            prob = c(0.3, 0.3, 0.4))
y <- matrix(rnorm(n * T_), n, T_)
fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                learners = list(what = ols),
                sample_folds = 2,
                stratify = TRUE,
                silent = TRUE)
#> Warning: One of the crossfitting subsamples only uses 28 observations for training. Consider increasing ``sample_folds`` if possible.
w <- lincom_weights_did(fit, type = "dynamic")
dyn <- lincom(fit, w)
summary(dyn)
#> RAL estimation: Linear Combination 
#> Obs: 200
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> e=-3  -0.0144     0.3091   -0.05     0.96
#> e=-2  -0.1743     0.1809   -0.96     0.34
#> e=0    0.0443     0.1879    0.24     0.81
#> e=1    0.0890     0.2664    0.33     0.74
# }
```

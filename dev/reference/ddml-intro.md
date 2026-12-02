# Intro to Double/Debiased Machine Learning

Overview of the Double/Debiased Machine Learning framework shared by all
`ddml_*` estimators
([`ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md),
[`ddml_pliv`](https://thomaswiemann.com/ddml/dev/reference/ddml_pliv.md),
[`ddml_fpliv`](https://thomaswiemann.com/ddml/dev/reference/ddml_fpliv.md),
[`ddml_ate`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md),
[`ddml_att`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md),
[`ddml_late`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md),
[`ddml_apo`](https://thomaswiemann.com/ddml/dev/reference/ddml_apo.md),
[`ddml_policy`](https://thomaswiemann.com/ddml/dev/reference/ddml_policy.md),
[`ddml_attgt`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md)).
Every estimator returns an object inheriting from
[`ddml`](https://thomaswiemann.com/ddml/dev/reference/ddml.md) and
[`ral`](https://thomaswiemann.com/ddml/dev/reference/ral.md); see
[`ddml`](https://thomaswiemann.com/ddml/dev/reference/ddml.md) to
construct custom DML estimators from user-supplied score components and
for the common output structure.

## Details

Given an i.i.d. (or clustered) sample \\\\W_i\\\_{i=1}^{n}\\, all
`ddml_*` estimators target a low-dimensional parameter \\\theta_0 \in
\mathbb{R}^p\\ (\\p = \dim\theta_0\\) identified by a moment condition

\$\$E\[m(W; \theta_0, \eta_0)\] = 0,\$\$

where \\W\\ collects observed random variables and \\\eta_0\\ is a
(potentially high-dimensional) nuisance parameter. Throughout, the score
\\m\\ is assumed to be *Neyman orthogonal*, meaning its expectation at
\\(\theta_0, \eta_0)\\ is locally insensitive to first-order
perturbations of \\\eta\\ around \\\eta_0\\.

Estimation proceeds via cross-fitting: \\\\1, \ldots, n\\\\ is randomly
partitioned into \\K\\ folds \\\\I_k\\\_{k=1}^{K}\\ with training
complements \\I_k^c = \\1, \ldots, n\\ \setminus I_k\\. For each fold
\\k\\, nuisance parameters are estimated on \\I_k^c\\
(\\\hat\eta\_{-k}\\) and scores are evaluated on \\I_k\\. The DML
estimator \\\hat\theta\\ solves

\$\$\frac{1}{n} \sum\_{k=1}^{K} \sum\_{i \in I_k} m(W_i; \hat\theta,
\hat\eta\_{-k}) = 0.\$\$

Inference is based on the influence function. Define the population
Jacobian

\$\$J(\theta, \eta) = E\\\left\[ \frac{\partial m(W; \theta, \eta)}
{\partial \theta^\top}\right\]\$\$

(estimator help pages write \\J \equiv J(\theta_0, \eta_0)\\ for its
value at the true parameters) and its cross-fitted sample analog

\$\$\hat{J} = \frac{1}{n} \sum\_{k=1}^{K} \sum\_{i \in I_k}
\frac{\partial m(W_i; \hat\theta, \hat\eta\_{-k})} {\partial
\theta^\top}.\$\$

The influence function is

\$\$\phi(W_i; \theta, \eta, J) = -J^{-1}\\m(W_i; \theta, \eta).\$\$

Let \\k(i) \in \\1, \ldots, K\\\\ denote the fold containing observation
\\i\\, and write \\\hat\phi_i \equiv \phi(W_i; \hat\theta,
\hat\eta\_{-k(i)}, \hat{J})\\. Under regularity conditions and
sufficient convergence of \\\hat\eta\\ (Chernozhukov et al., 2018;
Ahrens et al., 2026), \\\hat\theta\\ is asymptotically normal:

\$\$\sqrt{n}\\\hat\Sigma^{-1/2}(\hat\theta - \theta_0) \overset{d}{\to}
N(0, I_p), \qquad \hat\Sigma = \frac{1}{n} \sum\_{i=1}^{n}
\hat\phi_i\\\hat\phi_i^\top,\$\$

where \\I_p\\ is the \\p \times p\\ identity matrix.
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the finite-sample
covariance matrix \\\hat{V} = \hat\Sigma / n =
\frac{1}{n^2}\sum\_{i=1}^{n} \hat\phi_i\\\hat\phi_i^\top\\ (with HC1 and
HC3 adjustments and cluster-robust counterparts documented in
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md)).

The specific forms of \\m\\ and \\J\\ for each estimator are documented
on their respective help pages (e.g.,
[`ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md),
[`ddml_ate`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md)).

## References

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). "An Introduction to Double/Debiased Machine Learning." Journal
of Economic Literature, 64(4), 1263-1313.

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). "Double/debiased machine learning for treatment and
structural parameters." The Econometrics Journal, 21(1), C1-C68.

## See also

[`ddml`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`ral`](https://thomaswiemann.com/ddml/dev/reference/ral.md),
[`vcov.ral`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral.md),
[`dfbeta.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md),
[`hatvalues.ral`](https://thomaswiemann.com/ddml/dev/reference/hatvalues.ral.md)

Other ddml estimators:
[`ddml_apo()`](https://thomaswiemann.com/ddml/dev/reference/ddml_apo.md),
[`ddml_ate()`](https://thomaswiemann.com/ddml/dev/reference/ddml_ate.md),
[`ddml_attgt()`](https://thomaswiemann.com/ddml/dev/reference/ddml_attgt.md),
[`ddml_fpliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_fpliv.md),
[`ddml_late()`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md),
[`ddml_pliv()`](https://thomaswiemann.com/ddml/dev/reference/ddml_pliv.md),
[`ddml_plm()`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md),
[`ddml_policy()`](https://thomaswiemann.com/ddml/dev/reference/ddml_policy.md)

# Neyman Orthogonality in Linear Regression

## Introduction

This article builds intuition for *Neyman orthogonality*—a key component
of Double/Debiased Machine Learning (DML). Throughout, we focus on
ordinary least squares.

Consider estimating the coefficient $`\theta_0`$ on a scalar variable of
interest $`D`$ in a linear model with a $`p \times 1`$ control vector
$`X`$:

``` math
Y = \theta_0 D + X^\top \beta_0 + \varepsilon, \qquad E[\varepsilon \mid D, X] = 0.
```

Write $`\eta_{A,0} = \arg\min_{\eta} E[(A - X^\top \eta)^2]`$ for the
population linear projection of a random variable $`A`$ onto $`X`$, and
define the projection residuals $`\tilde{D} = D - X^\top \eta_{D,0}`$
and $`\tilde{Y} = Y - X^\top \eta_{Y,0}`$. Introductory econometrics
courses typically discuss *partialling out* $`X`$ before estimating
$`\theta_0`$. Two sample variants of this idea lead to the exact same
point estimate:

- **Procedure A** (partial $`D`$ only): regress $`D`$ on $`X`$ to form
  residuals $`\hat{\tilde{D}}`$, then regress $`Y`$ on
  $`\hat{\tilde{D}}`$.
- **Procedure B** (partial both): regress *both* $`Y`$ and $`D`$ on
  $`X`$ to form residuals $`\hat{\tilde{Y}}`$ and $`\hat{\tilde{D}}`$,
  then regress $`\hat{\tilde{Y}}`$ on $`\hat{\tilde{D}}`$.

It is tempting to take the first-step coefficients from partialling out
$`X`$ as given, and compute standard errors only for the second-step
regression coefficient. As it turns out, this naive approach results in
valid inference in Procedure B, but is incorrect for Procedure A. Here,
we explain why one procedure is immune to first-step estimation error
while the other is not—a property summarized by *Neyman orthogonality*.

The article covers:

1.  Setting up the two procedures and comparing their output to full OLS
2.  Deriving how first-step estimation error propagates—or doesn’t—into
    inference about $`\theta_0`$
3.  Introducing Neyman orthogonality and its implications
4.  Discussing the bridge from OLS to nonparametric/ML first steps and
    `ddml_plm`

## Two-Step Procedures with Identical Coefficient Estimates

To fix ideas, we generate an i.i.d. sample $`\{W_i\}_{i=1}^n`$ with
$`W_i = (Y_i, D_i, X_i)`$ and a scalar control ($`p = 1`$):

``` math
Y_i = \theta_0 D_i + X_i^\top \beta_0 + \varepsilon_i, \qquad D_i = X_i^\top \eta_{D,0} + v_i,
```

with $`E[\varepsilon_i \mid D_i, X_i] = 0`$ and $`E[v_i \mid X_i] = 0`$,
so that $`X_i`$ is correlated with both $`D_i`$ and $`Y_i`$ (whose
projection onto $`X_i`$ has slope
$`\eta_{Y,0} = \theta_0 \eta_{D,0} + \beta_0`$).

``` r

library(ddml)
set.seed(48105)

n <- 500
theta_0 <- 1
beta_0 <- 2
eta_D0 <- 0.8

X <- rnorm(n)
v_err <- rnorm(n)
D <- eta_D0 * X + v_err
eps <- rnorm(n)
Y <- theta_0 * D + beta_0 * X + eps
```

### Procedure A: Residualize $`D`$ Only

For our first procedure, we partial out $`X`$ from $`D`$, then regress
$`Y`$ on the residual:

``` r

D_tilde <- residuals(lm(D ~ X))
fit_A <- lm(Y ~ D_tilde)
```

### Procedure B: Residualize Both $`Y`$ and $`D`$

For our second procedure, we partial out $`X`$ from *both* $`D`$ and
$`Y`$, then regress the residuals on each other:

``` r

Y_tilde <- residuals(lm(Y ~ X))
fit_B <- lm(Y_tilde ~ D_tilde - 1)
```

### Comparing to Full OLS

It is useful to compare both two-step procedures with conventional
multiple regression.

``` r

library(sandwich)
library(lmtest)

fit_full <- lm(Y ~ D + X)

theta_A <- coef(fit_A)["D_tilde"]
theta_B <- coef(fit_B)["D_tilde"]
theta_full <- coef(fit_full)["D"]

se_A <- sqrt(diag(vcovHC(fit_A, type = "HC0")))["D_tilde"]
se_B <- sqrt(diag(vcovHC(fit_B, type = "HC0")))["D_tilde"]
se_full <- sqrt(diag(vcovHC(fit_full, type = "HC0")))["D"]

cat("Full OLS:      lm(Y ~ D + X)\n")
#> Full OLS:      lm(Y ~ D + X)
cat("  theta_hat:", round(theta_full, 4),
    "  SE:", round(se_full, 4), "\n\n")
#>   theta_hat: 0.9988   SE: 0.047

cat("Procedure A:   lm(Y ~ D_tilde)\n")
#> Procedure A:   lm(Y ~ D_tilde)
cat("  theta_hat:", round(theta_A, 4),
    "  SE:", round(se_A, 4), "\n\n")
#>   theta_hat: 0.9988   SE: 0.1188

cat("Procedure B:   lm(Y_tilde ~ D_tilde - 1)\n")
#> Procedure B:   lm(Y_tilde ~ D_tilde - 1)
cat("  theta_hat:", round(theta_B, 4),
    "  SE:", round(se_B, 4), "\n")
#>   theta_hat: 0.9988   SE: 0.047
```

All three point estimates are identical. This is no accident: the
residualized regressor is orthogonal to $`X`$ in sample, so omitting
$`X`$ does not alter the slope on `D_tilde`.

But the standard errors tell a different story. **Procedure B** matches
full OLS—both point estimate and standard error. **Procedure A** gives a
standard error that is far too large.

In both procedures, the software computes the sandwich standard error
treating first-step coefficients as fixed. **If both procedures ignore
first-step estimation uncertainty, why does Procedure A fail while
Procedure B succeeds?**

## The First-Order Impact of Nuisance Estimation

Estimation of $`\theta_0`$ in each procedure solves a sample moment
condition $`\frac{1}{n}\sum_{i=1}^n m(W_i; \hat\theta, \hat\eta) = 0`$,
where $`\eta`$ denotes the nuisance parameters. For generic candidate
values $`(\eta_Y, \eta_D)`$, write
$`\tilde{D}_i(\eta_D) = D_i - X_i^\top \eta_D`$ and
$`\tilde{Y}_i(\eta_Y) = Y_i - X_i^\top \eta_Y`$.

For **Procedure A**, the score is

``` math
m_A(W_i; \theta, \eta_D) = \tilde{D}_i(\eta_D)\bigl(Y_i - \tilde{D}_i(\eta_D)\theta\bigr),
```

with nuisance parameter $`\eta = \eta_D`$ taking true value
$`\eta_{D,0}`$.

For **Procedure B**, the score is

``` math
m_B(W_i; \theta, \eta) = \tilde{D}_i(\eta_D)\bigl(\tilde{Y}_i(\eta_Y) - \tilde{D}_i(\eta_D)\theta\bigr),
```

with nuisance parameter $`\eta = (\eta_Y, \eta_D)`$ taking true value
$`\eta_0 = (\eta_{Y,0}, \eta_{D,0})`$.

Given the score, software computes the sandwich standard error by
treating $`\hat\eta`$ as known:

``` math
\widehat{\text{SE}}(\hat\theta)
  = \sqrt{\hat{J}^{-2} \cdot \frac{1}{n^2}
    \sum_{i=1}^n m(W_i;\, \hat\theta,\, \hat\eta)^2}\,,
```

where $`\hat{J} = \frac{1}{n}\sum_{i=1}^n
\frac{\partial}{\partial\theta} m(W_i;\, \hat\theta,\, \hat\eta)`$ is
the sample Jacobian, converging to
$`J = E[\partial m(W; \theta_0, \eta_0) / \partial\theta] = -E[\tilde{D}^2]`$
in both procedures. Because both procedures share the same Jacobian, the
SE difference traces entirely to the squared scores in the numerator. At
$`(\theta_0, \eta_0)`$, Procedure A’s score residual
$`Y_i - \tilde{D}_i\theta_0 = X_i^\top(\theta_0\eta_{D,0} + \beta_0) + \varepsilon_i`$
still contains $`X_i`$, inflating the numerator, whereas Procedure B’s
score residual $`\tilde{Y}_i - \tilde{D}_i\theta_0 = \varepsilon_i`$
contains only the structural error.

Whether the asymptotic distribution of $`\hat\theta`$ depends on
$`\hat\eta`$ can be assessed via a Taylor expansion of the sample moment
around $`(\theta_0, \eta_0)`$ (see Ahrens et al., 2026):

``` math
\sqrt{n}(\hat\theta - \theta_0)
  = -J^{-1}\biggl[
  \underbrace{\frac{1}{\sqrt{n}}\sum_{i=1}^n m(W_i; \theta_0, \eta_0)}_{\text{CLT}}
  + \underbrace{\frac{1}{\sqrt{n}}\sum_{i=1}^n
  \frac{\partial}{\partial \eta^\top} m(W_i; \theta_0, \eta_0)
  (\hat\eta - \eta_0)}_{(\star):\text{ first-order impact of nuisance estimation}}
  \biggr]
```

plus higher-order terms. The term $`(\star)`$ captures the first-order
impact of estimating the nuisance parameter $`\eta_0`$. If $`(\star)`$
vanishes, inference about $`\theta_0`$ can proceed as if $`\eta_0`$ were
known.

### Procedure A: $`(\star)`$ Does Not Vanish

Procedure A’s score depends on $`\eta_D`$ through
$`\tilde{D}(\eta_D) = D - X^\top\eta_D`$. The derivative of the expected
score with respect to $`\eta_D`$ at $`\eta_{D,0}`$ is:

``` math
\left.\frac{\partial}{\partial \eta_D^\top}\,
  E[m_A(W;\, \theta_0, \eta_D)]\right|_{\eta_D = \eta_{D,0}}
  = -\eta_{Y,0}^\top E[XX^\top],
```

where $`\eta_{Y,0} = \theta_0\eta_{D,0} + \beta_0`$ is the population
projection coefficient of $`Y`$ on $`X`$. This is **non-zero** whenever
$`X`$ predicts $`Y`$ ($`\eta_{Y,0} \neq 0`$).

As a consequence, estimation error in $`\hat\eta_D`$ propagates directly
into $`\hat\theta_A`$. The term $`(\star)`$ does not vanish, and the
naive standard error—which ignores $`(\star)`$—is wrong.

### Procedure B: $`(\star)`$ Vanishes

Procedure B’s score depends on $`\eta = (\eta_Y, \eta_D)`$. Evaluating
the derivatives of the expected score at
$`\eta_0 = (\eta_{Y,0}, \eta_{D,0})`$ gives:

``` math
\left.\frac{\partial}{\partial \eta_Y^\top}
  E[m_B(W;\, \theta_0, \eta)]\right|_{\eta = \eta_0}
  = -E[\tilde{D}\, X^\top] = 0
```

because $`\tilde{D} = D - X^\top\eta_{D,0}`$ is orthogonal to $`X`$ by
linear projection, and

``` math
\left.\frac{\partial}{\partial \eta_D^\top}
  E[m_B(W;\, \theta_0, \eta)]\right|_{\eta = \eta_0}
  = -E[(\tilde{Y} - 2\theta_0\tilde{D})\,X^\top]
  = -E[\varepsilon\, X^\top] + \theta_0 E[\tilde{D}\, X^\top] = 0
```

because $`\tilde{Y} - \theta_0\tilde{D} = \varepsilon`$ and both
$`\varepsilon`$ and $`\tilde{D}`$ are orthogonal to $`X`$.

**Both derivatives vanish.** The term $`(\star)`$ in the expansion is
zero, so first-step estimation of $`\hat\eta_Y`$ and $`\hat\eta_D`$ does
not affect the asymptotic distribution of $`\hat\theta_B`$—even to first
order. The naive standard error is correct as-is.

### Numerical Verification

We can verify the sample analogs of these derivatives numerically:

``` r

J_eta_A <- -mean(X * (Y - D_tilde * theta_0))
J_eta_B <- -mean(X * (Y_tilde - D_tilde * theta_0))

cat("Sample nuisance derivatives (should vanish for B only):\n")
#> Sample nuisance derivatives (should vanish for B only):
cat("  Procedure A: -E[X*(Y  - Dt*theta)] =",
    round(J_eta_A, 4), "\n")
#>   Procedure A: -E[X*(Y  - Dt*theta)] = -2.672
cat("  Procedure B: -E[X*(Yt - Dt*theta)] =",
    round(J_eta_B, 4), "\n")
#>   Procedure B: -E[X*(Yt - Dt*theta)] = 0
```

## Neyman Orthogonality

The property that makes Procedure B’s standard error correct is called
**Neyman orthogonality**. Formally, a score $`m(W;\, \theta, \eta)`$ is
Neyman orthogonal at $`(\theta_0, \eta_0)`$ if small perturbations of
the nuisance parameter away from $`\eta_0`$ do not create first-order
changes in the expected score:

``` math
\left.\frac{\partial}{\partial \lambda}
  E\bigl[m(W;\,\theta_0,\,\eta_0 + \lambda(\eta - \eta_0))
  \bigr]\right|_{\lambda = 0} = 0,
  \quad \forall\, \eta.
```

Procedure B’s score satisfies this condition: the expected score is
insensitive to perturbations in *both* $`\eta_Y`$ and $`\eta_D`$. As a
result, replacing the true nuisance parameters with first-step estimates
does not distort inference about $`\theta_0`$.

Procedure A’s score does not satisfy Neyman orthogonality: it is
sensitive to perturbations in $`\eta_D`$, and the standard error
computed by treating $`\hat\eta_D`$ as known is incorrect.

An important practical implication is that estimators based on Neyman
orthogonal scores yield inference about $`\theta_0`$ that does not
depend on the detailed statistical properties of the nuisance estimator
$`\hat\eta`$. This is useful even in classical low-dimensional settings,
where it avoids cumbersome variance adjustments to account for
first-step estimation. It becomes particularly important when modern
flexible methods—including machine learning—are used for nuisance
estimation, as only coarse convergence rates are currently available for
many promising ML methods. By alleviating the first-order impact of
nuisance estimation, Neyman orthogonality makes it possible to combine
such methods with standard asymptotic approximations.

## From OLS to Machine Learning

In our linear example, both nuisance parameters—
$`\eta_{Y,0} = \arg\min_\eta\, E[(Y - X^\top\eta)^2]`$ and
$`\eta_{D,0} = \arg\min_\eta\, E[(D - X^\top\eta)^2]`$—are estimated by
OLS. Partialling out both $`Y`$ and $`D`$ yields the same estimate and
standard error as full OLS of $`Y`$ on $`(D, X)`$.

The partially linear regression model generalizes this. Instead of
assuming linearity, we allow $`X`$ to enter flexibly:

``` math
Y_i = \theta_0 D_i + g_0(X_i) + \varepsilon_i,
```

where $`g_0(X) = E[Y - \theta_0 D \mid X]`$ is an unknown, potentially
complex function of $`X`$. The nuisance parameters become
$`\ell_0(X) = E[Y \mid X]`$ and $`r_0(X) = E[D \mid X]`$—conditional
expectation functions that can be estimated by machine learning.

The Neyman orthogonal score for the partially linear model is

``` math
m_{\mathrm{PLM}}(W;\, \theta, \eta) =
  (D - r(X))\bigl[(Y - \ell(X)) - (D - r(X))\theta\bigr],
```

which is the flexible analog of Procedure B’s partialling-out score. As
in our linear example, a naive score that adjusts only $`D`$ (analogous
to Procedure A) is not Neyman orthogonal and leads to invalid inference.

DML combines the Neyman orthogonal score with *cross-fitting*—a form of
sample splitting that addresses a second source of bias (overfitting
bias) arising when the nuisance estimator $`\hat\eta`$ and the
observations used in the moment condition are statistically dependent.
Together, these two ingredients form the core of the DML framework.

The `ddml` package implements this approach via `ddml_plm`:

``` r

# Example: DML with gradient boosting (not run)
fit_dml <- ddml_plm(Y, D, X,
                    learners = list(what = mdl_xgboost),
                    sample_folds = 5)
summary(fit_dml)
```

See
[`?ddml_plm`](https://thomaswiemann.com/ddml/dev/reference/ddml_plm.md)
for details and
[`vignette("ddml")`](https://thomaswiemann.com/ddml/dev/articles/ddml.md)
for a full introduction.

## References

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). “Double/debiased machine learning for treatment and
structural parameters.” The Econometrics Journal, 21(1), C1-C68.

Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E, Wiemann T
(2026). “An Introduction to Double/Debiased Machine Learning.” Journal
of Economic Literature, 64(4), 1263-1313.

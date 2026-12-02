# Cross-Validation for Base Learners

Computes out-of-sample predictions and evaluation losses for base
learners via cross-validation.

## Usage

``` r
crossval(
  y,
  X,
  learners,
  cv_folds = 10,
  cluster_variable = seq_len(NROW(y)),
  cv_subsamples = NULL,
  silent = FALSE,
  parallel = NULL,
  loss = stack_loss_mse()
)
```

## Arguments

- y:

  Outcome vector of length \\n\\ (or an \\n\\-row numeric matrix for
  vector-valued losses).

- X:

  A (sparse) matrix of predictive variables with \\n\\ rows.

- learners:

  A single learner list with elements `what` and optional `args`, or a
  list of learner lists, each containing:

  `what`

  :   The base learner function. The function must be such that it
      predicts a named input `y` using a named input `X`.

  `args`

  :   Optional arguments to be passed to `what`.

  `assign_X`

  :   An optional vector of column indices corresponding to variables in
      `X` that are passed to the base learner.

  Omission of the `args` element results in default arguments being used
  in `what`. Omission of `assign_X` results in inclusion of all
  predictive variables in `X`.

- cv_folds:

  Number of folds used for cross-validation.

- cluster_variable:

  A vector of cluster indices.

- cv_subsamples:

  List of vectors with sample indices for cross-validation.

- silent:

  Boolean to silence estimation updates.

- parallel:

  An optional named list with parallel processing options. When `NULL`
  (the default), computation is sequential. Supported fields:

  `cores`

  :   Number of cores to use.

  `export`

  :   Character vector of object names to export to parallel workers
      (for custom learners that reference global objects).

  `packages`

  :   Character vector of additional package names to load on workers
      (for custom learners that use packages not imported by `ddml`).

- loss:

  A
  [`stack_loss`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  object specifying the evaluation loss. Default is
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md).

## Value

`crossval` returns a list containing the following components:

- `mspe`:

  A numeric vector of cross-validated mean losses \\\bar{L}\_j\\ (mean
  squared prediction errors under default `loss`), one per base learner.

- `r2`:

  A numeric vector of cross-validated out-of-sample \\R^2\\ values
  \\\hat{R}^2_j\\, one per base learner (`NA` when `loss` takes negative
  values).

- `cv_fitted`:

  An \\n \times M\\ matrix (or \\n \times d \times M\\ 3D array when
  predictions have dimension \\d \> 1\\) of out-of-sample predictions
  across the \\M\\ base learners.

- `cv_resid`:

  An \\n \times M\\ matrix of out-of-sample residuals (`y - cv_fitted`),
  or `NULL` when \\d \> 1\\.

- `cv_loss`:

  An \\n \times M\\ matrix of per-observation out-of-sample losses.

- `cv_subsamples`:

  List of fold index vectors used for cross-validation.

## Details

`crossval` evaluates the out-of-sample loss of \\M\\ base learners
(`length(learners)`) via \\K\_{\mathrm{cv}}\\-fold cross-validation
(`cv_folds`). It is the inner workhorse used by
[`ensemble_weights`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md)
to determine stacking weights.

Given data \\\\(y_i, X_i)\\\_{i=1}^{n}\\, loss function \\L(y, f)\\
(`loss`), and target \\f_0(X) = \arg\min_f E\[L(y, f(X))\]\\ (so
\\f_0(X) = E\[y \mid X\]\\ under default squared-error loss), let
\\\\I_v\\\_{v=1}^{K\_{\mathrm{cv}}}\\ partition \\\\1, \ldots, n\\\\
with training complements \\I_v^c = \\1, \ldots, n\\ \setminus I_v\\,
and let \\\hat{f}\_{j,-v}(X_i) \in \mathbb{R}^d\\ (\\d \ge 1\\) denote
base learner \\j \in \\1, \ldots, M\\\\ fit on \\I_v^c\\. The
cross-validated mean loss for learner \\j\\ (returned in `mspe`) is

\$\$\bar{L}\_j = \frac{1}{n} \sum\_{v=1}^{K\_{\mathrm{cv}}} \sum\_{i \in
I_v} L\\\left(y_i, \hat{f}\_{j,-v}(X_i)\right).\$\$

For scalar predictions (\\d = 1\\) under default squared-error loss
\\L(y, f) = (y - f)^2\\, \\\hat{e}\_{i,j} = y_i - \hat{f}\_{j,-v}(X_i)\\
(\\i \in I_v\\) is the out-of-sample residual (`cv_resid`) and
\\\bar{L}\_j = \frac{1}{n} \sum\_{i=1}^{n} \hat{e}\_{i,j}^2\\ is the
mean squared prediction error (MSPE).

The cross-validated out-of-sample \\R^2\\ (`r2`) compares \\\bar{L}\_j\\
against the cross-fitted constant predictor \\\hat{c}\_{-v} \in
\arg\min\_{c} \vert I_v^c\vert^{-1} \sum\_{i' \in I_v^c} L(y\_{i'}, c)\\
(which equals the training-fold mean \\\bar{y}\_{-v}\\ under squared
error):

\$\$\hat{R}^2_j = 1 - \frac{\bar{L}\_j}{\bar{L}\_0}, \qquad \bar{L}\_0 =
\frac{1}{n} \sum\_{v=1}^{K\_{\mathrm{cv}}} \sum\_{i \in I_v} L(y_i,
\hat{c}\_{-v}),\$\$

returning `NA` when \\L\\ takes negative values.

## See also

Other utilities:
[`crosspred()`](https://thomaswiemann.com/ddml/dev/reference/crosspred.md),
[`ddml()`](https://thomaswiemann.com/ddml/dev/reference/ddml.md),
[`diagnostics()`](https://thomaswiemann.com/ddml/dev/reference/diagnostics.md),
[`ensemble()`](https://thomaswiemann.com/ddml/dev/reference/ensemble.md),
[`ensemble_weights()`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md),
[`shortstacking()`](https://thomaswiemann.com/ddml/dev/reference/shortstacking.md),
[`stack_loss()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)

## Examples

``` r
# Construct variables from the included Angrist & Evans (1998) data
y <- AE98[, "worked"]
X <- AE98[, c("morekids", "age","agefst","black","hisp","othrace","educ")]

# Compare ols, lasso, and ridge using 4-fold cross-validation
cv_res <- crossval(y, X,
                   learners = list(list(what = ols),
                                   list(what = mdl_glmnet),
                                   list(what = mdl_glmnet,
                                        args = list(alpha = 0))),
                   cv_folds = 4,
                   silent = TRUE)
cv_res$mspe
#> [1] 0.2361820 0.2361818 0.2361791
```

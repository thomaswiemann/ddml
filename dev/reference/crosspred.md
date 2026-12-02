# Cross-Fitted Predictions Using Stacking

Cross-fitted predictions using stacking.

## Usage

``` r
crosspred(
  y,
  X,
  learners,
  sample_folds = 10,
  ensemble_type = "average",
  cv_folds = 10,
  custom_ensemble_weights = NULL,
  cluster_variable = seq_len(NROW(y)),
  subsamples = NULL,
  cv_subsamples = NULL,
  cv_subsamples_list = NULL,
  silent = FALSE,
  auxiliary_X = NULL,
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

- sample_folds:

  Number of cross-fitting folds.

- ensemble_type:

  Ensemble method to combine base learners into final estimate of the
  conditional expectation functions. Possible values are:

  `"nnls"`

  :   Non-negative least squares.

  `"nnls1"`

  :   Non-negative least squares with the constraint that all weights
      sum to one.

  `"singlebest"`

  :   Select base learner with minimum mean squared prediction error
      (MSPE, or evaluation loss).

  `"ols"`

  :   Ordinary least squares.

  `"average"`

  :   Simple average over base learners.

  Multiple ensemble types may be passed as a vector of strings.

- cv_folds:

  Number of folds used for cross-validation.

- custom_ensemble_weights:

  A numerical matrix with user-specified ensemble weights. Each column
  corresponds to a custom ensemble specification, each row corresponds
  to a base learner in `learners` (in chronological order). Optional
  column names are used to name the estimation results corresponding to
  the custom ensemble specification.

- cluster_variable:

  A vector of cluster indices.

- subsamples:

  List of vectors with sample indices for cross-fitting.

- cv_subsamples:

  List of lists, each corresponding to a subsample containing vectors
  with subsample indices for cross-validation.

- cv_subsamples_list:

  Deprecated; use `cv_subsamples` instead.

- silent:

  Boolean to silence estimation updates.

- auxiliary_X:

  An optional list of matrices of length `sample_folds`, each containing
  additional observations to calculate predictions for.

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
  object specifying the stacking loss. Default is
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md).

## Value

`crosspred` returns a list containing the following components:

- `cf_fitted`:

  An \\n \times E\\ matrix (or \\n \times d \times E\\ 3D array when
  predictions have dimension \\d \> 1\\) of out-of-sample predictions
  across the \\E\\ ensemble specifications.

- `weights`:

  An \\M \times E \times K\\ array giving the weight assigned to each of
  the \\M\\ base learners by each ensemble specification across the
  \\K\\ cross-fitting folds.

- `mspe`:

  A numeric vector of out-of-sample mean losses (mean squared prediction
  errors under default `loss`) for each base learner, plus each ensemble
  when \\M \> 1\\.

- `r2`:

  A numeric vector of out-of-sample \\R^2\\ values for each base learner
  and ensemble (see
  [`crossval`](https://thomaswiemann.com/ddml/dev/reference/crossval.md)
  for the definition; `NA` when `loss` takes negative values).

- `cv_fitted_byfold`:

  A list (length \\K\\) of inner cross-validation prediction matrices or
  3D arrays used for ensemble weight estimation (`NULL` entries when \\M
  = 1\\).

- `cv_resid_byfold`:

  A list (length \\K\\) of inner cross-validation residual matrices used
  for ensemble weight estimation (`NULL` entries when \\M = 1\\, \\d \>
  1\\, or under a general non-MSE `loss`).

- `auxiliary_fitted`:

  When `auxiliary_X` is not `NULL`, a list of matrices (or 3D arrays
  when \\d \> 1\\) with additional ensemble predictions.

- `cf_fitted_bylearner`:

  An \\n \times M\\ matrix (or \\n \times d \times M\\ 3D array) of
  out-of-sample predictions for each base learner.

- `cf_loss_bylearner`:

  An \\n \times M\\ matrix of per-observation out-of-sample losses for
  each base learner.

- `cf_resid_bylearner`:

  An \\n \times M\\ matrix of out-of-sample residuals
  (`y - cf_fitted_bylearner`), or `NULL` when \\d \> 1\\.

- `auxiliary_fitted_bylearner`:

  When `auxiliary_X` is not `NULL`, a list of matrices (or 3D arrays
  when \\d \> 1\\) with additional predictions for each base learner.

## Details

`crosspred` implements cross-fitting combined with stacking to estimate
\\f_0(X) = \arg\min_f E\[L(y, f(X))\]\\ (\\f_0(X) = E\[y \mid X\]\\
under default squared-error loss, a component of the nuisance vector
\\\eta_0\\ in
[`ddml-intro`](https://thomaswiemann.com/ddml/dev/reference/ddml-intro.md))
from data \\\\(y_i, X_i)\\\_{i=1}^{n}\\ under loss \\L\\ (`loss`).

Let \\\\I_k\\\_{k=1}^{K}\\ be a \\K\\-fold partition of \\\\1, \ldots,
n\\\\ (`sample_folds`), with training complement \\I_k^c = \\1, \ldots,
n\\ \setminus I_k\\. Given \\M\\ base learners (`length(learners)`)
producing \\d\\-dimensional predictions (\\d = 1\\ for scalar outcomes),
the procedure operates on each cross-fitting fold \\k\\ in three steps:

**Step 1 (Stacking weights).** Partition \\I_k^c\\ into
\\K\_{\mathrm{cv}}\\ inner folds
\\\\I\_{k,v}\\\_{v=1}^{K\_{\mathrm{cv}}}\\ (`cv_folds`) and run
[`crossval`](https://thomaswiemann.com/ddml/dev/reference/crossval.md)
on \\I_k^c\\ to obtain inner out-of-fold predictions
\\\hat{f}\_{j,-(k,v)}(X_i)\\ for \\i \in I\_{k,v}\\. Solve for
fold-specific stacking weights \\\hat{w}\_k = (\hat{w}\_{1,k}, \ldots,
\hat{w}\_{M,k})^\top\\ minimizing \\\vert I_k^c\vert^{-1}
\sum\_{v=1}^{K\_{\mathrm{cv}}} \sum\_{i \in I\_{k,v}} L(y_i,
\sum\_{j=1}^{M} w_j \hat{f}\_{j,-(k,v)}(X_i))\\ subject to the
constraint selected by `ensemble_type` (see
[`ensemble_weights`](https://thomaswiemann.com/ddml/dev/reference/ensemble_weights.md);
under default squared-error loss, this minimizes inner cross-validated
mean squared prediction error, MSPE).

**Step 2 (Fit).** Fit each base learner \\j \in \\1, \ldots, M\\\\ on
the full training set \\I_k^c\\, yielding \\\hat{f}\_{j,-k}(\cdot)\\.

**Step 3 (Predict).** For each \\i \in I_k\\, form the cross-fitted
ensemble prediction

\$\$\hat{\eta}\_{-k}(X_i) = \sum\_{j=1}^{M}
\hat{w}\_{j,k}\\\hat{f}\_{j,-k}(X_i).\$\$

When \\E \ge 1\\ ensemble specifications are requested (via
`ensemble_type` and optional `custom_ensemble_weights`), Steps 1 and 3
are evaluated for each specification, assembling an \\n \times E\\
matrix (or \\n \times d \times E\\ 3D array when \\d \> 1\\). Both
\\\hat{w}\_k\\ and \\\hat{f}\_{j,-k}\\ depend only on \\I_k^c\\,
excluding observation \\i\\.

When a single learner is used (\\M = 1\\), no stacking or inner
cross-validation is performed: the learner is fitted on \\I_k^c\\ and
evaluated on \\I_k\\.

## References

Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). "Model averaging
and double machine learning." Journal of Applied Econometrics, 40(3):
249-269.

Wolpert D H (1992). "Stacked generalization." Neural Networks, 5(2),
241-259.

## See also

Other utilities:
[`crossval()`](https://thomaswiemann.com/ddml/dev/reference/crossval.md),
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

# Compute cross-predictions using stacking with base learners ols and lasso.
#     Three stacking approaches are simultaneously computed: equal weights
#     ("average"), simplex-constrained ("nnls1"), and single-best
#     ("singlebest"). Predictions for each learner are also calculated.
crosspred_res <- crosspred(y, X,
                           learners = list(list(what = ols),
                                           list(what = mdl_glmnet)),
                           ensemble_type = c("average",
                                             "nnls1",
                                             "singlebest"),
                           sample_folds = 2,
                           cv_folds = 2,
                           silent = TRUE)
dim(crosspred_res$cf_fitted) # = length(y) by length(ensemble_type)
#> [1] 5000    3
dim(crosspred_res$cf_fitted_bylearner) # = length(y) by length(learners)
#> [1] 5000    2
```

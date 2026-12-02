# Stack Out-of-Sample Base Learner Predictions

Combines out-of-sample base learner predictions (2D matrices for scalar
nuisances or 3D arrays for vector-valued nuisances) via fold-wise
stacking or pooled short-stacking under a
[`stack_loss`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
specification.

## Usage

``` r
stack_predictions(
  y,
  cf_fitted_bylearner,
  ensemble_type = "nnls",
  loss = stack_loss_mse(),
  shortstack = FALSE,
  subsamples = NULL,
  cv_fitted_byfold = NULL,
  cv_resid_byfold = NULL,
  auxiliary_bylearner = NULL,
  custom_ensemble_weights = NULL,
  weights = NULL
)
```

## Arguments

- y:

  Outcome vector of length \\n\\ (number of observations) or numeric
  matrix with \\n\\ rows.

- cf_fitted_bylearner:

  Out-of-sample base learner predictions across \\M\\ base learners:
  either an \\n \times M\\ matrix (scalar predictions, \\d = 1\\) or an
  \\n \times d \times M\\ numeric array (\\d \ge 1\\).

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

- loss:

  A
  [`stack_loss`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md)
  object specifying the stacking loss. Default is
  [`stack_loss_mse()`](https://thomaswiemann.com/ddml/dev/reference/stack_loss.md).

- shortstack:

  Boolean to use short-stacking.

- subsamples:

  List of vectors with sample indices for cross-fitting.

- cv_fitted_byfold:

  Optional list (length \\K\\, the number of outer cross-fitting folds
  in `subsamples`) of inner out-of-fold prediction matrices or 3D arrays
  for each training fold.

- cv_resid_byfold:

  Optional list (length \\K\\) of inner cross-validation residual
  matrices (\\d = 1\\).

- auxiliary_bylearner:

  Optional list (length \\K\\) of per-learner auxiliary prediction
  matrices or 3D arrays.

- custom_ensemble_weights:

  A numerical matrix with user-specified ensemble weights. Each column
  corresponds to a custom ensemble specification, each row corresponds
  to a base learner in `learners` (in chronological order). Optional
  column names are used to name the estimation results corresponding to
  the custom ensemble specification.

- weights:

  Optional pre-computed ensemble weights (\\M \times E\\ matrix or \\M
  \times E \times K\\ array across \\E\\ ensemble specifications). When
  supplied, weight optimization is skipped.

## Value

A list containing `cf_fitted`, `weights`, `ensemble_type`, `mspe`, `r2`,
`cf_loss_bylearner`, `cf_resid_bylearner`, `auxiliary_fitted`,
`cf_fitted_bylearner`, `auxiliary_fitted_bylearner`, `cv_fitted_byfold`,
and `cv_resid_byfold`.

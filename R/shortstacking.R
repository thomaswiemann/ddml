#' Predictions using Short-Stacking
#'
#' @family utilities
#'
#' @description Predictions using short-stacking.
#'
#' @details Given data \eqn{\{(y_i, X_i)\}_{i=1}^{n}}, a \eqn{K}-fold
#'     partition \eqn{\{I_k\}_{k=1}^{K}} (\code{sample_folds}) with
#'     training complements \eqn{I_k^c = \{1, \ldots, n\} \setminus I_k},
#'     and \eqn{M} base learners (\code{length(learners)}), each learner
#'     \eqn{j \in \{1, \ldots, M\}} is fitted once per training set
#'     \eqn{I_k^c} to form pooled out-of-fold predictions
#'     \eqn{\hat{f}_{j,-k(i)}(X_i)}, where \eqn{k(i)} denotes the fold
#'     containing \eqn{i}. Unlike \code{\link{crosspred}}, which runs
#'     inner cross-validation inside every \eqn{I_k^c},
#'     \code{shortstacking} solves a single pooled weight problem
#'     minimizing \eqn{n^{-1}\sum_{i=1}^{n} L(y_i, \sum_{j=1}^{M} w_j
#'     \hat{f}_{j,-k(i)}(X_i))} under \code{loss} \eqn{L} and
#'     \code{ensemble_type} (see \code{\link{ensemble_weights}}), and
#'     forms \eqn{\hat\eta_{-k(i)}(X_i) = \sum_{j=1}^{M} \hat{w}_j
#'     \hat{f}_{j,-k(i)}(X_i)}.
#'
#' @inheritParams crosspred
#' @inheritParams ddml_plm
#'
#' @return \code{shortstacking} returns a list containing the following
#'     components:
#'     \describe{
#'         \item{\code{cf_fitted}}{A matrix (or 3D array) of out-of-sample
#'             predictions, one column/slice per ensemble type (in
#'             chronological order).}
#'         \item{\code{weights}}{A matrix providing the weight assigned to each
#'             base learner (in chronological order) by the ensemble
#'             procedures.}
#'         \item{\code{mspe}}{A numeric vector of out-of-sample mean squared
#'             prediction errors (MSPEs, or evaluation losses) for each base
#'             learner and ensemble.}
#'         \item{\code{r2}}{A numeric vector of out-of-sample \eqn{R^2}
#'             values for each base learner and ensemble (see
#'             \code{\link{crossval}} for the definition; \code{NA} when
#'             \code{loss} takes negative values).}
#'         \item{\code{auxiliary_fitted}}{When \code{auxiliary_X} is not
#'             \code{NULL}, a list of matrices with additional predictions.}
#'         \item{\code{cf_fitted_bylearner}}{A matrix (or 3D array) of
#'             out-of-sample predictions, one column/slice per base learner (in
#'             chronological order).}
#'         \item{\code{cf_loss_bylearner}}{A matrix of per-observation
#'             out-of-sample losses, each column corresponding to a base
#'             learner.}
#'         \item{\code{cf_resid_bylearner}}{A matrix of per-learner
#'             out-of-sample residuals (\code{y - cf_fitted_bylearner}), or
#'             \code{NULL} when predictions are vector-valued (\eqn{d > 1}).}
#'         \item{\code{auxiliary_fitted_bylearner}}{When \code{auxiliary_X} is
#'             not \code{NULL}, a list of matrices with additional predictions
#'             for each learner.}
#'     }
#' @export
#'
#' @references
#' Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). "Model averaging and 
#'     double machine learning." Journal of Applied Econometrics, 40(3): 249-269.
#'
#' Wolpert D H (1992). "Stacked generalization." Neural Networks, 5(2), 241-259.
#'
#' @examples
#' # Construct variables from the included Angrist & Evans (1998) data
#' y <- AE98[, "worked"]
#' X <- AE98[, c("morekids", "age","agefst","black","hisp","othrace","educ")]
#'
#' # Compute predictions using shortstacking with base learners ols and lasso.
#' #     Two stacking approaches are simultaneously computed: Equally
#' #     weighted (ensemble_type = "average") and MSPE-minimizing with weights
#' #     in the unit simplex (ensemble_type = "nnls1"). Predictions for each
#' #     learner are also calculated.
#' shortstack_res <- shortstacking(y, X,
#'                                 learners = list(list(what = ols),
#'                                                 list(what = mdl_glmnet)),
#'                                 ensemble_type = c("average",
#'                                                   "nnls1",
#'                                                   "singlebest"),
#'                                 sample_folds = 2,
#'                                 silent = TRUE)
#' dim(shortstack_res$cf_fitted) # = length(y) by length(ensemble_type)
#' dim(shortstack_res$cf_fitted_bylearner) # = length(y) by length(learners)
shortstacking <- function(y, X,
                          learners,
                          sample_folds = 2,
                          ensemble_type = "average",
                          custom_ensemble_weights = NULL,
                          cluster_variable = seq_len(NROW(y)),
                          subsamples = NULL,
                          silent = FALSE,
                          auxiliary_X = NULL,
                          parallel = NULL,
                          loss = stack_loss_mse()) {
  if (is_single_learner(learners)) {
    stop("shortstacking cannot be estimated with a single learner.")
  }#IF

  indxs <- get_sample_splits(cluster_variable,
                             sample_folds = sample_folds,
                             subsamples = subsamples)
  subsamples <- indxs$subsamples

  res <- crosspred(y, X,
                   learners = learners,
                   ensemble_type = "average",
                   cv_folds = NULL,
                   subsamples = subsamples,
                   silent = silent,
                   auxiliary_X = auxiliary_X,
                   parallel = parallel,
                   loss = loss)

  out <- stack_predictions(
    y = y,
    cf_fitted_bylearner = res$cf_fitted_bylearner,
    ensemble_type = ensemble_type,
    loss = loss,
    shortstack = TRUE,
    subsamples = subsamples,
    auxiliary_bylearner = res$auxiliary_fitted_bylearner,
    custom_ensemble_weights = custom_ensemble_weights)
  out$cv_fitted_byfold <- NULL
  out$cv_resid_byfold <- NULL
  return(out)
}#SHORTSTACKING

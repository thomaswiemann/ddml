#' Cross-Fitted Predictions Using Stacking
#'
#' @family utilities
#'
#' @description Cross-fitted predictions using stacking.
#'
#' @details \code{crosspred} implements cross-fitting combined with
#'     stacking to estimate \eqn{f_0(X) = \arg\min_f E[L(y, f(X))]}
#'     (\eqn{f_0(X) = E[y \mid X]} under default squared-error loss, a
#'     component of the nuisance vector \eqn{\eta_0} in
#'     \code{\link{ddml-intro}}) from data
#'     \eqn{\{(y_i, X_i)\}_{i=1}^{n}} under loss \eqn{L} (\code{loss}).
#'
#' Let \eqn{\{I_k\}_{k=1}^{K}} be a \eqn{K}-fold partition of
#'     \eqn{\{1, \ldots, n\}} (\code{sample_folds}), with training
#'     complement \eqn{I_k^c = \{1, \ldots, n\} \setminus I_k}. Given
#'     \eqn{M} base learners (\code{length(learners)}) producing
#'     \eqn{d}-dimensional predictions (\eqn{d = 1} for scalar
#'     outcomes), the procedure operates on each cross-fitting fold
#'     \eqn{k} in three steps:
#'
#' \strong{Step 1 (Stacking weights).}
#'     Partition \eqn{I_k^c} into \eqn{K_{\mathrm{cv}}} inner folds
#'     \eqn{\{I_{k,v}\}_{v=1}^{K_{\mathrm{cv}}}} (\code{cv_folds}) and
#'     run \code{\link{crossval}} on \eqn{I_k^c} to obtain inner
#'     out-of-fold predictions \eqn{\hat{f}_{j,-(k,v)}(X_i)} for
#'     \eqn{i \in I_{k,v}}. Solve for fold-specific stacking weights
#'     \eqn{\hat{w}_k = (\hat{w}_{1,k}, \ldots, \hat{w}_{M,k})^\top}
#'     minimizing \eqn{\vert I_k^c\vert^{-1} \sum_{v=1}^{K_{\mathrm{cv}}}
#'     \sum_{i \in I_{k,v}} L(y_i, \sum_{j=1}^{M} w_j
#'     \hat{f}_{j,-(k,v)}(X_i))} subject to the constraint selected by
#'     \code{ensemble_type} (see \code{\link{ensemble_weights}}; under
#'     default squared-error loss, this minimizes inner cross-validated
#'     mean squared prediction error, MSPE).
#'
#' \strong{Step 2 (Fit).}
#'     Fit each base learner \eqn{j \in \{1, \ldots, M\}} on the full
#'     training set \eqn{I_k^c}, yielding \eqn{\hat{f}_{j,-k}(\cdot)}.
#'
#' \strong{Step 3 (Predict).}
#'     For each \eqn{i \in I_k}, form the cross-fitted ensemble
#'     prediction
#'
#' \deqn{\hat{\eta}_{-k}(X_i) = \sum_{j=1}^{M}
#'   \hat{w}_{j,k}\,\hat{f}_{j,-k}(X_i).}
#'
#' When \eqn{E \ge 1} ensemble specifications are requested (via
#'     \code{ensemble_type} and optional \code{custom_ensemble_weights}),
#'     Steps 1 and 3 are evaluated for each specification, assembling an
#'     \eqn{n \times E} matrix (or \eqn{n \times d \times E} 3D array
#'     when \eqn{d > 1}). Both \eqn{\hat{w}_k} and \eqn{\hat{f}_{j,-k}}
#'     depend only on \eqn{I_k^c}, excluding observation \eqn{i}.
#'
#' When a single learner is used (\eqn{M = 1}), no stacking or inner
#'     cross-validation is performed: the learner is fitted on
#'     \eqn{I_k^c} and evaluated on \eqn{I_k}.
#'
#' @inheritParams crossval
#' @inheritParams ddml_plm
#' @param subsamples List of vectors with sample indices for cross-fitting.
#' @param cv_subsamples List of lists, each corresponding to a subsample
#'     containing vectors with subsample indices for cross-validation.
#' @param cv_subsamples_list Deprecated; use \code{cv_subsamples} instead.
#' @param auxiliary_X An optional list of matrices of length
#'     \code{sample_folds}, each containing additional observations to calculate
#'     predictions for.
#' @param loss A \code{\link{stack_loss}} object specifying the stacking loss.
#'     Default is \code{\link{stack_loss_mse}()}.
#'
#' @return \code{crosspred} returns a list containing the following components:
#'     \describe{
#'         \item{\code{cf_fitted}}{An \eqn{n \times E} matrix (or
#'             \eqn{n \times d \times E} 3D array when predictions have
#'             dimension \eqn{d > 1}) of out-of-sample predictions across
#'             the \eqn{E} ensemble specifications.}
#'         \item{\code{weights}}{An \eqn{M \times E \times K} array giving
#'             the weight assigned to each of the \eqn{M} base learners
#'             by each ensemble specification across the \eqn{K}
#'             cross-fitting folds.}
#'         \item{\code{mspe}}{A numeric vector of out-of-sample mean
#'             losses (mean squared prediction errors under default
#'             \code{loss}) for each base learner, plus each ensemble
#'             when \eqn{M > 1}.}
#'         \item{\code{r2}}{A numeric vector of out-of-sample \eqn{R^2}
#'             values for each base learner and ensemble (see
#'             \code{\link{crossval}} for the definition; \code{NA} when
#'             \code{loss} takes negative values).}
#'         \item{\code{cv_fitted_byfold}}{A list (length \eqn{K}) of inner
#'             cross-validation prediction matrices or 3D arrays used for
#'             ensemble weight estimation (\code{NULL} entries when
#'             \eqn{M = 1}).}
#'         \item{\code{cv_resid_byfold}}{A list (length \eqn{K}) of inner
#'             cross-validation residual matrices used for ensemble weight
#'             estimation (\code{NULL} entries when \eqn{M = 1},
#'             \eqn{d > 1}, or under a general non-MSE \code{loss}).}
#'         \item{\code{auxiliary_fitted}}{When \code{auxiliary_X} is not
#'             \code{NULL}, a list of matrices (or 3D arrays when
#'             \eqn{d > 1}) with additional ensemble predictions.}
#'         \item{\code{cf_fitted_bylearner}}{An \eqn{n \times M} matrix
#'             (or \eqn{n \times d \times M} 3D array) of out-of-sample
#'             predictions for each base learner.}
#'         \item{\code{cf_loss_bylearner}}{An \eqn{n \times M} matrix of
#'             per-observation out-of-sample losses for each base
#'             learner.}
#'         \item{\code{cf_resid_bylearner}}{An \eqn{n \times M} matrix of
#'             out-of-sample residuals (\code{y - cf_fitted_bylearner}),
#'             or \code{NULL} when \eqn{d > 1}.}
#'         \item{\code{auxiliary_fitted_bylearner}}{When \code{auxiliary_X}
#'             is not \code{NULL}, a list of matrices (or 3D arrays when
#'             \eqn{d > 1}) with additional predictions for each base
#'             learner.}
#'     }
#' @export
#'
#' @references
#' Ahrens A, Hansen C B, Schaffer M E, Wiemann T (2025). "Model averaging and
#'    double machine learning." Journal of Applied Econometrics, 40(3): 249-269.
#'
#' Wolpert D H (1992). "Stacked generalization." Neural Networks, 5(2), 241-259.
#'
#' @examples
#' # Construct variables from the included Angrist & Evans (1998) data
#' y <- AE98[, "worked"]
#' X <- AE98[, c("morekids", "age","agefst","black","hisp","othrace","educ")]
#'
#' # Compute cross-predictions using stacking with base learners ols and lasso.
#' #     Three stacking approaches are simultaneously computed: equal weights
#' #     ("average"), simplex-constrained ("nnls1"), and single-best
#' #     ("singlebest"). Predictions for each learner are also calculated.
#' crosspred_res <- crosspred(y, X,
#'                            learners = list(list(what = ols),
#'                                            list(what = mdl_glmnet)),
#'                            ensemble_type = c("average",
#'                                              "nnls1",
#'                                              "singlebest"),
#'                            sample_folds = 2,
#'                            cv_folds = 2,
#'                            silent = TRUE)
#' dim(crosspred_res$cf_fitted) # = length(y) by length(ensemble_type)
#' dim(crosspred_res$cf_fitted_bylearner) # = length(y) by length(learners)
crosspred <- function(y, X,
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
                      loss = stack_loss_mse()) {
  if (!is.null(cv_subsamples_list)) {
    if (!is.null(cv_subsamples))
      stop("Specify cv_subsamples or cv_subsamples_list, not both.",
           call. = FALSE)
    message("Note: cv_subsamples_list has been renamed to cv_subsamples.")
    cv_subsamples <- cv_subsamples_list
  }#IF

  nobs <- nrow(X)
  nlearners <- if (is_single_learner(learners)) 1L
    else length(learners)
  ncustom <- n_custom(custom_ensemble_weights)
  nensb <- length(ensemble_type) + ncustom

  indxs <- get_sample_splits(cluster_variable = cluster_variable,
                             sample_folds = sample_folds,
                             cv_folds = if (nlearners > 1L) cv_folds,
                             subsamples = subsamples,
                             cv_subsamples = cv_subsamples)
  subsamples <- indxs$subsamples
  cv_subsamples <- indxs$cv_subsamples
  sample_folds <- length(subsamples)
  cv_folds <- if (!is.null(cv_subsamples))
    length(cv_subsamples[[1]]) else 0L
  if (cv_folds == 0L)
    cv_subsamples <- rep(list(NULL), sample_folds)

  fold_fun <- function(k) {
    crosspred_compute_fold(
      k = k, y = y, X = X,
      learners = learners,
      subsamples = subsamples,
      cv_subsamples_k = cv_subsamples[[k]],
      ensemble_type = ensemble_type,
      cv_folds = cv_folds,
      custom_ensemble_weights = custom_ensemble_weights,
      auxiliary_X = auxiliary_X,
      loss = loss)
  }#FOLD_FUN

  fold_results <- with_parallel(sample_folds, fold_fun,
                                parallel, silent)

  first_rows <- fold_results[[1]]$cf_fitted_bylearner_rows
  is_3d <- length(dim(first_rows)) == 3L
  cf_fitted_bylearner <- if (is_3d) {
    array(0, dim = c(nobs, dim(first_rows)[2], nlearners))
  } else {
    matrix(0, nobs, nlearners)
  }#IFELSE
  auxiliary_fitted_bylearner <- rep(list(NULL), sample_folds)
  weights <- array(0, dim = c(nlearners, nensb, sample_folds))
  cv_resid_byfold <- rep(list(NULL), sample_folds)
  cv_fitted_byfold <- rep(list(NULL), sample_folds)

  for (res in fold_results) {
    k <- res$k
    if (!is.null(res$weights_k)) weights[, , k] <- res$weights_k
    if (!is.null(res$cv_resid_byfold_k)) {
      cv_resid_byfold[[k]] <- res$cv_resid_byfold_k
    }#IF
    if (!is.null(res$cv_fitted_byfold_k)) {
      cv_fitted_byfold[[k]] <- res$cv_fitted_byfold_k
    }#IF
    if (is_3d) {
      cf_fitted_bylearner[res$test_indices, , ] <-
        res$cf_fitted_bylearner_rows
    } else {
      cf_fitted_bylearner[res$test_indices, ] <-
        res$cf_fitted_bylearner_rows
    }#IFELSE
    if (!is.null(res$auxiliary_fitted_bylearner_k)) {
      auxiliary_fitted_bylearner[[k]] <- res$auxiliary_fitted_bylearner_k
    }#IF
  }#FOR

  wnames <- fold_results[[1]]$weight_colnames
  dimnames(weights) <- list(
    NULL, wnames,
    paste("sample fold ", seq_len(sample_folds)))

  stack_predictions(
    y = y,
    cf_fitted_bylearner = cf_fitted_bylearner,
    ensemble_type = ensemble_type,
    loss = loss,
    shortstack = FALSE,
    subsamples = subsamples,
    cv_fitted_byfold = cv_fitted_byfold,
    cv_resid_byfold = cv_resid_byfold,
    auxiliary_bylearner = auxiliary_fitted_bylearner,
    custom_ensemble_weights = custom_ensemble_weights,
    weights = weights)
}#CROSSPRED

crosspred_compute_fold <- function(
    k, y, X, learners, subsamples, cv_subsamples_k,
    ensemble_type, cv_folds, custom_ensemble_weights,
    auxiliary_X,
    loss = stack_loss_mse()) {

  test_idx <- subsamples[[k]]
  train_idx <- -test_idx

  mdl_fit <- ensemble(subset_y(y, train_idx),
                      X[train_idx, , drop = FALSE],
                      ensemble_type, learners,
                      cv_folds, cv_subsamples_k,
                      custom_weights = custom_ensemble_weights,
                      silent = TRUE,
                      loss = loss)

  weights_k <- mdl_fit$weights
  cv_resid_byfold_k <- if (!is.null(mdl_fit$cv_results)) {
    mdl_fit$cv_results$cv_resid
  }#IF
  cv_fitted_byfold_k <- if (!is.null(mdl_fit$cv_results)) {
    mdl_fit$cv_results$cv_fitted
  }#IF
  weight_colnames <- colnames(mdl_fit$weights)

  cf_fitted_bylearner_rows <- stats::predict(
    mdl_fit, newdata = X[test_idx, , drop = FALSE],
    type = "bylearner")
  auxiliary_fitted_bylearner_k <- NULL
  if (!is.null(auxiliary_X)) {
    auxiliary_fitted_bylearner_k <- stats::predict(
      mdl_fit, auxiliary_X[[k]], type = "bylearner")
  }#IF

  list(
    k = k,
    test_indices = test_idx,
    weights_k = weights_k,
    cv_resid_byfold_k = cv_resid_byfold_k,
    cv_fitted_byfold_k = cv_fitted_byfold_k,
    weight_colnames = weight_colnames,
    cf_fitted_bylearner_rows = cf_fitted_bylearner_rows,
    auxiliary_fitted_bylearner_k = auxiliary_fitted_bylearner_k
  )
}#CROSSPRED_COMPUTE_FOLD

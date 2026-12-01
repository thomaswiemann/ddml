# Prediction-level stacking and short-stacking =================================

#' Stack Out-of-Sample Base Learner Predictions
#'
#' @description Combines out-of-sample base learner predictions (2D matrices for
#'     scalar nuisances or 3D arrays for vector-valued nuisances) via fold-wise
#'     stacking or pooled short-stacking under a \code{\link{stack_loss}}
#'     specification.
#'
#' @inheritParams crosspred
#' @inheritParams ddml_plm
#' @param y Outcome vector of length \eqn{n} (number of observations) or
#'     numeric matrix with \eqn{n} rows.
#' @param cf_fitted_bylearner Out-of-sample base learner predictions across
#'     \eqn{M} base learners: either an \eqn{n \times M} matrix (scalar
#'     predictions, \eqn{d = 1}) or an \eqn{n \times d \times M} numeric array
#'     (\eqn{d \ge 1}).
#' @param cv_fitted_byfold Optional list (length \eqn{K}, the number of outer
#'     cross-fitting folds in \code{subsamples}) of inner out-of-fold
#'     prediction matrices or 3D arrays for each training fold.
#' @param cv_resid_byfold Optional list (length \eqn{K}) of inner
#'     cross-validation residual matrices (\eqn{d = 1}).
#' @param auxiliary_bylearner Optional list (length \eqn{K}) of per-learner
#'     auxiliary prediction matrices or 3D arrays.
#' @param weights Optional pre-computed ensemble weights (\eqn{M \times E}
#'     matrix or \eqn{M \times E \times K} array across \eqn{E} ensemble
#'     specifications). When supplied, weight optimization is skipped.
#'
#' @return A list containing \code{cf_fitted}, \code{weights},
#'     \code{ensemble_type}, \code{mspe}, \code{r2}, \code{cf_loss_bylearner},
#'     \code{cf_resid_bylearner}, \code{auxiliary_fitted},
#'     \code{cf_fitted_bylearner}, \code{auxiliary_fitted_bylearner},
#'     \code{cv_fitted_byfold}, and \code{cv_resid_byfold}.
#'
#' @export
stack_predictions <- function(y,
                              cf_fitted_bylearner,
                              ensemble_type = "nnls",
                              loss = stack_loss_mse(),
                              shortstack = FALSE,
                              subsamples = NULL,
                              cv_fitted_byfold = NULL,
                              cv_resid_byfold = NULL,
                              auxiliary_bylearner = NULL,
                              custom_ensemble_weights = NULL,
                              weights = NULL) {
  cf_info <- as_pred_array(cf_fitted_bylearner)
  cf_arr <- cf_info$arr
  was_2d <- cf_info$was_2d
  dims <- dim(cf_arr)
  nobs <- dims[1]
  d <- dims[2]
  nlearners <- dims[3]

  has_cv_fit <- !is.null(cv_fitted_byfold) &&
    any(!vapply(cv_fitted_byfold, is.null, logical(1)))
  has_cv_res <- !is.null(cv_resid_byfold) &&
    any(!vapply(cv_resid_byfold, is.null, logical(1)))
  has_inner_cv <- has_cv_fit || has_cv_res
  per_fold <- if (!is.null(weights)) {
    length(dim(weights)) == 3L
  } else {
    !shortstack && !is.null(subsamples) && (nlearners == 1L || has_inner_cv)
  }#IFELSE

  if (is.null(weights)) {
    if (per_fold) {
      K <- length(subsamples)
      ncustom <- n_custom(custom_ensemble_weights)
      nensb <- length(ensemble_type) + ncustom
      all_w <- vector("list", K)
      for (k in seq_len(K)) {
        train_idx <- setdiff(seq_len(nobs), subsamples[[k]])
        y_tr <- subset_y(y, train_idx)
        cv_fit_k <- if (length(cv_fitted_byfold) >= k) cv_fitted_byfold[[k]]
        cv_res_k <- if (length(cv_resid_byfold) >= k) cv_resid_byfold[[k]]
        if (nlearners > 1L && is.null(cv_fit_k) && is.null(cv_res_k)) {
          ew_k <- ensemble_weights(
            y_tr,
            type = rep("average", length(ensemble_type)),
            learners = vector("list", nlearners),
            custom_weights = custom_ensemble_weights,
            silent = TRUE,
            loss = loss)
          colnames(ew_k$weights)[seq_along(ensemble_type)] <- ensemble_type
        } else {
          cv_k <- if (nlearners == 1L) {
            list(cv_fitted = cf_arr[train_idx, , , drop = FALSE])
          } else {
            list(cv_fitted = cv_fit_k, cv_resid = cv_res_k)
          }#IFELSE
          ew_k <- ensemble_weights(
            y_tr,
            type = ensemble_type,
            cv_results = cv_k,
            custom_weights = custom_ensemble_weights,
            silent = TRUE,
            loss = loss)
        }#IFELSE
        all_w[[k]] <- ew_k$weights
      }#FOR
      ens_names <- colnames(all_w[[1]])
      weights <- array(0, dim = c(nlearners, nensb, K),
                       dimnames = list(NULL, ens_names,
                                       paste("sample fold ", seq_len(K))))
      for (k in seq_len(K)) {
        weights[, , k] <- all_w[[k]]
      }#FOR
    } else {
      ew <- ensemble_weights(
        y,
        type = ensemble_type,
        cv_results = list(cv_fitted = cf_fitted_bylearner),
        custom_weights = custom_ensemble_weights,
        silent = TRUE,
        loss = loss)
      weights <- ew$weights
    }#IFELSE
  }#IF

  ens_names <- if (length(dim(weights)) == 3L) {
    dimnames(weights)[[2]]
  } else {
    colnames(weights)
  }#IFELSE
  nensb <- if (length(dim(weights)) == 3L) dim(weights)[2] else ncol(weights)

  if (per_fold) {
    cf_ens_arr <- array(0, dim = c(nobs, d, nensb),
                        dimnames = list(dimnames(cf_arr)[[1]],
                                        dimnames(cf_arr)[[2]],
                                        ens_names))
    for (k in seq_along(subsamples)) {
      idx_k <- subsamples[[k]]
      w_k <- matrix(weights[, , k], nrow = nlearners, ncol = nensb,
                    dimnames = list(NULL, ens_names))
      cf_ens_arr[idx_k, , ] <- weight_predictions(
        cf_arr[idx_k, , , drop = FALSE], w_k, was_2d = FALSE)
    }#FOR
    cf_fitted <- if (was_2d) {
      out <- matrix(cf_ens_arr[, 1L, ], nrow = nobs, ncol = nensb)
      colnames(out) <- ens_names
      out
    } else {
      cf_ens_arr
    }#IFELSE
  } else {
    cf_fitted <- weight_predictions(cf_arr, weights, was_2d = was_2d)
    cf_ens_arr <- if (was_2d) as_pred_array(cf_fitted)$arr else cf_fitted
  }#IFELSE

  auxiliary_fitted <- weight_auxiliary(auxiliary_bylearner, weights)

  cf_loss_bylearner <- eval_loss(y, cf_arr, loss)
  mspe <- colMeans(cf_loss_bylearner)
  min_loss <- min(cf_loss_bylearner)
  if (nlearners > 1L) {
    ens_loss <- eval_loss(y, cf_ens_arr, loss)
    mspe <- c(mspe, colMeans(ens_loss))
    min_loss <- min(min_loss, ens_loss)
    names(mspe) <- c(paste0("learner_", seq_len(nlearners)), ens_names)
  }#IF
  r2 <- compute_r2(mspe, min_loss, y, subsamples, cf_arr, loss)

  cf_resid_bylearner <- if (was_2d && is.numeric(y) &&
                            (is.null(dim(y)) || ncol(as.matrix(y)) == 1L)) {
    drop(y) - as.matrix(cf_fitted_bylearner)
  }#IF

  list(cf_fitted = cf_fitted,
       weights = weights,
       ensemble_type = ens_names,
       mspe = mspe,
       r2 = r2,
       cf_loss_bylearner = cf_loss_bylearner,
       cf_resid_bylearner = cf_resid_bylearner,
       auxiliary_fitted = auxiliary_fitted,
       cf_fitted_bylearner = cf_fitted_bylearner,
       auxiliary_fitted_bylearner = auxiliary_bylearner,
       cv_fitted_byfold = cv_fitted_byfold,
       cv_resid_byfold = cv_resid_byfold)
}#STACK_PREDICTIONS

# Internal helpers =============================================================

weight_auxiliary <- function(auxiliary_bylearner, weights) {
  if (is.null(auxiliary_bylearner)) return(NULL)
  K <- length(auxiliary_bylearner)
  per_fold <- length(dim(weights)) == 3L
  nlearners <- if (per_fold) dim(weights)[1] else nrow(weights)
  nensb <- if (per_fold) dim(weights)[2] else ncol(weights)
  ens_names <- if (per_fold) dimnames(weights)[[2]] else colnames(weights)
  out <- vector("list", K)
  for (k in seq_len(K)) {
    if (is.null(auxiliary_bylearner[[k]])) next
    aux_info <- as_pred_array(auxiliary_bylearner[[k]])
    w_k <- if (per_fold) {
      matrix(weights[, , k], nrow = nlearners, ncol = nensb,
             dimnames = list(NULL, ens_names))
    } else {
      weights
    }#IFELSE
    out[[k]] <- weight_predictions(aux_info$arr, w_k, was_2d = aux_info$was_2d)
  }#FOR
  out
}#WEIGHT_AUXILIARY

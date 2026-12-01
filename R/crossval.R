#' Estimator of the Mean Squared Prediction Error Using Cross-Validation
#'
#' @family utilities
#'
#' @description Estimator of the mean squared prediction error of
#'     different learners using cross-validation.
#'
#' @details \code{crossval} estimates the mean squared prediction error
#'     (MSPE) of \eqn{J} base learners via \eqn{K}-fold
#'     cross-validation. It is the inner workhorse of the stacking
#'     machinery used by \code{\link{ensemble_weights}} to determine
#'     ensemble weights.
#'
#' Given a generic conditional expectation function \eqn{f_0(\cdot)}
#'     (e.g., \eqn{E[Y\vert X]}, \eqn{E[D\vert X]}), let
#'     \eqn{\{I_1, \ldots, I_K\}} be a \eqn{K}-fold partition of
#'     \eqn{\{1, \ldots, n\}} and let \eqn{\hat{f}_j^{(-k)}} denote
#'     learner \eqn{j} trained on all observations outside fold
#'     \eqn{I_k}. The out-of-sample residual for observation
#'     \eqn{i \in I_k} is
#'
#' \eqn{\hat{e}_{i,j} = y_i - \hat{f}_j^{(-k)}(X_i).}
#'
#' Since every observation belongs to exactly one fold, this yields a
#'     complete \eqn{n \times J} residual matrix. The cross-validated
#'     MSPE for learner \eqn{j} is
#'
#' \eqn{\widehat{\textrm{MSPE}}_j = n^{-1} \sum_{i=1}^{n} \hat{e}_{i,j}^2,}
#'
#' and the cross-validated \eqn{R^2} compares against the out-of-fold
#'     constant predictor \eqn{\bar{y}_{(-k)} = \vert I_{-k}\vert^{-1}
#'     \sum_{m \notin I_k} y_m}:
#'
#' \eqn{\hat{R}^2_j = 1 - \widehat{\textrm{MSPE}}_j \,/\,
#'     \widehat{\textrm{MSPE}}_0,}
#'
#' where \eqn{\widehat{\textrm{MSPE}}_0 = n^{-1} \sum_{k=1}^{K}
#'     \sum_{i \in I_k} (y_i - \bar{y}_{(-k)})^2} (and analogously using
#'     the cross-fitted constant minimizer under general non-negative
#'     \code{loss}).
#'
#' @inheritParams ddml_plm
#' @param y The outcome variable.
#' @param X A (sparse) matrix of predictive variables.
#' @param learners A single learner list with elements \code{what}
#'     and optional \code{args}, or a list of learner lists, each
#'     containing:
#'     \describe{
#'         \item{\code{what}}{The base learner function. The function
#'             must be such that it predicts a named input \code{y}
#'             using a named input \code{X}.}
#'         \item{\code{args}}{Optional arguments to be passed to
#'             \code{what}.}
#'         \item{\code{assign_X}}{An optional vector of column indices
#'             corresponding to variables in \code{X} that are passed
#'             to the base learner.}
#'     }
#'     Omission of the \code{args} element results in default arguments being
#'     used in \code{what}. Omission of \code{assign_X}
#'     results in inclusion of all predictive variables in \code{X}.
#' @param cv_folds Number of folds used for cross-validation.
#' @param cv_subsamples List of vectors with sample indices for
#'     cross-validation.
#' @param parallel An optional named list with parallel processing
#'     options. When \code{NULL} (the default), computation is
#'     sequential. Supported fields:
#'     \describe{
#'         \item{\code{cores}}{Number of cores to use.}
#'         \item{\code{export}}{Character vector of object names to
#'             export to parallel workers (for custom learners that
#'             reference global objects).}
#'         \item{\code{packages}}{Character vector of additional
#'             package names to load on workers (for custom learners
#'             that use packages not imported by \code{ddml}).}
#'     }
#' @param loss A \code{\link{stack_loss}} object specifying the evaluation
#'     loss. Default is \code{\link{stack_loss_mse}()}.
#'
#' @return \code{crossval} returns a list containing the following components:
#'     \describe{
#'         \item{\code{mspe}}{A vector of out-of-sample loss estimates,
#'             each corresponding to a base learner (in chronological
#'             order).}
#'         \item{\code{r2}}{A vector of cross-validated \eqn{R^2}
#'             values, each corresponding to a base learner (in
#'             chronological order).}
#'         \item{\code{cv_fitted}}{A matrix of out-of-sample predictions,
#'             each column corresponding to a base learner (in
#'             chronological order).}
#'         \item{\code{cv_resid}}{A matrix of out-of-sample residuals,
#'             each column corresponding to a base learner (in
#'             chronological order).}
#'         \item{\code{cv_loss}}{A matrix of per-observation out-of-sample
#'             losses, each column corresponding to a base learner.}
#'         \item{\code{cv_subsamples}}{Pass-through of
#'             \code{cv_subsamples}. See above.}
#'     }
#' @export
#'
#' @examples
#' # Construct variables from the included Angrist & Evans (1998) data
#' y <- AE98[, "worked"]
#' X <- AE98[, c("morekids", "age","agefst","black","hisp","othrace","educ")]
#'
#' # Compare ols, lasso, and ridge using 4-fold cross-validation
#' cv_res <- crossval(y, X,
#'                    learners = list(list(what = ols),
#'                                    list(what = mdl_glmnet),
#'                                    list(what = mdl_glmnet,
#'                                         args = list(alpha = 0))),
#'                    cv_folds = 4,
#'                    silent = TRUE)
#' cv_res$mspe
crossval <- function(y, X,
                     learners,
                     cv_folds = 10,
                     cluster_variable = seq_len(NROW(y)),
                     cv_subsamples = NULL,
                     silent = FALSE,
                     parallel = NULL,
                     loss = stack_loss_mse()) {
  learners <- normalize_learners(learners)

  validate_inputs(y = y, X = X, learners = learners)

  nlearners <- length(learners)

  indx <- get_crossfit_indices(cluster_variable,
                               sample_folds = cv_folds,
                               subsamples = cv_subsamples)
  cv_subsamples <- indx$subsamples
  cv_folds <- length(cv_subsamples)
  unlisted <- unlist(cv_subsamples)
  nobs <- length(unlisted)

  cv_fun <- function(x) {
    j <- (x - 1) %/% cv_folds + 1
    i <- (x - 1) %% cv_folds + 1
    fold_x <- cv_subsamples[[i]]
    crossval_compute(test_sample = fold_x,
                     learner = learners[[j]],
                     y, X)
  }#CV_FUN

  njobs <- cv_folds * nlearners
  cv_res <- with_parallel(njobs, cv_fun, parallel, silent)

  ord <- order(unlisted)
  y_eval <- subset_y(y, unlisted[ord])
  d <- ncol(cv_res[[1]])
  if (d == 1L) {
    cv_fitted <- matrix(0, nobs, nlearners)
    for (j in seq_len(nlearners)) {
      idx_j <- ((j - 1L) * cv_folds + 1L):(j * cv_folds)
      mat_j <- do.call(rbind, cv_res[idx_j])
      cv_fitted[, j] <- mat_j[ord, 1L]
    }#FOR
    cv_resid <- if (is.null(dim(y_eval)) || ncol(y_eval) == 1L) {
      as.numeric(y_eval) - cv_fitted
    }#IF
  } else {
    cv_fitted <- array(0, dim = c(nobs, d, nlearners))
    for (j in seq_len(nlearners)) {
      idx_j <- ((j - 1L) * cv_folds + 1L):(j * cv_folds)
      mat_j <- do.call(rbind, cv_res[idx_j])
      cv_fitted[, , j] <- mat_j[ord, , drop = FALSE]
    }#FOR
    cv_resid <- NULL
  }#IFELSE

  cv_arr <- as_oof_array(cv_fitted)$arr
  cv_loss <- eval_loss(y_eval, cv_arr, loss)
  mspe <- colMeans(cv_loss)

  list(mspe = mspe,
       r2 = compute_r2(mspe, min(cv_loss), y, cv_subsamples, cv_arr, loss),
       cv_fitted = cv_fitted,
       cv_resid = cv_resid,
       cv_loss = cv_loss,
       cv_subsamples = cv_subsamples)
}#CROSSVAL

# Complementary functions ======================================================
crossval_compute <- function(test_sample, learner,
                             y, X) {
  assign_X <- if (is.null(learner$assign_X)) seq_len(ncol(X))
    else learner$assign_X
  mdl_fit <- fit_learner(learner,
                         subset_y(y, -test_sample),
                         X[-test_sample, , drop = FALSE])
  cv_fitted <- stats::predict(mdl_fit,
                              X[test_sample, assign_X,
                                drop = FALSE])
  if (!is.matrix(cv_fitted)) cv_fitted <- as.matrix(cv_fitted)
  cv_fitted
}#CROSSVAL_COMPUTE

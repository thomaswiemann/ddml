#' Cross-Validation for Base Learners
#'
#' @family utilities
#'
#' @description Computes out-of-sample predictions and evaluation
#'     losses for base learners via cross-validation.
#'
#' @details \code{crossval} evaluates the out-of-sample loss of \eqn{M}
#'     base learners (\code{length(learners)}) via
#'     \eqn{K_{\mathrm{cv}}}-fold cross-validation (\code{cv_folds}).
#'     It is the inner workhorse used by
#'     \code{\link{ensemble_weights}} to determine stacking weights.
#'
#' Given data \eqn{\{(y_i, X_i)\}_{i=1}^{n}}, loss function
#'     \eqn{L(y, f)} (\code{loss}), and target
#'     \eqn{f_0(X) = \arg\min_f E[L(y, f(X))]} (so
#'     \eqn{f_0(X) = E[y \mid X]} under default squared-error loss),
#'     let \eqn{\{I_v\}_{v=1}^{K_{\mathrm{cv}}}} partition
#'     \eqn{\{1, \ldots, n\}} with training complements
#'     \eqn{I_v^c = \{1, \ldots, n\} \setminus I_v}, and let
#'     \eqn{\hat{f}_{j,-v}(X_i) \in \mathbb{R}^d} (\eqn{d \ge 1})
#'     denote base learner \eqn{j \in \{1, \ldots, M\}} fit on
#'     \eqn{I_v^c}. The cross-validated mean loss for learner \eqn{j}
#'     (returned in \code{mspe}) is
#'
#' \deqn{\bar{L}_j = \frac{1}{n} \sum_{v=1}^{K_{\mathrm{cv}}}
#'   \sum_{i \in I_v} L\!\left(y_i, \hat{f}_{j,-v}(X_i)\right).}
#'
#' For scalar predictions (\eqn{d = 1}) under default squared-error
#'     loss \eqn{L(y, f) = (y - f)^2},
#'     \eqn{\hat{e}_{i,j} = y_i - \hat{f}_{j,-v}(X_i)} (\eqn{i \in I_v})
#'     is the out-of-sample residual (\code{cv_resid}) and
#'     \eqn{\bar{L}_j = \frac{1}{n} \sum_{i=1}^{n} \hat{e}_{i,j}^2} is
#'     the mean squared prediction error (MSPE).
#'
#' The cross-validated out-of-sample \eqn{R^2} (\code{r2}) compares
#'     \eqn{\bar{L}_j} against the cross-fitted constant predictor
#'     \eqn{\hat{c}_{-v} \in \arg\min_{c} \vert I_v^c\vert^{-1}
#'     \sum_{i' \in I_v^c} L(y_{i'}, c)} (which equals the
#'     training-fold mean \eqn{\bar{y}_{-v}} under squared error):
#'
#' \deqn{\hat{R}^2_j = 1 - \frac{\bar{L}_j}{\bar{L}_0}, \qquad
#'   \bar{L}_0 = \frac{1}{n} \sum_{v=1}^{K_{\mathrm{cv}}}
#'   \sum_{i \in I_v} L(y_i, \hat{c}_{-v}),}
#'
#' returning \code{NA} when \eqn{L} takes negative values.
#'
#' @inheritParams ddml_plm
#' @param y Outcome vector of length \eqn{n} (or an \eqn{n}-row numeric
#'     matrix for vector-valued losses).
#' @param X A (sparse) matrix of predictive variables with \eqn{n} rows.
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
#'         \item{\code{mspe}}{A numeric vector of cross-validated mean
#'             losses \eqn{\bar{L}_j} (mean squared prediction errors
#'             under default \code{loss}), one per base learner.}
#'         \item{\code{r2}}{A numeric vector of cross-validated
#'             out-of-sample \eqn{R^2} values \eqn{\hat{R}^2_j}, one per
#'             base learner (\code{NA} when \code{loss} takes negative
#'             values).}
#'         \item{\code{cv_fitted}}{An \eqn{n \times M} matrix (or
#'             \eqn{n \times d \times M} 3D array when predictions have
#'             dimension \eqn{d > 1}) of out-of-sample predictions across
#'             the \eqn{M} base learners.}
#'         \item{\code{cv_resid}}{An \eqn{n \times M} matrix of
#'             out-of-sample residuals (\code{y - cv_fitted}), or
#'             \code{NULL} when \eqn{d > 1}.}
#'         \item{\code{cv_loss}}{An \eqn{n \times M} matrix of
#'             per-observation out-of-sample losses.}
#'         \item{\code{cv_subsamples}}{List of fold index vectors used
#'             for cross-validation.}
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

  cv_arr <- as_pred_array(cv_fitted)$arr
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

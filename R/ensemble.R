#' Stacking Estimator Using Combinations of Base Learners
#'
#' @family utilities
#'
#' @description Computes an ensemble of learners based on the specified
#'     aggregation type and computes cross-validated out-of-sample
#'     predictions to inform the weights.
#'
#' @param y The outcome variable.
#' @param X The feature matrix.
#' @param type A character string indicating the type of ensemble to compute.
#'     Default is \code{"average"}.
#' @param learners A list of base learners. See
#'     \code{\link{ddml_plm}} for the full specification.
#' @param cv_folds Number of cross-validation folds.
#' @param cv_subsamples Optional list of subsamples for cross-validation.
#' @param cv_results Optional pre-computed cross-validation results.
#' @param custom_weights Optional custom weights matrix.
#' @param silent A boolean indicating whether to suppress progress messages.
#' @param loss A \code{\link{stack_loss}} object specifying the stacking loss.
#'     Default is \code{\link{stack_loss_mse}()}.
#'
#' @return An object of class \code{ensemble} containing:
#'     \describe{
#'         \item{\code{mdl_fits}}{List of fitted base learners.}
#'         \item{\code{weights}}{Computed ensemble weights.}
#'         \item{\code{learners}}{The base learners used.}
#'         \item{\code{cv_results}}{Cross-validation results if
#'             computed.}
#'         \item{\code{mean_y}}{Mean of the outcome variable.}
#'         \item{\code{constant_y}}{Boolean indicating if y is
#'             constant.}
#'     }
#' @export
#'
#' @examples
#' \donttest{
#' # Construct variables from the included Angrist & Evans (1998) data
#' y <- AE98[, "worked"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#'
#' # Fit an ensemble of ols, lasso, and ridge
#' ens_fit <- ensemble(y, X,
#'                     type = "nnls",
#'                     learners = list(list(what = ols),
#'                                     list(what = mdl_glmnet),
#'                                     list(what = mdl_glmnet,
#'                                          args = list(alpha = 0))),
#'                     cv_folds = 5,
#'                     silent = TRUE)
#' ens_fit$weights
#' predict(ens_fit, newdata = X)[1:5]
#' }
ensemble <- function(y, X,
                     type = "average",
                     learners,
                     cv_folds = 5,
                     cv_subsamples = NULL,
                     cv_results = NULL,
                     custom_weights = NULL,
                     silent = FALSE,
                     loss = stack_loss_mse()) {
  # Normalize learner specs
  learners <- normalize_learners(learners)

  # Wrap single-learner spec into a 1-element list
  if (is_single_learner(learners)) {
    learners <- list(learners)
  }#IF

  # Data parameters
  nlearners <- length(learners)

  # Constant-y: return trivial average weights of correct shape
  if (is.null(dim(y)) && length(unique(y)) == 1) {
    warning(paste("Outcome variable y is constant. Ensemble will",
                  "return mean(y) for all predictions."),
            call. = FALSE)
    nensb <- length(type) + n_custom(custom_weights)
    weights <- matrix(1 / nlearners, nlearners, nensb)
    colnames(weights) <- c(type, colnames(custom_weights))
    output <- list(
      mdl_fits = NULL,
      weights = weights,
      learners = learners,
      cv_results = NULL,
      mean_y = mean(y),
      constant_y = TRUE)
    class(output) <- "ensemble"
    return(output)
  }#IF

  # Compute ensemble weights
  ens_w_res <- ensemble_weights(y, X,
                                type = type, learners = learners,
                                cv_folds = cv_folds,
                                cv_subsamples = cv_subsamples,
                                cv_results = cv_results,
                                custom_weights = custom_weights,
                                silent = silent,
                                loss = loss)
  weights <- ens_w_res$weights
  cv_results <- ens_w_res$cv_results
  # Warn if all learner weights are zero across ensemble columns
  if (!any(rowSums(abs(weights)) > 0)) {
    warning("None of the learners are assigned positive stacking ",
            "weights.", call. = FALSE)
  }#IF

  # Fit all base learners
  mdl_fits <- rep(list(NULL), nlearners)
  for (m in seq_len(nlearners)) {
    if (is.null(learners[[m]]$assign_X))
      learners[[m]]$assign_X <- seq_len(ncol(X))
    mdl_fits[[m]] <- fit_learner(learners[[m]], y, X)
  }#FOR

  # Organize and return output
  mean_y <- if (is.null(dim(y))) mean(y) else colMeans(y)
  output <- list(mdl_fits = mdl_fits, weights = weights,
                 learners = learners, cv_results = cv_results,
                 mean_y = mean_y, constant_y = FALSE)
  class(output) <- "ensemble"
  return(output)
}#ENSEMBLE

# Complementary methods ========================================================

#' Predict Method for \code{ensemble} Objects
#'
#' @param object A fitted \code{ensemble} object.
#' @param newdata A feature matrix for prediction.
#' @param ... Currently unused.
#' @param type Character; \code{"ensemble"} (default) returns
#'     weighted ensemble predictions, \code{"bylearner"} returns
#'     the raw per-learner prediction matrix.
#'
#' @return A matrix (or 3D array for multi-column outcomes) of predictions.
#'     When \code{type = "ensemble"}, one column/slice per ensemble type; when
#'     \code{type = "bylearner"}, one column/slice per base learner.
#'
#' @exportS3Method
predict.ensemble <- function(object, newdata, ...,
                             type = "ensemble") {
  type <- match.arg(type, c("ensemble", "bylearner"))
  nlearners <- length(object$learners)
  if (!is.null(object$constant_y) && object$constant_y) {
    ncols <- if (type == "bylearner") nlearners
      else ncol(object$weights)
    return(matrix(object$mean_y, nrow(newdata), ncols))
  }#IF
  preds <- lapply(seq_len(nlearners), function(m) {
    assign_X <- object$learners[[m]]$assign_X
    fitted <- stats::predict(object$mdl_fits[[m]],
                             newdata = newdata[, assign_X, drop = FALSE])
    methods::as(fitted, "matrix")
  })#LAPPLY
  d <- ncol(preds[[1]])
  if (d == 1L) {
    fitted_mat <- matrix(unlist(preds), nrow = nrow(newdata), ncol = nlearners)
    if (type == "bylearner") return(fitted_mat)
    return(fitted_mat %*% object$weights)
  }#IF
  fitted_arr <- array(0, dim = c(nrow(newdata), d, nlearners))
  for (m in seq_len(nlearners)) {
    fitted_arr[, , m] <- preds[[m]]
  }#FOR
  if (type == "bylearner") return(fitted_arr)
  weight_predictions(fitted_arr, object$weights, was_2d = FALSE)
}#PREDICT.ENSEMBLE

# Complementary functions ======================================================

#' Compute Stacking Weights for Base Learners
#'
#' @family utilities
#'
#' @description Computes the stacking weights for an ensemble of base learners
#'     using cross-validated out-of-sample predictions.
#'
#' @details Given \eqn{M} base learners and cross-validated out-of-fold
#'     predictions \eqn{\hat{f}_{j,-v}(X_i)} (\eqn{j = 1, \ldots, M};
#'     \eqn{i \in I_v}, \eqn{v = 1, \ldots, K_{\mathrm{cv}}}), solves
#'     \eqn{\min_{w} n^{-1} \sum_{v=1}^{K_{\mathrm{cv}}} \sum_{i \in I_v}
#'     L(y_i, \sum_{j=1}^{M} w_j \hat{f}_{j,-v}(X_i))} under \code{loss}
#'     \eqn{L} subject to the constraint
#'     selected by \code{type}: \code{"average"} (\eqn{w_j = 1/M}),
#'     \code{"singlebest"} (unit weight on the minimum-loss learner),
#'     \code{"ols"} (unconstrained \eqn{w \in \mathbb{R}^M}),
#'     \code{"nnls"} (\eqn{w_j \ge 0}), or \code{"nnls1"}
#'     (\eqn{w_j \ge 0}, \eqn{\sum_{j=1}^{M} w_j = 1}).
#'
#' @param y The outcome variable.
#' @param X The feature matrix.
#' @param type A character string or vector indicating the type(s) of ensemble
#'     weights to compute. Default is \code{"average"}.
#' @param learners Optional list of base learners.
#'     Required when \code{cv_results} is not supplied (learners are
#'     needed to run cross-validation). When \code{cv_results} is
#'     supplied, \code{learners} may be omitted; the number of
#'     learners is inferred from the cross-validation residuals.
#'     See \code{\link{ddml_plm}} for the full specification.
#' @param cv_folds Number of cross-validation folds.
#' @param cv_subsamples Optional list of subsamples for cross-validation.
#' @param cv_results Optional pre-computed cross-validation results.
#' @param custom_weights Optional custom weights matrix.
#' @param silent A boolean indicating whether to suppress progress messages.
#' @param loss A \code{\link{stack_loss}} object specifying the stacking loss.
#'     Default is \code{\link{stack_loss_mse}()}.
#'
#' @return A list containing:
#'     \describe{
#'         \item{\code{weights}}{A matrix of computed ensemble
#'             weights.}
#'         \item{\code{cv_results}}{Cross-validation results used
#'             for computing weights.}
#'     }
#' @export
#'
#' @examples
#' \donttest{
#' y <- AE98[, "worked"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#'
#' # Compute stacking weights via NNLS
#' ew <- ensemble_weights(y, X,
#'                        type = "nnls",
#'                        learners = list(list(what = ols),
#'                                        list(what = mdl_glmnet)),
#'                        cv_folds = 5,
#'                        silent = TRUE)
#' ew$weights
#' }
ensemble_weights <- function(y, X = NULL,
                             type = "average",
                             learners = NULL,
                             cv_folds = 5,
                             cv_subsamples = NULL,
                             cv_results = NULL,
                             custom_weights = NULL,
                             silent = FALSE,
                             loss = stack_loss_mse()) {
  # Data parameters
  oof_info <- NULL
  if (!is.null(cv_results)) {
    if (!is.null(cv_results$cv_fitted)) {
      oof_info <- as_pred_array(cv_results$cv_fitted)
      nlearners <- dim(oof_info$arr)[3]
    } else {
      nlearners <- ncol(cv_results$cv_resid)
    }#IFELSE
  } else {
    nlearners <- length(learners)
  }#IFELSE
  ncustom <- n_custom(custom_weights)
  ntype <- length(type)

  # Single learner: trivial weight of 1, skip cross-validation
  if (nlearners == 1) {
    weights <- matrix(1, 1, ntype + ncustom)
    if (ncustom > 0)
      weights[, (ntype + 1):(ntype + ncustom)] <- custom_weights
    if (ncustom > 0 && is.null(colnames(custom_weights)))
      colnames(custom_weights) <- paste0("custom_", seq_len(ncustom))
    colnames(weights) <- c(type, colnames(custom_weights))
    return(list(weights = weights, cv_results = NULL))
  }#IF

  # Check whether cross-validation is needed for data-driven weights
  cv_stacking <- c("ols", "nnls", "nnls1", "singlebest")
  if (any(cv_stacking %in% type) && is.null(cv_results)) {
    cv_results <- crossval(y, X,
                           learners = learners,
                           cv_folds = cv_folds,
                           cv_subsamples = cv_subsamples,
                           silent = silent,
                           loss = loss)
    oof_info <- as_pred_array(cv_results$cv_fitted)
  }#IF

  use_mse_closed <- identical(loss$name, "mse") &&
    (is.null(oof_info) || dim(oof_info$arr)[2] == 1L) &&
    (is.null(dim(y)) || ncol(as.matrix(y)) == 1L)

  # Compute weights for each ensemble type via dispatch
  weights <- matrix(0, nlearners, ntype + ncustom)
  if (use_mse_closed) {
    if (any(cv_stacking %in% type) && is.null(cv_results$cv_resid)) {
      cv_results$cv_resid <- as.numeric(y) - oof_info$arr[, 1, ]
    }#IF
    for (k in seq_len(ntype)) {
      weights[, k] <- compute_w(type[k], nlearners,
                                cv_results, y)
    }#FOR
  } else {
    if (any(cv_stacking %in% type)) {
      if (is.null(oof_info)) {
        oof_info <- as_pred_array(as.numeric(y) - cv_results$cv_resid)
      }#IF
      oof_loss_means <- colMeans(eval_loss(y, oof_info$arr, loss))
    } else {
      oof_info <- list(arr = array(0, dim = c(NROW(y), 1L, nlearners)))
      oof_loss_means <- NULL
    }#IFELSE
    for (k in seq_len(ntype)) {
      weights[, k] <- compute_w_loss(type[k], y, oof_info$arr,
                                     oof_loss_means, loss)
    }#FOR
  }#IFELSE

  # Append custom weights
  if (ncustom > 0) {
    weights[, (ntype + 1):(ntype + ncustom)] <- custom_weights
  }#IF
  if (ncustom > 0 && is.null(colnames(custom_weights))) {
    colnames(custom_weights) <- paste0("custom_", seq_len(ncustom))
  }#IF
  colnames(weights) <- c(type, colnames(custom_weights))

  list(weights = weights, cv_results = cv_results)
}#ENSEMBLE_WEIGHTS

# Weight-type dispatch: maps a type string to a weight vector.
compute_w <- function(type, nlearners, cv_results, y) {
  switch(type,
    average = rep(1 / nlearners, nlearners),
    nnls1   = compute_w_nnls1(nlearners, cv_results),
    nnls    = compute_w_nnls(cv_results, y),
    ols     = compute_w_ols(cv_results, y),
    singlebest = compute_w_singlebest(nlearners, cv_results))
}#COMPUTE_W

#' @noRd
compute_w_nnls1 <- function(nlearners, cv_results) {
  # Empirical CV residual cross-products can be rank-deficient under collinearity.
  sq_resid <- Matrix::crossprod(cv_results$cv_resid)
  A <- cbind(matrix(1, nlearners, 1), diag(1, nlearners))
  r <- tryCatch(
    quadprog::solve.QP(Dmat = Matrix::nearPD(sq_resid)$mat,
                       dvec = matrix(0, nlearners, 1),
                       Amat = A,
                       bvec = c(1, rep(0, nlearners)),
                       meq = 1),
    error = function(e) {
      warning("nnls1 weight optimization failed: ",
              conditionMessage(e),
              ". Falling back to equal weights.",
              call. = FALSE)
      NULL
    })#TRYCATCH
  if (!is.null(r)) r$solution
  else rep(1 / nlearners, nlearners)
}#COMPUTE_W_NNLS1

# Unconstrained non-negative least squares (Wolpert-style).
# Unlike nnls1, weights are NOT normalized to sum to 1.
#' @noRd
compute_w_nnls <- function(cv_results, y) {
  cv_fitted <- as.numeric(y) - cv_results$cv_resid
  nnls::nnls(cv_fitted, y)$x
}#COMPUTE_W_NNLS

#' @noRd
compute_w_ols <- function(cv_results, y) {
  cv_fitted <- as.numeric(y) - cv_results$cv_resid
  ols(y, cv_fitted, const = FALSE)$coef
}#COMPUTE_W_OLS

#' @noRd
compute_w_singlebest <- function(nlearners, cv_results) {
  mdl_min <- which.min(Matrix::colMeans(cv_results$cv_resid^2))
  mdl_min <- (seq_len(nlearners))[mdl_min]
  w <- rep(0, nlearners)
  w[mdl_min] <- 1
  w
}#COMPUTE_W_SINGLEBEST

# General smooth convex weight solvers =========================================

# Euclidean projection onto the probability simplex {w >= 0, sum(w) = 1}.
project_simplex <- function(v) {
  u <- sort(v, decreasing = TRUE)
  cssv <- cumsum(u) - 1
  rho <- max(which(u - cssv / seq_along(u) > 0))
  theta <- cssv[rho] / rho
  pmax(v - theta, 0)
}#PROJECT_SIMPLEX

compute_w_loss <- function(type, y, oof_arr, oof_loss_means, loss) {
  J <- dim(oof_arr)[3]
  if (type == "average") {
    return(rep(1 / J, J))
  }#IF
  j_best <- which.min(oof_loss_means)
  e_best <- numeric(J)
  e_best[j_best] <- 1
  if (type == "singlebest") {
    return(e_best)
  }#IF

  if (type %in% c("nnls", "ols") && any(is.finite(loss$domain))) {
    stop("Ensemble type '", type, "' requires an unbounded loss domain; ",
         "use 'nnls1', 'singlebest', or 'average'.", call. = FALSE)
  }#IF

  dims <- dim(oof_arr)
  n <- dims[1]
  d <- dims[2]
  oof_flat <- matrix(oof_arr, nrow = n * d, ncol = J)

  obj_fn <- function(w) {
    pred_w <- matrix(oof_flat %*% w, nrow = n, ncol = d)
    mean(loss$fun(y, pred_w))
  }#OBJ_FN

  grad_fn <- if (!is.null(loss$grad)) {
    function(w) {
      pred_w <- matrix(oof_flat %*% w, nrow = n, ncol = d)
      G <- as.matrix(loss$grad(y, pred_w))
      as.numeric(crossprod(oof_flat, as.vector(G))) / n
    }#GRAD_FN
  } else {
    function(w) {
      eps <- 1e-6
      g <- numeric(J)
      for (j in seq_len(J)) {
        w_up <- w
        w_dn <- w
        w_up[j] <- w_up[j] + eps
        w_dn[j] <- w_dn[j] - eps
        g[j] <- (obj_fn(w_up) - obj_fn(w_dn)) / (2 * eps)
      }#FOR
      g
    }#GRAD_FN
  }#IFELSE

  w_simplex <- solve_w_simplex(J, e_best, oof_loss_means[j_best],
                               obj_fn, grad_fn)
  if (type == "nnls1") {
    return(w_simplex)
  }#IF

  if (type == "nnls") {
    opt <- stats::optim(
      par = w_simplex,
      fn = obj_fn,
      gr = grad_fn,
      method = "L-BFGS-B",
      lower = rep(0, J),
      control = list(factr = 1e4, maxit = 500))
    return(pmax(opt$par, 0))
  }#IF

  if (type == "ols") {
    ridge <- 1e-12
    opt <- stats::optim(
      par = w_simplex,
      fn = function(w) obj_fn(w) + 0.5 * ridge * sum(w^2),
      gr = function(w) grad_fn(w) + ridge * w,
      method = "BFGS",
      control = list(reltol = 1e-14, maxit = 500))
    return(as.numeric(opt$par))
  }#IF

  stop("Unknown ensemble type: ", type, call. = FALSE)
}#COMPUTE_W_LOSS

# Spectral projected gradient on the unit simplex with Armijo backtracking.
solve_w_simplex <- function(J, e_best, f_best, obj_fn, grad_fn) {
  w_unif <- rep(1 / J, J)
  w_hot <- 0.8 * e_best + 0.2 * w_unif
  f_unif <- obj_fn(w_unif)
  f_hot <- obj_fn(w_hot)
  if (f_hot < f_unif) {
    w <- w_hot
    f_w <- f_hot
  } else {
    w <- w_unif
    f_w <- f_unif
  }#IFELSE

  g <- grad_fn(w)
  alpha <- 1 / max(1, sqrt(sum(g^2)))

  for (iter in seq_len(500L)) {
    if (max(abs(project_simplex(w - g) - w)) < 1e-8) break
    d <- project_simplex(w - alpha * g) - w
    slope <- sum(g * d)
    if (slope >= 0) break

    step <- 1
    f_try <- obj_fn(w + d)
    while (step > 1e-12 && (!is.finite(f_try) || f_try > f_w + 1e-4 * step * slope)) {
      step <- 0.5 * step
      f_try <- obj_fn(w + step * d)
    }#WHILE

    w_new <- project_simplex(w + step * d)
    f_new <- obj_fn(w_new)
    s <- w_new - w
    if (max(abs(s)) < 1e-10) {
      w <- w_new
      f_w <- f_new
      break
    }#IF

    g_new <- grad_fn(w_new)
    y_diff <- g_new - g
    sy <- sum(s * y_diff)
    alpha <- if (sy > 1e-14) {
      min(max(sum(s * s) / sy, 1e-6), 1e6)
    } else {
      1
    }#IFELSE

    w <- w_new
    f_w <- f_new
    g <- g_new
  }#FOR

  if (!is.finite(f_w) || f_best < f_w) e_best else w
}#SOLVE_W_SIMPLEX

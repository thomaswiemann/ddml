# glmnet =======================================================================

#' Wrapper for glmnet::glmnet()
#'
#' @family ml_wrapper
#'
#' @seealso [glmnet::glmnet()],[glmnet::cv.glmnet()]
#'
#' @description Simple wrapper for [glmnet::glmnet()] and [glmnet::cv.glmnet()].
#'
#' @param y The outcome variable.
#' @param X The (sparse) feature matrix.
#' @param cv Boolean to indicate use of lasso with cross-validated penalty.
#' @param ... Additional arguments passed to [glmnet::glmnet()],
#'     [glmnet::cv.glmnet()], or
#'     \code{\link[glmnet:predict.glmnet]{predict.glmnet}}.
#'
#' @return \code{mdl_glmnet} returns an object of S3 class \code{mdl_glmnet} as
#'     a simple mask of the return object of [glmnet::glmnet()] or
#'     [glmnet::cv.glmnet()].
#' @export
#'
#' @references
#' Friedman J, Hastie T, Tibshirani R (2010). "Regularization Paths for
#'     Generalized Linear Models via Coordinate Descent." Journal of Statistical
#'     Software, 33(1), 1-22.
#'
#' Simon N, Friedman J, Hastie T, Tibshirani R (2011). "Regularization Paths for
#'     Cox's Proportional Hazards Model via Coordinate Descent." Journal of
#'     Statistical Software, 39(5), 1-13.
#'
#' @examples
#' X <- matrix(rnorm(1000), 100, 10)
#' glmnet_fit <- mdl_glmnet(rnorm(100), X)
#' class(glmnet_fit)
#' head(predict(glmnet_fit, newdata = X))
mdl_glmnet <- function(y, X,
                       cv = TRUE,
                       ...){
  # Either compute glmnet with given lambda or determine lambda with cv.
  if (cv) {
    mdl_fit <- glmnet::cv.glmnet(x = X, y = y, ...)
  } else {
    mdl_fit <- glmnet::glmnet(x = X, y = y, ...)
  }#IFELSE

  # Set custom S3 class
  class(mdl_fit) <- c("mdl_glmnet", class(mdl_fit))
  return(mdl_fit)
}#MDL_GLMNET

#' @rdname mdl_glmnet
#'
#' @param object A fitted \code{mdl_glmnet} object.
#' @param newdata A (sparse) feature matrix for prediction.
#'
#' @return \code{predict.mdl_glmnet} returns a numeric matrix of predicted
#'     values.
#'
#' @exportS3Method
predict.mdl_glmnet <- function(object, newdata = NULL, ...){
  # Check whether cv.glmnet was run
  cv <- inherits(object, "cv.glmnet")
  class(object) <- class(object)[-1]
  # Compute predictions
  if (cv) {
    # CV mode: select MSE-minimizing lambda from the CV path
    which_lambda <- which.min(object$cvm)
    # Predict using glmnet prediction method
    fitted <- stats::predict(object$glmnet.fit, newx = newdata,
                             s = object$lambda[which_lambda],
                             type = "response", ...)
  } else {
    # Non-CV mode: select the least-regularizing (last) lambda
    which_lambda <- length(object$lambda)
    # Predict using glmnet prediction method
    fitted <- stats::predict(object, newx = newdata,
                             s = object$lambda[which_lambda],
                             type = "response", ...)
  }#IFELSE

  return(fitted)
}#PREDICT.MDL_GLMNET

# xgboost ======================================================================

#' Wrapper for xgboost::xgboost()
#'
#' @family ml_wrapper
#'
#' @seealso [xgboost::xgboost()]
#'
#' @description Simple wrapper for [xgboost::xgboost()] with some changes to the
#'     default arguments.
#'
#' @inheritParams xgboost::xgboost
#' @param y The outcome variable.
#' @param X The (sparse) feature matrix.
#' @param ... Additional arguments passed to [xgboost::xgboost()] or
#'     \code{\link[xgboost:predict.xgb.Booster]{predict.xgb.Booster}}.
#'
#' @return \code{mdl_xgboost} returns an object of S3 class \code{mdl_xgboost}
#'     as a simple mask to the return object of [xgboost::xgboost()].
#' @export
#'
#' @references
#' Chen T, Guestrin C (2011). "Xgboost: A Scalable Tree Boosting System."
#' Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge
#' Discovery and Data Mining, 785-794.
#'
#' @examples
#' X <- matrix(rnorm(150), 50, 3)
#' xgboost_fit <- mdl_xgboost(rnorm(50), X, nrounds = 1)
#' class(xgboost_fit)
#' head(predict(xgboost_fit, newdata = X))
mdl_xgboost <- function(y, X,
                        nrounds = 500, nthreads = 1L, verbosity = 0,
                        ...) {
  dots <- list(...)

  obj <- if (!is.null(dots$objective)) dots$objective else dots$params$objective
  if (!is.null(obj) && grepl("^(binary|multi):", obj) && !is.factor(y)) {
    y <- as.factor(y)
  }#IF

  mdl_fit <- do.call(xgboost::xgboost,
                     c(list(x = X, y = y, nrounds = nrounds,
                            nthreads = nthreads,
                            verbosity = verbosity), dots))
  class(mdl_fit) <- c("mdl_xgboost", class(mdl_fit))
  return(mdl_fit)
}#MDL_XGBOOST

#' @rdname mdl_xgboost
#'
#' @param object A fitted \code{mdl_xgboost} object.
#' @param newdata A (sparse) feature matrix for prediction.
#'
#' @return \code{predict.mdl_xgboost} returns a numeric vector of predicted
#'     values.
#'
#' @exportS3Method
predict.mdl_xgboost <- function(object, newdata = NULL, ...){
  # Predict using xgb.Booster prediction method.
  class(object) <- class(object)[-1]
  stats::predict(object, newdata, ...)
}#PREDICT.MDL_XGBOOST

# ranger =======================================================================

#' Wrapper for ranger::ranger()
#'
#' @family ml_wrapper
#'
#' @seealso [ranger::ranger()]
#'
#' @description Simple wrapper for [ranger::ranger()]. Supports regression
#'     (default) and probability forests (set \code{probability = TRUE}).
#'
#' @param y The outcome variable.
#' @param X The feature matrix.
#' @param num.threads Number of threads used for tree growing. Default
#'     \code{1L}.
#' @param ... Additional arguments passed to [ranger::ranger()] or
#'     \code{\link[ranger:predict.ranger]{predict.ranger}}.
#'
#' @return \code{mdl_ranger} returns an object of S3 class \code{mdl_ranger} as
#'     a simple mask of the return object of [ranger::ranger()].
#' @export
#'
#' @references
#' Wright M N, Ziegler A (2017). "ranger: A fast implementation of random
#'     forests for high dimensional data in C++ and R." Journal of Statistical
#'     Software 77(1), 1-17.
#'
#' @examples
#' X <- matrix(rnorm(1000), 100, 10)
#' ranger_fit <- mdl_ranger(rnorm(100), X)
#' class(ranger_fit)
#' head(predict(ranger_fit, newdata = X))
mdl_ranger <- function(y, X, num.threads = 1L, ...) {
  if (is.null(colnames(X))) {
    colnames(X) <- seq(dim(X)[2])
  }#IF
  mdl_fit <- ranger::ranger(y = y, x = X, num.threads = num.threads, ...)
  class(mdl_fit) <- c("mdl_ranger", class(mdl_fit))
  return(mdl_fit)
}#MDL_RANGER

#' @rdname mdl_ranger
#'
#' @param object A fitted \code{mdl_ranger} object.
#' @param newdata A feature matrix for prediction.
#'
#' @return \code{predict.mdl_ranger} returns a numeric vector of predicted
#'     values (probabilities for probability forests, point predictions for
#'     regression forests).
#'
#' @exportS3Method
predict.mdl_ranger <- function(object, newdata = NULL, ...){
  # Assign column names to newdata if none are given
  if (is.null(colnames(newdata))) {
    colnames(newdata) <- seq(dim(newdata)[2])
  }#IF
  class(object) <- class(object)[-1]
  # Predict using randomForest prediction method
  if (object$treetype == "Probability estimation") {
    # Column 2 = positive class probability (ranger orders factor levels)
    stats::predict(object, data = newdata, ...)$predictions[, 2]
  } else if (object$treetype == "Regression") {
    stats::predict(object, data = newdata, ...)$predictions
  } else {
    warning("mdl_ranger is only designed for regression and probability forests",
            call. = FALSE)
    stats::predict(object, data = newdata, ...)$predictions
  }#IFELSE
}#PREDICT.MDL_RANGER

# glm ==========================================================================

#' Wrapper for stats::glm()
#'
#' @family ml_wrapper
#'
#' @seealso [stats::glm()]
#'
#' @description Simple wrapper for [stats::glm()].
#'
#' @param y The outcome variable.
#' @param X The feature matrix.
#' @param ... Additional arguments passed to [stats::glm()] or
#'     \code{\link[stats:predict.glm]{predict.glm}}.
#'
#' @return \code{mdl_glm} returns an object of S3 class \code{mdl_glm} as a
#'     simple mask of the return object of [stats::glm()].
#' @export
#'
#' @examples
#' X <- matrix(rnorm(1000), 100, 10)
#' glm_fit <- mdl_glm(sample(0:1, 100, replace = TRUE), X, family = binomial())
#' class(glm_fit)
#' head(predict(glm_fit, newdata = X))
mdl_glm <- function(y, X, ...) {
  df <- data.frame(y, X) # transform data from matrices to data.frame
  glm_fit <- stats::glm(y ~ ., data = df, ...) # fit glm
  class(glm_fit) <- c("mdl_glm", class(glm_fit)) # append class
  return(glm_fit) # return fitted glm object
}#MDL_GLM

#' @rdname mdl_glm
#'
#' @param object A fitted \code{mdl_glm} object.
#' @param newdata A feature matrix for prediction.
#'
#' @return \code{predict.mdl_glm} returns a numeric vector of predicted
#'     response values.
#'
#' @exportS3Method
predict.mdl_glm <- function(object, newdata, ...) {
  df <- data.frame(newdata) # transform data from matrices to data.frame
  stats::predict.glm(object, df, type = "response", ...)
}#PREDICT.MDL_GLM

# bigGlm =======================================================================

#' Wrapper for glmnet::bigGlm()
#'
#' @family ml_wrapper
#'
#' @seealso [glmnet::bigGlm()]
#'
#' @description Simple wrapper for [glmnet::bigGlm()], designed for sparse matrices.
#'
#' @param y The outcome variable.
#' @param X The (sparse) feature matrix.
#' @param ... Additional arguments passed to [glmnet::bigGlm()] (unused by
#'     \code{predict.mdl_bigGlm}).
#'
#' @return \code{mdl_bigGlm} returns an object of S3 class \code{mdl_bigGlm}.
#' @export
#'
#' @examples
#' X <- matrix(rnorm(1000), 100, 10)
#' bigglm_fit <- mdl_bigGlm(rnorm(100), X)
#' class(bigglm_fit)
#' head(predict(bigglm_fit, newdata = X))
mdl_bigGlm <- function(y, X, ...) {
  mdl_fit <- glmnet::bigGlm(x = X, y = y, ...)
  mdl_fit <- list(fitted_coef = stats::coef(mdl_fit))
  class(mdl_fit) <- c("mdl_bigGlm", class(mdl_fit))
  return(mdl_fit)
}#MDL_BIGGLM

#' @rdname mdl_bigGlm
#'
#' @param object A fitted \code{mdl_bigGlm} object.
#' @param newdata A (sparse) feature matrix for prediction.
#'
#' @return \code{predict.mdl_bigGlm} returns a numeric vector of predicted
#'     values.
#'
#' @exportS3Method
predict.mdl_bigGlm <- function(object, newdata = NULL, ...) {
  beta <- object$fitted_coef
  fitted <- newdata %*% beta[2:nrow(beta), , drop = FALSE] + beta[1, 1]
  fitted[, 1]
}#PREDICT.MDL_BIGGLM

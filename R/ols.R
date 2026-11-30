#' Ordinary Least Squares
#'
#' @family ml_wrapper
#'
#' @description Simple implementation of ordinary least squares that computes
#'     with sparse feature matrices.
#'
#' @param y The outcome variable.
#' @param X The feature matrix.
#' @param const Boolean equal to \code{TRUE} if a constant should be included.
#' @param w A vector of weights for weighted least squares.
#'
#' @return \code{ols} returns an object of S3 class
#'     \code{ols}. An object of class \code{ols} is a list containing
#'     the following components:
#'     \describe{
#'         \item{\code{coef}}{A vector with the regression coefficients.}
#'         \item{\code{y}, \code{X}, \code{const}, \code{w}}{Pass-through of the
#'             user-provided arguments. See above.}
#'     }
#' @export
#'
#' @examples
#' X <- matrix(rnorm(200), 100, 2)
#' ols_fit <- ols(rnorm(100), X, const = TRUE)
#' ols_fit$coef
#' head(predict(ols_fit, newdata = X))
ols <- function(y, X,
                const = TRUE,
                w = NULL) {
  # Add constant (optional)
  if (const) X <- cbind(1, X)

  # Data parameters
  calc_wls <- !is.null(w)

  # Compute OLS or WLS coefficient
  if (!calc_wls) {
    coef <- csolve(Matrix::crossprod(X), Matrix::crossprod(X, y))
  } else {
    Xw <- X * w
    coef <- csolve(Matrix::crossprod(Xw, X), Matrix::crossprod(Xw, y))
  }#IFELSE
  coef <- as.matrix(coef)
  if (!is.null(colnames(X))) rownames(coef) <- colnames(X)
  output <- list(coef = coef, y = y, X = X,
                 const = const, w = w)
  class(output) <- "ols"
  output
}#OLS

# Complementary methods ========================================================

#' @rdname ols
#'
#' @param object A fitted \code{ols} object.
#' @param newdata A feature matrix for prediction. If \code{NULL},
#'     returns fitted values from the training data.
#' @param ... Currently unused.
#'
#' @return \code{predict.ols} returns a numeric matrix of predicted values.
#'
#' @exportS3Method
predict.ols <- function(object, newdata = NULL, ...){
  # Obtain datamatrix
  if (is.null(newdata)) {
    newdata <- object$X
  } else if (object$const) {
    newdata <- cbind(1, newdata)
  }#IFELSE
  # Calculate and return fitted values with the OLS coefficient
  newdata %*% object$coef
}#PREDICT.OLS

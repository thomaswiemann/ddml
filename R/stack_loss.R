# Stacking loss specifications =================================================

#' Specify a Stacking Loss
#'
#' @family utilities
#'
#' @description Constructs a loss specification for general stacking and
#'     short-stacking over scalar or vector-valued base learner predictions.
#'
#' @param fun Function \code{fun(y, pred)} returning a numeric vector of length
#'     \eqn{n} (the number of observations) with per-observation losses
#'     \eqn{L(y_i, \hat{f}_i)}, where \code{pred} is an \eqn{n \times d}
#'     numeric matrix of \eqn{d}-dimensional predictions \eqn{\hat{f}_i}.
#' @param grad Optional function \code{grad(y, pred)} returning an
#'     \eqn{n \times d} numeric matrix with entries
#'     \eqn{\partial L(y_i, f) / \partial f_{r} \vert_{f = \hat{f}_i}} for
#'     coordinate \eqn{r \in \{1, \ldots, d\}}. When \code{NULL}, stacking
#'     solvers compute gradients numerically.
#' @param domain Numeric vector \code{c(lower, upper)} giving the valid domain
#'     of linear combinations \eqn{\sum_{j=1}^M w_j \hat{f}_{j}(X_i)} across
#'     \eqn{M} base learners. Finite bounds restrict data-driven weights to
#'     convex combinations (\code{"nnls1"}, \code{"singlebest"},
#'     \code{"average"}). Default \code{c(-Inf, Inf)}.
#' @param name Character label for diagnostics output. Default \code{"custom"}.
#'
#' @return An object of S3 class \code{"stack_loss"}.
#'
#' @examples
#' # Logistic deviance on probability predictions in (0, 1)
#' eps <- 1e-12
#' logloss <- stack_loss(
#'   fun = function(y, pred) {
#'     p <- pmin(pmax(pred[, 1], eps), 1 - eps)
#'     -(y * log(p) + (1 - y) * log(1 - p))
#'   },
#'   grad = function(y, pred) {
#'     p <- pmin(pmax(pred[, 1], eps), 1 - eps)
#'     matrix((p - y) / (p * (1 - p)), ncol = 1)
#'   },
#'   domain = c(0, 1),
#'   name = "logloss")
#'
#' @export
stack_loss <- function(fun,
                       grad = NULL,
                       domain = c(-Inf, Inf),
                       name = "custom") {
  structure(
    list(fun = fun,
         grad = grad,
         domain = domain,
         name = name),
    class = "stack_loss")
}#STACK_LOSS

#' @rdname stack_loss
#' @export
stack_loss_mse <- function() {
  stack_loss(
    fun = function(y, pred) rowSums((as.matrix(y) - pred)^2),
    grad = function(y, pred) -2 * (as.matrix(y) - pred),
    name = "mse")
}#STACK_LOSS_MSE

# Internal helpers =============================================================

# Per-observation loss matrix across M columns of (n x d x M).
eval_loss <- function(y, arr, loss) {
  dims <- dim(arr)
  n <- dims[1]
  d <- dims[2]
  M <- dims[3]
  loss_mat <- matrix(0, nrow = n, ncol = M)
  for (m in seq_len(M)) {
    pred_m <- matrix(arr[, , m], nrow = n, ncol = d)
    loss_mat[, m] <- as.numeric(loss$fun(y, pred_m))
  }#FOR
  loss_mat
}#EVAL_LOSS

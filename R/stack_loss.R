# Stacking loss specifications =================================================

#' Specify a Stacking Loss
#'
#' @family utilities
#'
#' @description Constructs a loss specification for general stacking and
#'     short-stacking over scalar or vector-valued base learner predictions.
#'
#' @param fun Function \code{fun(y, pred)} returning a numeric vector of length
#'     \eqn{n} with per-observation losses \eqn{\ell(y_i, \hat{f}_i)}, where
#'     \code{pred} is an \eqn{n \times d} numeric matrix.
#' @param grad Optional function \code{grad(y, pred)} returning an
#'     \eqn{n \times d} numeric matrix with entries
#'     \eqn{\partial \ell(y_i, f) / \partial f_{r} \vert_{f = \hat{f}_i}}.
#'     When \code{NULL}, stacking solvers compute gradients numerically.
#' @param r2_denom Optional function \code{r2_denom(y)} returning the scalar
#'     baseline risk \eqn{\bar{\ell}_0(y)} used in
#'     \eqn{R^2 = 1 - \bar{\ell} / \bar{\ell}_0(y)}. When \code{NULL} or
#'     non-positive, \eqn{R^2} is reported as \code{NA}.
#' @param domain Numeric vector \code{c(lower, upper)} giving the valid domain
#'     of linear combinations \eqn{\sum_{j=1}^J w_j \hat{f}_j}. Finite bounds
#'     restrict data-driven weights to convex combinations (\code{"nnls1"},
#'     \code{"singlebest"}, \code{"average"}). Default \code{c(-Inf, Inf)}.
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
#'   r2_denom = function(y) {
#'     p0 <- mean(y)
#'     -(p0 * log(p0) + (1 - p0) * log(1 - p0))
#'   },
#'   domain = c(0, 1),
#'   name = "logloss")
#'
#' @export
stack_loss <- function(fun,
                       grad = NULL,
                       r2_denom = NULL,
                       domain = c(-Inf, Inf),
                       name = "custom") {
  structure(
    list(fun = fun,
         grad = grad,
         r2_denom = r2_denom,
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
    r2_denom = function(y) sum(apply(as.matrix(y), 2, stats::var)),
    name = "mse")
}#STACK_LOSS_MSE

# Internal helpers =============================================================

subset_y <- function(y, idx) {
  if (is.null(dim(y))) y[idx] else y[idx, , drop = FALSE]
}#SUBSET_Y

# Promote 2D (n x J) matrices to 3D (n x 1 x J) arrays; record input rank.
as_oof_array <- function(x) {
  if (length(dim(x)) == 3L) {
    return(list(arr = x, was_2d = FALSE))
  }#IF
  mat <- as.matrix(x)
  arr <- array(as.numeric(mat),
               dim = c(nrow(mat), 1L, ncol(mat)),
               dimnames = list(rownames(mat), NULL, colnames(mat)))
  list(arr = arr, was_2d = TRUE)
}#AS_OOF_ARRAY

# Linear combination along the learner axis of a 3D (n x d x J) array.
blend_oof <- function(arr, weights, was_2d = FALSE) {
  w_mat <- as.matrix(weights)
  dims <- dim(arr)
  n <- dims[1]
  d <- dims[2]
  J <- dims[3]
  E <- ncol(w_mat)
  flat <- matrix(arr, nrow = n * d, ncol = J) %*% w_mat
  if (was_2d) {
    out <- matrix(flat, nrow = n, ncol = E)
    colnames(out) <- colnames(w_mat)
    return(out)
  }#IF
  array(flat,
        dim = c(n, d, E),
        dimnames = list(dimnames(arr)[[1]],
                        dimnames(arr)[[2]],
                        colnames(w_mat)))
}#BLEND_OOF

# Per-observation loss matrix, mean risk, and R2 across M columns of (n x d x M).
eval_loss_r2 <- function(y, arr, loss) {
  dims <- dim(arr)
  n <- dims[1]
  d <- dims[2]
  M <- dims[3]
  loss_mat <- matrix(0, nrow = n, ncol = M)
  for (m in seq_len(M)) {
    pred_m <- matrix(arr[, , m], nrow = n, ncol = d)
    loss_mat[, m] <- as.numeric(loss$fun(y, pred_m))
  }#FOR
  mspe <- colMeans(loss_mat)
  denom <- if (!is.null(loss$r2_denom)) {
    as.numeric(loss$r2_denom(y))
  } else {
    NA_real_
  }#IFELSE
  r2 <- if (length(denom) == 1L && is.finite(denom) && denom > 0) {
    1 - mspe / denom
  } else {
    rep(NA_real_, M)
  }#IFELSE
  list(loss_mat = loss_mat, mspe = mspe, r2 = r2)
}#EVAL_LOSS_R2

# Convex weight solvers ========================================================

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

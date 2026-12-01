# RAL: Regular Asymptotically Linear ===========================================
#
# Base class for influence-function-based inference. Estimator-agnostic:
# consumes pre-computed influence functions, does not compute them.
#
# Class hierarchy:
#   ral           — single-fit inference base
#   ddml > ral    — adds DML-specific fields (scores, J, ensemble weights)
#   lincom > ral  — linear combination of parameters
#
# See ral_rep.R for the replicated-fit counterpart.

# Constructor ==================================================================

#' Construct a RAL Inference Object
#'
#' @description Creates a regular asymptotically linear (RAL)
#'     inference object from pre-computed influence functions.
#'     This is the base class for all influence-function-based
#'     inference in \pkg{ddml}.
#'
#' @details Given an observed sample \eqn{\{W_i\}_{i=1}^{n}} and a
#'     \eqn{p}-dimensional target parameter \eqn{\theta_0 \in \mathbb{R}^p},
#'     a regular asymptotically linear (RAL) estimator
#'     \eqn{\hat\theta} satisfies
#'
#' \deqn{\hat\theta - \theta_0 = \frac{1}{n} \sum_{i=1}^{n}
#'   \phi(W_i; \theta_0) + o_p(n^{-1/2}),}
#'
#' where \eqn{\phi(W_i; \theta_0) \in \mathbb{R}^p} is the
#' \emph{influence function}. This package stores the estimated
#' influence function \eqn{\hat\phi_i \equiv \phi(W_i; \hat\theta)}
#' in the \code{inf_func} slot across \code{nfit = ncol(coefficients)}
#' fits.
#'
#' When an observation-level derivative
#' \eqn{\hat{A}_i = \partial \hat\phi_i / \partial \theta^\top}
#' is available (stored in \code{dinf_dtheta}), \code{ral()}
#' computes the one-step leave-one-out coefficient changes
#' \eqn{\Delta_i\hat\theta} (stored in \code{dfbeta}) used for HC3
#' inference; see \code{\link{hatvalues.ral}} and
#' \code{\link{vcov.ral}}.
#'
#' The RAL framework is estimator-agnostic: it consumes
#' pre-computed influence functions and does not prescribe how
#' they are obtained. For the specific construction under
#' cross-fitting and Neyman-orthogonal scores, see
#' \code{\link{ddml-intro}}. For linear combinations of
#' \code{ddml} estimators, see \code{\link{lincom}}.
#'
#' @param coefficients A \eqn{p \times}{p x} \code{nfit} matrix
#'     of estimated coefficients. Rows are parameters, columns
#'     are fits (e.g., ensemble types).
#' @param inf_func A 3D array of dimension
#'     \eqn{n \times p \times}{n x p x} \code{nfit}. The
#'     influence function evaluated at each observation.
#' @param dinf_dtheta Optional 4D array of dimension
#'     \eqn{n \times p \times p \times}{n x p x p x}
#'     \code{nfit}. The derivative \eqn{\hat{A}_i = \partial
#'     \hat\phi_i / \partial \theta^\top}, used to compute
#'     \code{hatvalues} and default \code{dfbeta}.
#' @param dfbeta Optional 3D array of dimension
#'     \eqn{n \times p \times}{n x p x} \code{nfit}.
#'     One-step leave-one-out coefficient changes
#'     \eqn{\Delta_i\hat\theta} used for HC3 inference; see
#'     \code{\link{dfbeta.ral}}. By default, computed from
#'     \code{inf_func}, \code{dinf_dtheta}, and
#'     \code{cluster_variable} when \code{dinf_dtheta} is
#'     supplied.
#' @param nobs Integer number of observations.
#' @param coef_names Character vector of parameter names (length \eqn{p}).
#' @param cluster_variable Optional vector of cluster identifiers (length \eqn{n}).
#'     If non-\code{NULL}, cluster-robust inference is used.
#' @param estimator_name Character string for display.
#' @param subclass Optional character string prepended to the class vector.
#' @param ... Additional named elements stored in the object.
#'
#' @return An object of class \code{ral} (or \code{c(subclass, "ral")}).
#'
#' @seealso \code{\link{dfbeta.ral}}, \code{\link{hatvalues.ral}},
#'     \code{\link{vcov.ral}}, \code{\link{lincom}}
#'
#' @export
ral <- function(coefficients,
                inf_func,
                dinf_dtheta = NULL,
                dfbeta = NULL,
                nobs,
                coef_names,
                cluster_variable = NULL,
                estimator_name = "RAL estimator",
                subclass = NULL, ...) {
  # Validate inputs
  coefficients <- as.matrix(coefficients)
  p <- nrow(coefficients)
  nfit <- ncol(coefficients)

  if (!is.numeric(inf_func) || length(dim(inf_func)) != 3) {
    stop("'inf_func' must be a 3D numeric array.", call. = FALSE)
  }#IF
  if (dim(inf_func)[1] != nobs || dim(inf_func)[2] != p ||
      dim(inf_func)[3] != nfit) {
    stop("'inf_func' dimensions must be (nobs x p x nfit).", call. = FALSE)
  }#IF
  if (!is.null(dinf_dtheta)) {
    if (!is.numeric(dinf_dtheta) || length(dim(dinf_dtheta)) != 4) {
      stop("'dinf_dtheta' must be a 4D array or NULL.", call. = FALSE)
    }#IF
    if (dim(dinf_dtheta)[1] != nobs ||
        dim(dinf_dtheta)[2] != p ||
        dim(dinf_dtheta)[3] != p ||
        dim(dinf_dtheta)[4] != nfit) {
      stop("'dinf_dtheta' dimensions must be (nobs x p x p x nfit).", 
           call. = FALSE)
    }#IF
  }#IF

  if (missing(dfbeta)) {
    dfbeta <- compute_dfbeta(inf_func, dinf_dtheta, cluster_variable)
  }#IF
  if (!is.null(dfbeta)) {
    if (!is.numeric(dfbeta) || length(dim(dfbeta)) != 3) {
      stop("'dfbeta' must be a 3D numeric array or NULL.", call. = FALSE)
    }#IF
    if (dim(dfbeta)[1] != nobs || dim(dfbeta)[2] != p ||
        dim(dfbeta)[3] != nfit) {
      stop("'dfbeta' dimensions must be (nobs x p x nfit).", call. = FALSE)
    }#IF
  }#IF

  # Assemble the object
  obj <- c(list(
    coefficients = coefficients,
    inf_func = inf_func,
    dinf_dtheta = dinf_dtheta,
    dfbeta = dfbeta,
    nobs = nobs,
    nfit = nfit,
    coef_names = coef_names,
    fit_labels = colnames(coefficients),
    cluster_variable = cluster_variable,
    estimator_name = estimator_name), list(...))

  cls <- if (!is.null(subclass)) c(subclass, "ral") else "ral"
  class(obj) <- cls
  obj
}#RAL

# Internal helpers =============================================================

# Validate fit_idx argument for S3 methods.
# Returns validated type invisibly.
validate_fit_idx <- function(object, fit_idx = NULL,
                             type = NULL) {
  if (!is.null(type)) {
    type <- match.arg(type, c("HC0", "HC1", "HC3"))
  }#IF
  if (!is.null(fit_idx)) {
    nfit <- dim(object$inf_func)[3]
    if (is.null(nfit)) nfit <- 1L
    if (fit_idx < 1 || fit_idx > nfit) {
      stop("fit_idx must be between 1 and ", nfit, ".", call. = FALSE)
    }#IF
  }#IF
  invisible(type)
}#VALIDATE_FIT_IDX

# S3 methods ===================================================================

#' Extract Coefficients from a RAL Object
#'
#' @param object An object inheriting from class \code{ral}.
#' @param ... Currently unused.
#'
#' @return Named vector (single fit) or matrix (multiple fits).
#'
#' @method coef ral
#' @export
coef.ral <- function(object, ...) {
  cf <- object$coefficients
  if (is.matrix(cf) && ncol(cf) == 1) {
    nm <- rownames(cf)
    cf <- as.vector(cf)
    names(cf) <- nm
  }#IF
  cf
}#COEF.RAL

#' Number of Observations in a RAL Object
#'
#' @param object An object inheriting from class \code{ral}.
#' @param ... Currently unused.
#'
#' @return Integer.
#'
#' @method nobs ral
#' @importFrom stats nobs
#' @export
nobs.ral <- function(object, ...) {
  object$nobs
}#NOBS.RAL

#' Deletion Diagnostics for RAL Estimators
#'
#' @description Computes leave-one-out deletion diagnostics (hat
#'     values and coefficient changes; see
#'     \code{\link[stats]{influence.measures}}) for a \code{ral}
#'     object.
#'
#' @details Let \eqn{n} denote the sample size, \eqn{p = \dim\hat\theta}
#'     the parameter dimension, \eqn{I_p} the \eqn{p \times p} identity
#'     matrix, and \eqn{\hat\phi_i} the estimated influence function
#'     (\code{inf_func}). From the observation-level derivative
#'     \eqn{\hat{A}_i = \partial \hat\phi_i / \partial \theta^\top}
#'     stored in \code{dinf_dtheta}, define the \eqn{p \times p}
#'     observation hat matrix \eqn{\hat{H}_i = -\hat{A}_i / n}. For DML
#'     estimators with \eqn{\phi(W_i; \theta, \eta, J) = -J^{-1}\,m(W_i;
#'     \theta, \eta)} (see \code{\link{ddml-intro}}, where \eqn{k(i)}
#'     denotes the cross-fitting fold containing observation \eqn{i}),
#'     holding \eqn{J} fixed gives
#'
#' \deqn{A_i(\theta, \eta, J)
#'   = \frac{\partial \phi(W_i; \theta, \eta, J)}
#'   {\partial \theta^\top}
#'   = -J^{-1}\frac{\partial m(W_i; \theta, \eta)}
#'   {\partial \theta^\top},}
#'
#' so \eqn{\hat{H}_i = \frac{1}{n}\,\hat{J}^{-1}\,\partial m(W_i;
#' \hat\theta, \hat\eta_{-k(i)}) / \partial \theta^\top}.
#'
#' \strong{Hat values (\code{hatvalues}).} The scalar leverage for
#' observation \eqn{i} is the trace of \eqn{\hat{H}_i}:
#'
#' \deqn{\hat{h}_i = \mathrm{tr}(\hat{H}_i)
#'   = -\frac{1}{n}\,\mathrm{tr}(\hat{A}_i).}
#'
#' \strong{Coefficient changes (\code{dfbeta}).} Writing
#' \eqn{\hat\theta^{(-i)}} for the one-step estimate obtained when
#' observation \eqn{i} is dropped, the change in the estimated
#' coefficients is
#'
#' \deqn{\Delta_i\hat\theta
#'   = \hat\theta - \hat\theta^{(-i)}
#'   = \frac{1}{n}\,(I_p - \hat{H}_i)^{-1}\hat\phi_i.}
#'
#' When \code{cluster_variable} identifies \eqn{G < n} clusters
#' \eqn{C_1, \ldots, C_G}, observation \eqn{i} uses the cluster hat
#' matrix \eqn{\hat{H}_g = -\frac{1}{n}\sum_{j \in C_g} \hat{A}_j} for
#' its cluster \eqn{g = g(i)}:
#'
#' \deqn{\Delta_i\hat\theta
#'   = \frac{1}{n}\,(I_p - \hat{H}_{g(i)})^{-1}\hat\phi_i,}
#'
#' so summing within cluster \eqn{g} recovers the one-step change
#' \eqn{\Delta_g\hat\theta = \sum_{i \in C_g} \Delta_i\hat\theta
#' = \hat\theta - \hat\theta^{(-g)}} when cluster \eqn{C_g} is dropped.
#'
#' @param model An object inheriting from class \code{ral}.
#' @param fit_idx Integer index of the fit to extract diagnostics
#'     for. Defaults to 1.
#' @param ... Currently unused.
#'
#' @return \code{hatvalues} returns a numeric vector of length \eqn{n}
#'     containing the hat values. \code{dfbeta} returns a numeric
#'     \eqn{n \times p}{n x p} matrix whose \eqn{i}-th row gives the
#'     one-step change in the estimated coefficients when observation
#'     \eqn{i} is dropped.
#'
#' @seealso \code{\link[stats]{influence.measures}},
#'     \code{\link{vcov.ral}}, \code{\link{lincom}}
#'
#' @importFrom stats hatvalues
#' @method hatvalues ral
#' @export
hatvalues.ral <- function(model, fit_idx = 1, ...) {
  validate_fit_idx(model, fit_idx = fit_idx)
  if (is.null(model$dinf_dtheta)) {
    warning("hatvalues: dinf_dtheta not available; returning NA", 
            call. = FALSE)
    return(rep(NA_real_, nobs(model)))
  }#IF

  n <- model$nobs
  p <- nrow(model$coefficients)
  dinf_j <- model$dinf_dtheta[, , , fit_idx, drop = FALSE]

  h <- rep(0, n)
  for (k in seq_len(p)) h <- h + dinf_j[, k, k, 1]
  h <- -h / n

  as.vector(h)
}#HATVALUES.RAL

#' @rdname hatvalues.ral
#' @importFrom stats dfbeta
#' @method dfbeta ral
#' @export
dfbeta.ral <- function(model, fit_idx = 1, ...) {
  validate_fit_idx(model, fit_idx = fit_idx)
  n <- model$nobs
  p <- nrow(model$coefficients)
  if (is.null(model$dfbeta)) {
    warning("dfbeta: dfbeta not available; returning NA",
            call. = FALSE)
    return(matrix(NA_real_, n, p,
                  dimnames = list(NULL, model$coef_names)))
  }#IF
  dfb <- matrix(model$dfbeta[, , fit_idx], n, p,
                dimnames = list(NULL, model$coef_names))
  if (anyNA(dfb)) {
    warning("dfbeta: singular (I - H) encountered; returning NA",
            call. = FALSE)
  }#IF
  dfb
}#DFBETA.RAL

# Delta_i theta = (I_p - H_{g(i)})^{-1} phi_i / n across fits
compute_dfbeta <- function(inf_func, dinf_dtheta, cluster_variable = NULL) {
  if (is.null(dinf_dtheta)) return(NULL)

  dims <- dim(inf_func)
  n <- dims[1]
  p <- dims[2]
  nfit <- dims[3]

  clustered <- !is.null(cluster_variable) &&
    length(unique(cluster_variable)) < n
  if (clustered) {
    u_cl <- unique(cluster_variable)
    cl_idx <- match(cluster_variable, u_cl)
    n_eff <- length(u_cl)
  } else {
    n_eff <- n
  }#IFELSE

  out <- array(NA_real_, dim = c(n, p, nfit))
  off_diag <- if (p > 1L) !as.vector(diag(TRUE, p)) else NULL
  diag_cols <- seq(1L, p * p, by = p + 1L)
  I_p <- diag(p)

  for (j in seq_len(nfit)) {
    b_j <- matrix(inf_func[, , j], nrow = n, ncol = p) / n
    A_mat <- matrix(dinf_dtheta[, , , j], nrow = n, ncol = p * p)
    H_mat <- if (clustered) {
      -rowsum(A_mat, cl_idx, reorder = TRUE) / n
    } else {
      -A_mat / n
    }#IFELSE

    if (p == 1L) {
      denom <- 1 - H_mat[, 1]
      denom[abs(denom) <= .Machine$double.eps] <- NA_real_
      if (clustered) denom <- denom[cl_idx]
      out[, 1, j] <- b_j[, 1] / denom
      next
    }#IF

    if (!anyNA(H_mat) && all(H_mat[, off_diag, drop = FALSE] == 0)) {
      denom <- 1 - H_mat[, diag_cols, drop = FALSE]
      denom[abs(denom) <= .Machine$double.eps] <- NA_real_
      if (clustered) denom <- denom[cl_idx, , drop = FALSE]
      out[, , j] <- b_j / denom
      next
    }#IF

    if (p == 2L) {
      m11 <- 1 - H_mat[, 1]
      m21 <- -H_mat[, 2]
      m12 <- -H_mat[, 3]
      m22 <- 1 - H_mat[, 4]
      det_m <- m11 * m22 - m12 * m21
      scale_m <- pmax(1, abs(m11 * m22), abs(m12 * m21))
      det_m[!is.na(det_m) & abs(det_m) <= .Machine$double.eps * scale_m] <-
        NA_real_
      if (clustered) {
        m11 <- m11[cl_idx]
        m21 <- m21[cl_idx]
        m12 <- m12[cl_idx]
        m22 <- m22[cl_idx]
        det_m <- det_m[cl_idx]
      }#IF
      out[, 1, j] <- (m22 * b_j[, 1] - m12 * b_j[, 2]) / det_m
      out[, 2, j] <- (-m21 * b_j[, 1] + m11 * b_j[, 2]) / det_m
      next
    }#IF

    if (clustered) {
      W_inv <- array(NA_real_, dim = c(n_eff, p, p))
      for (g in seq_len(n_eff)) {
        M_g <- I_p - matrix(H_mat[g, ], p, p)
        sol <- tryCatch(solve(M_g), error = function(e) NULL)
        if (!is.null(sol)) W_inv[g, , ] <- sol
      }#FOR
      res_j <- matrix(0, nrow = n, ncol = p)
      for (s in seq_len(p)) {
        w_s <- matrix(W_inv[cl_idx, , s, drop = FALSE], nrow = n, ncol = p)
        res_j <- res_j + w_s * b_j[, s]
      }#FOR
      out[, , j] <- res_j
    } else {
      for (i in seq_len(n)) {
        M_i <- I_p - matrix(H_mat[i, ], p, p)
        sol <- tryCatch(solve(M_i, b_j[i, ]), error = function(e) NULL)
        if (!is.null(sol)) out[i, , j] <- sol
      }#FOR
    }#IFELSE
  }#FOR

  out
}#COMPUTE_DFBETA

#' Variance-Covariance Matrix for RAL Estimators
#'
#' @description Computes a heteroskedasticity-robust
#'     variance-covariance matrix.
#'
#' @details Let \eqn{n} denote the sample size, \eqn{p = \dim\hat\theta}
#'     the parameter dimension, \eqn{I_p} the \eqn{p \times p} identity
#'     matrix, \eqn{\hat\phi_i} the estimated influence function at
#'     observation \eqn{i}, and \eqn{\Delta_i\hat\theta} the one-step
#'     leave-one-out change in \eqn{\hat\theta} (see
#'     \code{\link{dfbeta.ral}}). Three finite-sample covariance
#'     estimators are available:
#'
#' \strong{HC0}:
#' \deqn{\hat{V}_{\mathrm{HC0}} = \frac{1}{n^2}\sum_{i=1}^{n}
#'   \hat\phi_i\,\hat\phi_i^\top}
#'
#' \strong{HC1} (default):
#' \deqn{\hat{V}_{\mathrm{HC1}} = \frac{n}{n - p}\,\hat{V}_{\mathrm{HC0}}}
#'
#' \strong{HC3}:
#' \deqn{\hat{V}_{\mathrm{HC3}}
#'   = \sum_{i=1}^{n} (\Delta_i\hat\theta)\,(\Delta_i\hat\theta)^\top
#'   = \frac{1}{n^2}\sum_{i=1}^{n} \tilde\phi_i\,\tilde\phi_i^\top,}
#'
#' where \eqn{\tilde\phi_i = n\,\Delta_i\hat\theta
#' = (I_p - \hat{H}_i)^{-1}\hat\phi_i} is the jackknife
#' influence function with observation hat matrix \eqn{\hat{H}_i}
#' (see \code{\link{dfbeta.ral}}; constructed holding cross-fitted
#' nuisances and sample Jacobian \eqn{\hat{J}} fixed for DML
#' estimators, see \code{\link{ddml-intro}}). For unclustered joint
#' linear/IV estimators where \eqn{\hat{H}_i} has rank one along
#' \eqn{\hat\phi_i},
#' \eqn{\tilde\phi_i = \hat\phi_i / (1 - \hat{h}_i)} with scalar
#' leverage \eqn{\hat{h}_i = \mathrm{tr}(\hat{H}_i)}; see
#' \code{\link{hatvalues.ral}}.
#'
#' \strong{Cluster-robust inference.} When
#' \code{cluster_variable} is non-\code{NULL} and identifies
#' \eqn{G < n} clusters \eqn{C_1, \ldots, C_G},
#' observation-level quantities are summed within clusters to
#'
#' \deqn{\hat\Phi_g = \frac{G}{n} \sum_{i \in C_g} \hat\phi_i,
#'   \qquad
#'   \tilde\Phi_g = \frac{G}{n} \sum_{i \in C_g} \tilde\phi_i
#'   = G\,\Delta_g\hat\theta,}
#'
#' where \eqn{\Delta_g\hat\theta = \sum_{i \in C_g}
#' \Delta_i\hat\theta = \frac{1}{G}(I_p - \hat{H}_g)^{-1}
#' \hat\Phi_g} with cluster hat matrix \eqn{\hat{H}_g} (see
#' \code{\link{dfbeta.ral}}), giving
#'
#' \deqn{\hat{V}_{\mathrm{HC0}} = \frac{1}{G^2} \sum_{g=1}^{G}
#'   \hat\Phi_g\,\hat\Phi_g^\top, \qquad
#'   \hat{V}_{\mathrm{HC1}} = \frac{G}{G - p}\,\hat{V}_{\mathrm{HC0}},
#'   \qquad
#'   \hat{V}_{\mathrm{HC3}} = \frac{1}{G^2} \sum_{g=1}^{G}
#'   \tilde\Phi_g\,\tilde\Phi_g^\top
#'   = \sum_{g=1}^{G} (\Delta_g\hat\theta)\,(\Delta_g\hat\theta)^\top.}
#'
#' @param object An object inheriting from class \code{ral}.
#' @param fit_idx Integer index of the fit. Defaults to 1.
#' @param type Character. One of \code{"HC1"} (default),
#'     \code{"HC0"}, or \code{"HC3"}.
#' @param ... Currently unused.
#'
#' @return A \eqn{p \times p}{p x p} variance-covariance
#'     matrix.
#'
#' @seealso \code{\link{dfbeta.ral}},
#'     \code{\link{hatvalues.ral}},
#'     \code{\link{confint.ral}}
#'
#' @method vcov ral
#' @importFrom stats vcov
#' @export
vcov.ral <- function(object, fit_idx = 1,
                     type = "HC1", ...) {
  type <- validate_fit_idx(object, fit_idx = fit_idx,
                           type = type)
  n <- object$nobs
  p <- nrow(object$coefficients)

  if_j <- if (type == "HC3") {
    n * stats::dfbeta(object, fit_idx = fit_idx)
  } else {
    matrix(object$inf_func[, , fit_idx], nrow = n, ncol = p)
  }#IFELSE

  clustered <- !is.null(object$cluster_variable) &&
    length(unique(object$cluster_variable)) < n
  if (clustered) {
    if_j <- rowsum(if_j, object$cluster_variable)
    if_j <- if_j * (nrow(if_j) / n)
  }#IF
  n_eff <- nrow(if_j)

  V <- crossprod(if_j) / n_eff^2

  # HC1 degrees-of-freedom correction
  if (type == "HC1") V <- V * n_eff / (n_eff - p)

  rownames(V) <- colnames(V) <- object$coef_names
  V
}#VCOV.RAL

#' Confidence Intervals for RAL Estimators
#'
#' @description Computes confidence intervals for one or more
#'     parameters.
#'
#' @details For component \eqn{k \in \{1, \ldots, p\}} and
#'     significance level \eqn{\alpha = 1 -} \code{level},
#'     pointwise intervals take the form
#'     \eqn{\hat\theta_k \pm z_{1 - \alpha/2}\,\mathrm{SE}(\hat\theta_k)},
#'     where \eqn{z_{1 - \alpha/2}} is the \eqn{(1 - \alpha/2)}
#'     standard normal quantile and standard errors come from
#'     \code{\link{vcov.ral}}. When \code{uniform = TRUE},
#'     simultaneous critical values over \code{parm} are computed
#'     via the Gaussian multiplier bootstrap of Chernozhukov et al.
#'     (2013), applied to \eqn{\hat\phi_i} for
#'     \code{type = "HC0"} or \code{"HC1"} and to
#'     \eqn{\tilde\phi_i = n\,\Delta_i\hat\theta} (see
#'     \code{\link{dfbeta.ral}}) for \code{type = "HC3"}
#'     (aggregated to cluster level when
#'     \code{cluster_variable} identifies \eqn{G < n} clusters).
#'
#' @param object An object inheriting from class \code{ral}.
#' @param parm A specification of which parameters are to be
#'     given confidence intervals, either a vector of numbers
#'     or a vector of names. If missing, all parameters are
#'     considered.
#' @param level Confidence level. Default 0.95.
#' @param fit_idx Integer index of the fit. Defaults to 1.
#' @param type Character. HC type. Default \code{"HC1"}.
#' @param uniform Logical. If \code{TRUE}, computes uniform
#'     confidence bands using the multiplier bootstrap.
#'     Default \code{FALSE}.
#' @param bootstraps Integer number of bootstrap draws.
#'     Only used when \code{uniform = TRUE}. Default 999.
#' @param ... Currently unused.
#'
#' @return A matrix with columns for lower and upper bounds.
#'     When \code{uniform = TRUE}, the attribute
#'     \code{"crit_val"} contains the critical value.
#'
#' @references
#' Chernozhukov V, Chetverikov D, Kato K (2013). "Gaussian
#' approximations and multiplier bootstrap for maxima of sums
#' of high-dimensional random vectors." Annals of Statistics,
#' 41(6), 2786-2819.
#'
#' @seealso \code{\link{vcov.ral}}
#'
#' @method confint ral
#' @export
confint.ral <- function(object, parm = NULL, level = 0.95,
                        fit_idx = 1,
                        type = "HC1",
                        uniform = FALSE,
                        bootstraps = 999L, ...) {
  type <- validate_fit_idx(object, fit_idx = fit_idx, type = type)
  cf <- object$coefficients[, fit_idx]
  cf_names <- object$coef_names
  names(cf) <- cf_names

  if (is.null(parm)) {
    parm <- cf_names
  } else if (is.numeric(parm)) {
    parm <- cf_names[parm]
  } else {
    parm <- intersect(parm, cf_names)
    if (length(parm) == 0) {
      stop("None of the specified 'parm' were found in ",
           "the model coefficients.", call. = FALSE)
    }#IF
  }#IFELSE

  cf <- cf[parm]

  V <- vcov(object, fit_idx = fit_idx, type = type)
  se_all <- sqrt(diag(V))
  se <- se_all[parm]

  if (uniform) {
    # Multiplier bootstrap
    n <- object$nobs
    p_all <- nrow(object$coefficients)
    inf_func <- if (type == "HC3") {
      if (is.null(object$dfbeta)) {
        matrix(NA_real_, nrow = n, ncol = p_all)
      } else {
        n * matrix(object$dfbeta[, , fit_idx], nrow = n, ncol = p_all)
      }#IFELSE
    } else {
      matrix(object$inf_func[, , fit_idx], nrow = n, ncol = p_all)
    }#IFELSE
    cl <- object$cluster_variable
    if (!is.null(cl) && length(unique(cl)) < n) {
      inf_func <- rowsum(inf_func, cl)
      inf_func <- inf_func * (nrow(inf_func) / n)
    }#IF
    n_eff <- nrow(inf_func)
    parm_idx <- match(parm, cf_names)
    xi <- matrix(stats::rnorm(bootstraps * n_eff), bootstraps, n_eff)
    bres <- xi %*% inf_func[, parm_idx, drop = FALSE] / sqrt(n_eff)
    sigma <- se_all[parm_idx] * sqrt(n_eff)
    if (anyNA(sigma) || anyNA(bres)) {
      z <- NA_real_
    } else {
      # Exclude degenerate components (sigma=0, e.g., reference period)
      active <- which(sigma > 0)
      if (length(active) == 0) {
        bT <- rep(0, bootstraps)
      } else {
        bT <- apply(bres[, active, drop = FALSE], 1,
                    function(b) max(abs(b / sigma[active])))
      }#IFELSE
      z <- as.numeric(stats::quantile(bT, level, type = 1, names = FALSE))
    }#IFELSE
  } else {
    z <- stats::qnorm((1 + level) / 2)
  }#IFELSE
  ci <- cbind(cf - z * se, cf + z * se)
  pct <- c((1 - level) / 2, (1 + level) / 2) * 100
  colnames(ci) <- paste0(format(pct, digits = 3), " %")
  rownames(ci) <- parm
  attr(ci, "crit_val") <- z
  ci
}#CONFINT.RAL

#' Summary for RAL Estimators
#'
#' @description Computes a coefficient table with estimates,
#'     standard errors, z-values, and p-values.
#'
#' @param object An object inheriting from class \code{ral}.
#' @param type Character. HC type. Default \code{"HC1"}.
#' @param ... Currently unused.
#'
#' @return An object of class \code{summary.ral} with:
#' \describe{
#'     \item{\code{coefficients}}{A 3-dimensional array
#'         (\eqn{p \times 4 \times}{p x 4 x} \code{nfit}).}
#'     \item{\code{type}}{The HC type used.}
#'     \item{\code{nobs}}{Number of observations.}
#' }
#'
#' @method summary ral
#' @export
summary.ral <- function(object, type = "HC1", ...) {
  type <- match.arg(type, c("HC0", "HC1", "HC3"))

  fit_labels <- object$fit_labels
  if (is.null(fit_labels)) {
    fit_labels <- paste0("fit", seq_len(object$nfit))
  }#IF

  nfit <- length(fit_labels)
  p <- nrow(object$coefficients)
  inf <- array(0, dim = c(p, 4, nfit))
  for (j in seq_len(nfit)) {
    theta_j <- object$coefficients[, j]

    V <- stats::vcov(object, fit_idx = j, type = type)
    se <- sqrt(diag(V))
    z_val <- theta_j / se
    p_val <- 2 * stats::pnorm(abs(z_val), lower.tail = FALSE)

    inf[, 1, j] <- theta_j
    inf[, 2, j] <- se
    inf[, 3, j] <- z_val
    inf[, 4, j] <- p_val
  }#FOR

  dimnames(inf) <- list(
    object$coef_names,
    c("Estimate", "Std. Error", "z value", "Pr(>|z|)"),
    fit_labels
  )

  result <- list(
    coefficients = inf,
    type = type,
    estimator_name = object$estimator_name,
    nobs = object$nobs,
    fit_labels = fit_labels)
  class(result) <- "summary.ral"
  result
}#SUMMARY.RAL

#' @rdname summary.ral
#'
#' @param x An object of class \code{summary.ral}.
#' @param digits Number of significant digits. Default 3.
#'
#' @method print summary.ral
#' @export
print.summary.ral <- function(x, digits = 3, ...) {
  name <- x$estimator_name
  if (is.null(name)) name <- "RAL estimator"

  cat("RAL estimation:", name, "\n")
  cat("Obs:", x$nobs)
  if (!is.null(x$type) && x$type != "HC1") cat("  SE:", x$type)
  cat("\n\n")

  print_coef_tables(x$coefficients, fit_label = "Fit", digits = digits)

  invisible(x)
}#PRINT.SUMMARY.RAL

#' Tidy a RAL Object
#'
#' Extracts coefficient estimates, standard errors, test
#' statistics, and p-values in a tidy data frame.
#'
#' @param x An object inheriting from class \code{ral}.
#' @param fit_idx Integer index of the fit to report.
#'     Defaults to 1. Set to \code{NULL} for all fits.
#' @param conf.int Logical. Include confidence intervals?
#'     Default \code{FALSE}.
#' @param conf.level Confidence level. Default 0.95.
#' @param type Character. HC type. Default \code{"HC1"}.
#' @param uniform Logical. Uniform confidence bands?
#'     Default \code{FALSE}.
#' @param bootstraps Integer. Bootstrap draws. Default 999.
#' @param ... Currently unused.
#'
#' @return A \code{data.frame} with columns \code{term},
#'     \code{estimate}, \code{std.error}, \code{statistic},
#'     \code{p.value}, and \code{fit_label}.
#'
#' @references
#' Chernozhukov V, Chetverikov D, Kato K (2013). "Gaussian
#' approximations and multiplier bootstrap for maxima of sums
#' of high-dimensional random vectors." Annals of Statistics,
#' 41(6), 2786-2819.
#'
#' @export
#' @method tidy ral
tidy.ral <- function(x, fit_idx = 1, conf.int = FALSE,
                     conf.level = 0.95,
                     type = "HC1",
                     uniform = FALSE,
                     bootstraps = 999L, ...) {
  type <- match.arg(type, c("HC1", "HC0", "HC3"))

  s <- summary(x, type = type)
  inf <- s$coefficients
  nfit <- dim(inf)[3]
  p <- dim(inf)[1]

  if (is.null(fit_idx)) {
    j_seq <- seq_len(nfit)
  } else {
    if (any(fit_idx < 1) || any(fit_idx > nfit)) {
      stop(sprintf("fit_idx must be between 1 and %d", nfit), call. = FALSE)
    }#IF
    j_seq <- fit_idx
  }#IFELSE

  # Build tidy output
  n_rows <- length(j_seq) * p
  term <- rep(dimnames(inf)[[1]], length(j_seq))
  fit_label <- rep(dimnames(inf)[[3]][j_seq], each = p)
  estimate <- std.error <- statistic <- p.value <- numeric(n_rows)
  idx <- 1
  for (j in j_seq) {
    for (k in seq_len(p)) {
      estimate[idx] <- inf[k, 1, j]
      std.error[idx] <- inf[k, 2, j]
      statistic[idx] <- inf[k, 3, j]
      p.value[idx] <- inf[k, 4, j]
      idx <- idx + 1
    }#FOR
  }#FOR

  res <- data.frame(
    term = term,
    estimate = estimate,
    std.error = std.error,
    statistic = statistic,
    p.value = p.value,
    fit_label = fit_label,
    stringsAsFactors = FALSE
  )

  if (conf.int) {
    ci_list <- lapply(j_seq, function(j) {
      stats::confint(x, fit_idx = j, level = conf.level,
                     type = type, uniform = uniform,
                     bootstraps = bootstraps)
    })#LAPPLY
    ci_mat <- do.call(rbind, ci_list)
    res$conf.low <- as.numeric(ci_mat[, 1])
    res$conf.high <- as.numeric(ci_mat[, 2])
  }#IF

  res
}#TIDY.RAL

#' Glance at a RAL Object
#'
#' Returns a one-row summary of model-level statistics.
#'
#' @param x An object inheriting from class \code{ral}.
#' @param ... Currently unused.
#'
#' @return A one-row \code{data.frame} with columns
#'     \code{nobs} and \code{estimator_name}.
#'
#' @export
#' @method glance ral
glance.ral <- function(x, ...) {
  data.frame(
    nobs = x$nobs,
    estimator_name = if (is.null(x$estimator_name)) class(x)[1]
      else x$estimator_name,
    stringsAsFactors = FALSE
  )
}#GLANCE.RAL

# Plot methods =================================================================

#' Plot Coefficients from a RAL Estimator
#'
#' @description Plots point estimates with confidence intervals
#'     from an object inheriting from class \code{ral}. 
#'
#' @param x An object inheriting from class \code{ral}.
#' @param parm A specification of which parameters to plot.
#'     Either a vector of names or indices. Default: all.
#' @param level Numeric. Confidence level. Default \code{0.95}.
#' @param uniform Logical. If \code{TRUE}, uses uniform
#'     confidence bands via the multiplier bootstrap. Default
#'     \code{TRUE}.
#' @param fit_idx Integer. Which fit to plot (column index of
#'     \code{coefficients}). Default \code{1}.
#' @param type Character. HC type for standard errors.
#'     Default \code{"HC1"}.
#' @param xlab Character. Label for the x-axis.
#' @param ylab Character. Label for the y-axis.
#' @param main Character. Title for the plot.
#' @param col Color for points and segments.
#'     Default \code{"black"}.
#' @param pch Point character. Default \code{19} (solid dot).
#' @param lwd Line width for confidence interval segments.
#'     Default \code{1.5}.
#' @param ... Additional arguments passed to
#'     \code{\link[graphics]{plot.default}}.
#'
#' @return Invisibly returns a list with components
#'     \code{coefficients}, \code{ci}, and \code{labels}.
#'
#' @examples
#' # Simulate a simple example
#' n <- 200
#' X <- cbind(1, stats::rnorm(n))
#' theta <- c(0.5, -0.3)
#' inf <- matrix(stats::rnorm(n * 2), n, 2)
#' obj <- ral(matrix(theta, 2, 1),
#'            array(inf, c(n, 2, 1)),
#'            nobs = n,
#'            coef_names = c("b1", "b2"))
#' plot(obj)
#'
#' @seealso \code{\link{confint.ral}}, \code{\link{summary.ral}}
#'
#' @importFrom graphics plot
#' @method plot ral
#' @export
plot.ral <- function(x, parm = NULL, level = 0.95,
                     uniform = TRUE,
                     fit_idx = 1,
                     type = "HC1",
                     xlab = NULL, ylab = NULL,
                     main = NULL,
                     col = "black", pch = 19, lwd = 1.5,
                     ...) {
  # Get coefficients and confidence intervals
  ci <- confint(x, parm = parm, level = level, fit_idx = fit_idx,
                type = type, uniform = uniform)
  cf <- x$coefficients[, fit_idx]
  labels <- rownames(ci)
  cf <- cf[labels]

  # Set up plot coordinates
  p <- length(cf)
  idx <- seq_len(p)

  # Default labels
  if (is.null(xlab)) xlab <- ""
  if (is.null(ylab)) ylab <- "Estimate"
  if (is.null(main)) {
    ci_type <- if (uniform) "uniform" else "pointwise"
    main <- paste0(format(level * 100, digits = 3), "% ", ci_type, " CI")
  }#IF

  # Plot
  ylim <- range(ci)
  graphics::plot.default(
    idx, cf, type = "n",
    xlim = c(0.5, p + 0.5), ylim = ylim,
    xaxt = "n", xlab = xlab, ylab = ylab,
    main = main, ...)
  graphics::abline(h = 0, lty = 2, col = "grey50")
  graphics::segments(idx, ci[, 1], idx, ci[, 2], col = col, lwd = lwd)
  graphics::points(idx, cf, pch = pch, col = col)
  graphics::axis(1, at = idx, labels = labels, las = 2)

  invisible(list(coefficients = cf, ci = ci, labels = labels))
}#PLOT.RAL

# List conversion ==============================================================

#' Split a RAL Object by Fit
#'
#' Returns a named list of single-fit \code{ral} objects,
#'     one per column of \code{coefficients}. This is the
#'     primary mechanism for passing multi-ensemble results
#'     to \pkg{modelsummary}.
#'
#' @param x An object inheriting from class \code{ral}.
#' @param ... Currently unused.
#'
#' @return A named list of \code{ral} objects, each with
#'     \code{nfit = 1}.
#'
#' @seealso \code{\link{ral}}, \code{\link{lincom}}
#'
#' @method as.list ral
#' @export
as.list.ral <- function(x, ...) {
  nfit <- ncol(x$coefficients)
  labels <- x$fit_labels
  if (is.null(labels)) labels <- paste0("fit", seq_len(nfit))

  # Known ral fields to slice or skip
  slice_fields <- c("coefficients", "inf_func", "dinf_dtheta", "dfbeta")
  skip_fields <- c("nfit", "fit_labels")

  out <- vector("list", nfit)
  names(out) <- labels
  for (j in seq_len(nfit)) {
    dinf_j <- if (!is.null(x$dinf_dtheta)) {
      x$dinf_dtheta[, , , j, drop = FALSE]
    }#IF
    dfb_j <- if (!is.null(x$dfbeta)) {
      x$dfbeta[, , j, drop = FALSE]
    }#IF
    sub <- setdiff(class(x), "ral")
    sub_cls <- if (length(sub) > 0) sub[1] else NULL
    obj <- ral(
      coefficients = x$coefficients[, j, drop = FALSE],
      inf_func = x$inf_func[, , j, drop = FALSE],
      dinf_dtheta = dinf_j,
      dfbeta = dfb_j,
      nobs = x$nobs,
      coef_names = x$coef_names,
      cluster_variable = x$cluster_variable,
      estimator_name = x$estimator_name,
      subclass = sub_cls)
    # Carry through extra fields
    extras <- setdiff(names(x),
                      c(slice_fields, skip_fields,
                        "nobs", "coef_names",
                        "cluster_variable",
                        "estimator_name"))
    for (nm in extras) {
      if (is.null(obj[[nm]])) obj[[nm]] <- x[[nm]]
    }#FOR
    out[[j]] <- obj
  }#FOR
  out
}#AS.LIST.RAL

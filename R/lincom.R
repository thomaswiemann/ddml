#' Linear Combinations of DDML Coefficients
#'
#' @family ddml inference
#' @importFrom stats coef confint
#'
#' @description Computes linear combinations \eqn{R^\top\hat\theta}
#'     of DDML coefficient estimates.
#'
#' @details
#' For a \eqn{p}-dimensional coefficient vector
#' \eqn{\hat\theta} and a fixed \eqn{(p \times q)}{p x q}
#' contrast matrix \eqn{R}, the linear combination is
#' \eqn{\hat\gamma = R^\top\hat\theta}, with estimated influence
#' function \eqn{\hat\phi_{\gamma,i} = R^\top\hat\phi_{\theta,i}}
#' and leave-one-out perturbation
#' \eqn{\Delta_i\hat\gamma = R^\top\Delta_i\hat\theta} (see
#' \code{\link{ral}}, \code{\link{dfbeta.ral}}, and
#' \code{\link{vcov.ral}}).
#'
#' When the contrast matrix \eqn{\hat{R}} is itself estimated
#' (\eqn{\hat\gamma = \hat{R}^\top\hat\theta}), a delta-method
#' expansion adds the uncertainty in \eqn{\hat{R}}. Writing
#' \eqn{\hat\Phi_{R,i}} for the \eqn{(p \times q)}{p x q} matrix
#' of influence functions of \eqn{\hat{R}} (the \eqn{i}-th slice
#' of \code{inf_func_R}) and \eqn{\Delta_i\hat{R}} for its
#' leave-one-out perturbation (the \eqn{i}-th slice of
#' \code{dfbeta_R}),
#'
#' \deqn{\hat\phi_{\gamma,i}
#'   = \hat{R}^\top \hat\phi_{\theta,i}
#'   + \hat\Phi_{R,i}^\top \hat\theta,}
#'
#' \deqn{\Delta_i\hat\gamma
#'   = \hat{R}^\top \Delta_i\hat\theta
#'   + (\Delta_i\hat{R})^\top \hat\theta.}
#'
#' When \code{inf_func_R} is supplied without \code{dfbeta_R},
#' \code{dfbeta} is \code{NULL} and HC3 is unavailable. When
#' \eqn{R} is fixed and square invertible (\eqn{p = q}),
#' \code{dinf_dtheta} is also mapped via
#' \eqn{\hat{A}_{\gamma,i}
#' = R^\top\hat{A}_{\theta,i}(R^\top)^{-1}} so \code{hatvalues}
#' equals the parent scalar leverage.
#'
#' The resulting \code{lincom} object inherits from
#' \code{ral} and supports all standard inference methods:
#' \code{vcov}, \code{confint}, \code{summary}, \code{tidy},
#' \code{dfbeta}, and \code{hatvalues}. For \code{ddml_rep}
#' objects, \code{lincom} returns a \code{lincom_rep} inheriting
#' from \code{ral_rep}.
#'
#' @param fit A \code{ddml} or \code{ddml_rep} object.
#' @param R A \eqn{(p \times q)}{p x q} contrast matrix.
#'     Each column defines one linear combination.
#' @param fit_idx Integer index of the fit to use, or
#'     \code{NULL} (default) for all ensemble types.
#'     When \code{NULL}, the output carries all ensembles
#'     from the parent fit.
#' @param labels Optional character vector of length \eqn{q}
#'     naming the linear combinations. Defaults to column
#'     names of \code{R}, or \code{"lc1"}, \code{"lc2"}, etc.
#' @param inf_func_R An optional \eqn{(n \times p \times q)}{n x p x q}
#'     array of influence functions
#'     \eqn{\hat\Phi_{R,i}} for an estimated contrast matrix
#'     \eqn{R}. Slice \code{[,,k]} contains the IFs for column
#'     \eqn{k} of \eqn{R}. When supplied, a delta-method
#'     correction is applied to the variance. When
#'     \code{NULL} (default), \eqn{R} is treated as fixed.
#' @param dfbeta_R An optional \eqn{(n \times p \times q)}{n x p x q}
#'     array of leave-one-out perturbations
#'     \eqn{\Delta_i\hat{R}} for an estimated contrast matrix
#'     \eqn{R}. Slice \code{[,,k]} contains the perturbations
#'     for column \eqn{k} of \eqn{R}. Used alongside
#'     \code{inf_func_R} to construct \code{dfbeta} for HC3
#'     inference.
#' @param ... Currently unused.
#'
#' @return An object of class \code{"lincom"} (inheriting
#'     from \code{"ral"}) for \code{ddml} input, or
#'     \code{"lincom_rep"} (inheriting from \code{"ral_rep"})
#'     for \code{ddml_rep} input.
#'
#' @seealso \code{\link{lincom_weights_did}} for constructing
#'     DiD aggregation weights, \code{\link{dfbeta.ral}}, and
#'     \code{\link{vcov.ral}}.
#'
#' @references
#' Chernozhukov V, Chetverikov D, Demirer M, Duflo E,
#'     Hansen C B, Newey W, Robins J (2018).
#'     "Double/debiased machine learning for treatment
#'     and structural parameters." The Econometrics
#'     Journal, 21(1), C1-C68.
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' n <- 200; T_ <- 4
#' X <- matrix(rnorm(n * 2), n, 2)
#' G <- sample(c(3, 4, Inf), n, replace = TRUE,
#'             prob = c(0.3, 0.3, 0.4))
#' y <- matrix(rnorm(n * T_), n, T_)
#' for (i in seq_len(n)) {
#'   if (is.finite(G[i])) {
#'     for (j in seq_len(T_)) {
#'       if (j >= G[i]) y[i, j] <- y[i, j] + 1
#'     }
#'   }
#' }
#' fit <- ddml_attgt(y, X, t = 1:T_, G = G,
#'                 learners = list(what = ols),
#'                 sample_folds = 2,
#'                 stratify = TRUE,
#'                 silent = TRUE)
#' # Simple contrast: first cell minus second
#' p <- nrow(fit$coefficients)
#' R <- matrix(0, p, 1)
#' R[1, 1] <- 1; R[2, 1] <- -1
#' lc <- lincom(fit, R = R, labels = "ATT1-ATT2")
#' summary(lc)
#' }
#'
#' @export
lincom <- function(fit, R, ...) {
  UseMethod("lincom")
}#LINCOM

#' @rdname lincom
#' @export
#' @method lincom ddml
lincom.ddml <- function(fit, R,
                        fit_idx = NULL,
                        labels = NULL,
                        inf_func_R = NULL,
                        dfbeta_R = NULL,
                        ...) {
  R <- as.matrix(R)
  p <- nrow(fit$coefficients)
  q <- ncol(R)
  n <- fit$nobs
  stopifnot(nrow(R) == p)

  # Resolve ensemble indices
  nensb <- ncol(fit$coefficients)
  if (is.null(fit_idx)) {
    j_seq <- seq_len(nensb)
  } else {
    j_seq <- fit_idx
  }#IFELSE
  nfit <- length(j_seq)

  # Validate inf_func_R and dfbeta_R dimensions (ensemble-invariant)
  if (!is.null(inf_func_R)) {
    stopifnot(is.numeric(inf_func_R),
              length(dim(inf_func_R)) == 3,
              dim(inf_func_R)[1] == n,
              dim(inf_func_R)[2] == p,
              dim(inf_func_R)[3] == q)
  }#IF
  if (!is.null(dfbeta_R)) {
    if (is.null(inf_func_R)) {
      stop("'dfbeta_R' requires 'inf_func_R' to be supplied.",
           call. = FALSE)
    }#IF
    stopifnot(is.numeric(dfbeta_R),
              length(dim(dfbeta_R)) == 3,
              dim(dfbeta_R)[1] == n,
              dim(dfbeta_R)[2] == p,
              dim(dfbeta_R)[3] == q)
  }#IF

  # Reparameterization derivative A_gamma = R' A_theta (R')^{-1} when fixed
  # and square invertible
  R_inv_t <- NULL
  if (is.null(inf_func_R) && !is.null(fit$dinf_dtheta) && p == q &&
      qr(R)$rank == p) {
    R_inv_t <- tryCatch(solve(t(R)), error = function(e) NULL)
  }#IF

  # Allocate output arrays
  coef_mat <- matrix(NA_real_, q, nfit)
  lincom_if <- array(0, dim = c(n, q, nfit))
  has_dfbeta <- !is.null(fit$dfbeta) &&
    (is.null(inf_func_R) || !is.null(dfbeta_R))
  lincom_dfbeta <- if (has_dfbeta) {
    array(0, dim = c(n, q, nfit))
  } else {
    NULL
  }#IFELSE
  dinf_dtheta <- if (!is.null(R_inv_t)) {
    array(NA_real_, dim = c(n, q, q, nfit))
  } else {
    NULL
  }#IFELSE

  for (jj in seq_along(j_seq)) {
    j <- j_seq[jj]

    # Point estimate: R'theta_j
    theta <- fit$coefficients[, j]
    coef_mat[, jj] <- as.numeric(crossprod(R, theta))

    # Unit-level IF: R' phi_i^theta_j + Phi_{R,i}' theta_j
    theta_if <- matrix(fit$inf_func[, , j], nrow = n, ncol = p)
    lincom_if[, , jj] <- theta_if %*% R
    if (!is.null(inf_func_R)) {
      for (k in seq_len(q)) {
        lincom_if[, k, jj] <- lincom_if[, k, jj] + inf_func_R[, , k] %*% theta
      }#FOR
    }#IF

    # Unit-level DFBETA: R' Delta_i theta_j + (Delta_i R)' theta_j
    if (has_dfbeta) {
      theta_dfb <- matrix(fit$dfbeta[, , j], nrow = n, ncol = p)
      lincom_dfbeta[, , jj] <- theta_dfb %*% R
      if (!is.null(dfbeta_R)) {
        for (k in seq_len(q)) {
          lincom_dfbeta[, k, jj] <- lincom_dfbeta[, k, jj] +
            dfbeta_R[, , k] %*% theta
        }#FOR
      }#IF
    }#IF

    if (!is.null(R_inv_t)) {
      dinf_j <- array(fit$dinf_dtheta[, , , j], dim = c(n, p, p))
      T1 <- array(matrix(dinf_j, n * p, p) %*% R_inv_t, dim = c(n, p, p))
      T2 <- aperm(T1, c(1, 3, 2))
      T3 <- array(matrix(T2, n * p, p) %*% R, dim = c(n, p, p))
      dinf_dtheta[, , , jj] <- aperm(T3, c(1, 3, 2))
    }#IF
  }#FOR

  # Labels
  if (is.null(labels)) labels <- colnames(R)
  if (is.null(labels)) labels <- paste0("lc", seq_len(q))

  # Fit labels (ensemble type names)
  fit_labels <- colnames(fit$coefficients)[j_seq]
  if (is.null(fit_labels)) {
    fit_labels <- if (!is.null(fit$fit_labels)) {
      fit$fit_labels[j_seq]
    } else {
      paste0("lincom", seq_len(nfit))
    }#IFELSE
  }#IF

  rownames(coef_mat) <- labels
  colnames(coef_mat) <- fit_labels

  ral(coefficients = coef_mat,
      inf_func = lincom_if,
      dinf_dtheta = dinf_dtheta,
      dfbeta = lincom_dfbeta,
      nobs = n,
      coef_names = labels,
      cluster_variable = fit$cluster_variable,
      estimator_name = "Linear Combination",
      subclass = "lincom",
      fixed_R = is.null(inf_func_R))
}#LINCOM.DDML

# lincom.ddml_rep ==============================================================

#' @rdname lincom
#' @export
#' @method lincom ddml_rep
lincom.ddml_rep <- function(fit, R, inf_func_R = NULL,
                            dfbeta_R = NULL,
                            fit_idx = NULL,
                            labels = NULL, ...) {
  lc_fits <- lapply(fit$fits, function(f) {
    lincom(f, R = R, inf_func_R = inf_func_R,
           dfbeta_R = dfbeta_R, fit_idx = fit_idx,
           labels = labels, ...)
  })#LAPPLY

  ral_rep(lc_fits, subclass = "lincom_rep",
          fixed_R = is.null(inf_func_R))
}#LINCOM.DDML_REP

# Print methods ================================================================

#' @rdname lincom
#' @param x A \code{lincom} or \code{lincom_rep} object.
#' @export
#' @method print lincom
print.lincom <- function(x, ...) {
  cat("Linear Combination\n")
  cat("Obs:", x$nobs)
  nfit <- ncol(x$coefficients)
  if (nfit > 1) cat("  Ensembles:", nfit)
  if (!x$fixed_R) cat("  (delta-method)")
  cat("\n\n")
  cat("Use summary() for inference.\n")
  invisible(x)
}#PRINT.LINCOM

#' @rdname lincom
#' @export
#' @method print lincom_rep
print.lincom_rep <- function(x, ...) {
  cat("Linear Combination (replicated)\n")
  cat("Obs:", x$nobs,
      "  Resamples:", x$nresamples)
  nfit <- x$nfit
  if (!is.null(nfit) && nfit > 1) cat("  Ensembles:", nfit)
  if (!is.null(x$fixed_R) && !x$fixed_R) {
    cat("  (delta-method)")
  }#IF
  cat("\n\n")
  cat("Use summary() for aggregated inference.\n")
  invisible(x)
}#PRINT.LINCOM_REP

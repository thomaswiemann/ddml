#' Intro to Double/Debiased Machine Learning
#'
#' @name ddml-intro
#'
#' @description Overview of the Double/Debiased Machine Learning
#' framework shared by all \code{ddml_*} estimators
#' (\code{\link{ddml_plm}}, \code{\link{ddml_pliv}},
#' \code{\link{ddml_fpliv}}, \code{\link{ddml_ate}},
#' \code{\link{ddml_att}}, \code{\link{ddml_late}},
#' \code{\link{ddml_apo}}, \code{\link{ddml_policy}},
#' \code{\link{ddml_attgt}}). Every estimator returns an object
#' inheriting from \code{\link{ddml}} and \code{\link{ral}}; see
#' \code{\link{ddml}} to construct custom DML estimators from
#' user-supplied score components and for the common output
#' structure.
#'
#' @details Given an i.i.d. (or clustered) sample
#' \eqn{\{W_i\}_{i=1}^{n}}, all \code{ddml_*} estimators target a
#' low-dimensional parameter \eqn{\theta_0 \in \mathbb{R}^p}
#' (\eqn{p = \dim\theta_0}) identified by a moment condition
#'
#' \deqn{E[m(W; \theta_0, \eta_0)] = 0,}
#'
#' where \eqn{W} collects observed random variables and \eqn{\eta_0}
#' is a (potentially high-dimensional) nuisance parameter.
#' Throughout, the score \eqn{m} is assumed to be \emph{Neyman
#' orthogonal}, meaning its expectation at \eqn{(\theta_0, \eta_0)}
#' is locally insensitive to first-order perturbations of \eqn{\eta}
#' around \eqn{\eta_0}.
#'
#' Estimation proceeds via cross-fitting: \eqn{\{1, \ldots, n\}} is
#' randomly partitioned into \eqn{K} folds \eqn{\{I_k\}_{k=1}^{K}}
#' with training complements
#' \eqn{I_k^c = \{1, \ldots, n\} \setminus I_k}. For each fold
#' \eqn{k}, nuisance parameters are estimated on \eqn{I_k^c}
#' (\eqn{\hat\eta_{-k}}) and scores are evaluated on \eqn{I_k}. The
#' DML estimator \eqn{\hat\theta} solves
#'
#' \deqn{\frac{1}{n} \sum_{k=1}^{K} \sum_{i \in I_k}
#'   m(W_i; \hat\theta, \hat\eta_{-k}) = 0.}
#'
#' Inference is based on the influence function. Define the
#' population Jacobian
#'
#' \deqn{J(\theta, \eta) = E\!\left[
#'   \frac{\partial m(W; \theta, \eta)}
#'   {\partial \theta^\top}\right]}
#'
#' (estimator help pages write \eqn{J \equiv J(\theta_0, \eta_0)}
#' for its value at the true parameters) and its cross-fitted sample
#' analog
#'
#' \deqn{\hat{J} = \frac{1}{n} \sum_{k=1}^{K} \sum_{i \in I_k}
#'   \frac{\partial m(W_i; \hat\theta, \hat\eta_{-k})}
#'   {\partial \theta^\top}.}
#'
#' The influence function is
#'
#' \deqn{\phi(W_i; \theta, \eta, J)
#'   = -J^{-1}\,m(W_i; \theta, \eta).}
#'
#' Let \eqn{k(i) \in \{1, \ldots, K\}} denote the fold containing
#' observation \eqn{i}, and write
#' \eqn{\hat\phi_i \equiv \phi(W_i; \hat\theta, \hat\eta_{-k(i)},
#' \hat{J})}. Under regularity conditions and sufficient convergence
#' of \eqn{\hat\eta} (Chernozhukov et al., 2018; Ahrens et al.,
#' 2026), \eqn{\hat\theta} is asymptotically normal:
#'
#' \deqn{\sqrt{n}\,\hat\Sigma^{-1/2}(\hat\theta - \theta_0)
#'   \overset{d}{\to} N(0, I_p), \qquad
#'   \hat\Sigma = \frac{1}{n} \sum_{i=1}^{n}
#'   \hat\phi_i\,\hat\phi_i^\top,}
#'
#' where \eqn{I_p} is the \eqn{p \times p} identity matrix.
#' \code{vcov()} returns the finite-sample covariance matrix
#' \eqn{\hat{V} = \hat\Sigma / n = \frac{1}{n^2}\sum_{i=1}^{n}
#' \hat\phi_i\,\hat\phi_i^\top} (with HC1 and HC3 adjustments and
#' cluster-robust counterparts documented in
#' \code{\link{vcov.ral}}).
#'
#' The specific forms of \eqn{m} and \eqn{J} for each estimator are
#' documented on their respective help pages (e.g.,
#' \code{\link{ddml_plm}}, \code{\link{ddml_ate}}).
#'
#' @references
#' Ahrens A, Chernozhukov V, Hansen C B, Kozbur D, Schaffer M E,
#' Wiemann T (2026). "An Introduction to Double/Debiased Machine
#' Learning." Journal of Economic Literature, 64(4), 1263-1313.
#'
#' Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B,
#' Newey W, Robins J (2018). "Double/debiased machine learning
#' for treatment and structural parameters." The Econometrics
#' Journal, 21(1), C1-C68.
#'
#' @seealso \code{\link{ddml}}, \code{\link{ral}},
#'     \code{\link{vcov.ral}}, \code{\link{dfbeta.ral}},
#'     \code{\link{hatvalues.ral}}
#'
#' @family ddml estimators
NULL

#' Construct a \code{ddml} Object
#'
#' @family utilities
#'
#' @description Build a \code{c("ddml", "ral")} object from
#' user-supplied score components. All built-in \code{ddml_*}
#' estimators return objects of this structure; calling
#' \code{ddml()} directly enables custom DML estimators that
#' inherit all \code{ddml} and \code{\link{ral}} S3 methods. See
#' \code{\link{ddml-intro}} for the underlying mathematical
#' framework.
#'
#' @param coefficients A \eqn{p \times}{p x} \code{nfit} matrix of
#'     estimated target parameters (\eqn{p = \dim\theta_0};
#'     \code{nfit = ncol(coefficients)} is the number of ensemble
#'     specifications). Rows correspond to components of \eqn{\theta},
#'     columns to ensemble types.
#' @param scores A 3D array of evaluated Neyman orthogonal scores
#'     of dimension \eqn{n \times p \times}{n x p x} \code{nfit}
#'     (\eqn{n =} \code{nobs}).
#' @param J A 3D array of evaluated Jacobians of dimension
#'     \eqn{p \times p \times}{p x p x} \code{nfit}.
#' @param inf_func A 3D array of evaluated influence functions
#'     \eqn{\hat\phi_i} of dimension
#'     \eqn{n \times p \times}{n x p x} \code{nfit}.
#' @param nobs Number of observations.
#' @param coef_names Character vector of coefficient names
#'     (length \eqn{p}).
#' @param estimator_name Character string identifying the estimator
#'     (e.g., \code{"My Custom Estimator"}).
#' @param cluster_variable Vector of cluster identifiers (length
#'     \eqn{n}). Defaults to \code{seq_len(nobs)}.
#' @param dinf_dtheta Optional 4D array of dimension
#'     \eqn{n \times p \times p \times}{n x p x p x} \code{nfit}.
#'     The derivative \eqn{\hat{A}_i = \partial \hat\phi_i /
#'     \partial \theta^\top} (see \code{\link{ddml-intro}} and
#'     \code{\link{hatvalues.ral}}), used to compute \code{hatvalues}
#'     and default \code{dfbeta}.
#' @param dfbeta Optional 3D array of dimension
#'     \eqn{n \times p \times}{n x p x} \code{nfit}. One-step
#'     leave-one-out coefficient changes \eqn{\Delta_i\hat\theta} used
#'     for HC3 inference; see \code{\link{dfbeta.ral}}. Computed from
#'     \code{inf_func}, \code{dinf_dtheta}, and
#'     \code{cluster_variable} by default when \code{dinf_dtheta} is
#'     supplied.
#' @param subclass Optional character string prepended to the class
#'     vector, giving \code{c(subclass, "ddml", "ral")}.
#' @param ensemble_weights,mspe,r2,fitted,splits,loss Optional
#'     per-equation stacking diagnostics and cross-fitting
#'     pass-through objects stored on the returned fit (used by
#'     \code{\link{summary.ddml}}, \code{\link{diagnostics}}, and
#'     \code{fitted}/\code{splits} re-estimation; see
#'     \code{\link{ddml_plm}}).
#' @param ensemble_type,sample_folds,cv_folds,shortstack,call Optional
#'     estimation metadata stored on the returned object for display
#'     and \code{\link{glance.ddml}} (\code{ensemble_type} defaults to
#'     \code{colnames(coefficients)}; \code{shortstack} to
#'     \code{FALSE}; \code{call} to \code{match.call()}).
#' @param ... Additional named components passed through onto the
#'     returned object.
#'
#' @return An object of S3 class \code{c("ddml", "ral")} (or
#'     \code{c(subclass, "ddml", "ral")}) storing \code{nfit}
#'     (\code{ncol(coefficients)}), \code{fit_labels}
#'     (\code{colnames(coefficients)}), \code{dfbeta} (computed from
#'     \code{dinf_dtheta} when omitted), and all supplied arguments
#'     and \code{...} elements under the same names.
#'
#' @section S3 methods:
#' The following generic methods are available for all
#' \code{ddml} objects: \code{\link{summary.ddml}},
#' \code{\link{coef.ral}}, \code{\link{vcov.ral}},
#' \code{\link{confint.ral}}, \code{\link{dfbeta.ral}},
#' \code{\link{hatvalues.ral}}, \code{\link{nobs.ral}},
#' \code{\link{tidy.ddml}}, \code{\link{glance.ddml}},
#' \code{\link{as.list.ddml}}, and \code{\link{diagnostics}}.
#'
#' @seealso \code{\link{ddml-intro}}, \code{\link{ral}}
#'
#' @export
#'
#' @examples
#' # A minimal example: construct a ddml object from pre-computed
#' #     score components for a simple mean estimator.
#' n <- 100
#' y <- rnorm(n)
#' theta <- mean(y)
#'
#' scores <- array(y - theta, dim = c(n, 1, 1))
#' J <- array(-1, dim = c(1, 1, 1))
#' inf_func <- array(y - theta, dim = c(n, 1, 1))
#' dinf_dtheta <- array(-1, dim = c(n, 1, 1, 1))
#' coef <- matrix(theta, 1, 1, dimnames = list("mean", "custom"))
#'
#' fit <- ddml(coefficients = coef, scores = scores, J = J,
#'         inf_func = inf_func, nobs = n, coef_names = "mean",
#'         dinf_dtheta = dinf_dtheta,
#'         estimator_name = "Sample Mean")
#' summary(fit)
ddml <- function(coefficients, scores, J, inf_func,
                 nobs, coef_names, estimator_name,
                 ensemble_type = colnames(coefficients),
                 cluster_variable = seq_len(nobs),
                 sample_folds = NULL,
                 cv_folds = NULL,
                 shortstack = FALSE,
                 ensemble_weights = NULL,
                 mspe = NULL, r2 = NULL,
                 fitted = NULL, splits = NULL,
                 call = match.call(),
                 subclass = NULL,
                 dinf_dtheta = NULL,
                 dfbeta = NULL,
                 loss = NULL,
                 ...) {
  # Validate required fields
  if (!is.matrix(coefficients)) {
    stop("'coefficients' must be a matrix.", call. = FALSE)
  }#IF
  if (length(dim(scores)) != 3) {
    stop("'scores' must be a 3D array.", call. = FALSE)
  }#IF
  if (length(dim(J)) != 3) {
    stop("'J' must be a 3D array.", call. = FALSE)
  }#IF
  if (!is.numeric(inf_func) || length(dim(inf_func)) != 3) {
    stop("'inf_func' must be a 3D numeric array.", call. = FALSE)
  }#IF
  if (!is.null(dinf_dtheta) && !is.array(dinf_dtheta)) {
    stop("'dinf_dtheta' must be a 4D array or NULL.", call. = FALSE)
  }#IF

  # Dimension consistency
  p <- nrow(coefficients)
  nensb <- ncol(coefficients)
  if (dim(scores)[1] != nobs || dim(scores)[2] != p ||
      dim(scores)[3] != nensb) {
    stop("'scores' dimensions must be (nobs x p x nensb).",
         call. = FALSE)
  }#IF
  if (dim(J)[1] != p || dim(J)[2] != p ||
      dim(J)[3] != nensb) {
    stop("'J' dimensions must be (p x p x nensb).", call. = FALSE)
  }#IF
  if (dim(inf_func)[1] != nobs || dim(inf_func)[2] != p ||
      dim(inf_func)[3] != nensb) {
    stop("'inf_func' dimensions must be (nobs x p x nensb).", call. = FALSE)
  }#IF
  if (!is.null(dinf_dtheta)) {
    if (length(dim(dinf_dtheta)) != 4 ||
        dim(dinf_dtheta)[1] != nobs || dim(dinf_dtheta)[2] != p ||
        dim(dinf_dtheta)[3] != p || dim(dinf_dtheta)[4] != nensb) {
      stop("'dinf_dtheta' dimensions must be (nobs x p x p x nensb).", call. = FALSE)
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
        dim(dfbeta)[3] != nensb) {
      stop("'dfbeta' dimensions must be (nobs x p x nensb).", call. = FALSE)
    }#IF
  }#IF

  # Assemble the object
  obj <- c(list(
    coefficients = coefficients,
    ensemble_weights = ensemble_weights,
    mspe = mspe,
    r2 = r2,
    inf_func = inf_func,
    dinf_dtheta = dinf_dtheta,
    dfbeta = dfbeta,
    scores = scores, J = J,
    coef_names = coef_names,
    estimator_name = estimator_name,
    ensemble_type = ensemble_type,
    nobs = nobs,
    nfit = ncol(coefficients),
    fit_labels = colnames(coefficients),
    sample_folds = sample_folds,
    cv_folds = cv_folds,
    shortstack = shortstack,
    cluster_variable = cluster_variable,
    fitted = fitted,
    splits = splits,
    loss = loss,
    call = call), list(...))

  cls <- if (!is.null(subclass)) c(subclass, "ddml", "ral") else
    c("ddml", "ral")
  class(obj) <- cls
  obj
}#DDML

# S3 methods ===================================================================
# Inference methods (coef, nobs, vcov, confint, dfbeta, hatvalues, tidy, glance)
# are inherited from the "ral" superclass in ral.R.

#' Summary for DDML Estimators
#'
#' @description Computes a coefficient table with estimates,
#' standard errors, z-values, and p-values for all
#' ensemble types. Standard errors are based on a
#' heteroskedasticity-robust sandwich variance; see
#' \code{\link{vcov.ral}} for the HC0/HC1/HC3 formulas.
#'
#' @param object An object of class \code{ddml}.
#' @param type Character. HC type (\code{"HC0"},
#'     \code{"HC1"}, or \code{"HC3"}). Default
#'     \code{"HC1"}.
#' @param ... Currently unused.
#'
#' @return An object of class \code{summary.ddml} with:
#' \describe{
#'     \item{\code{coefficients}}{A 3-dimensional array
#'         (\eqn{p \times 4 \times}{p x 4 x} \code{nfit}, where
#'         \code{nfit} is the number of ensemble specifications) of
#'         estimates, standard errors, z-values, and p-values.}
#'     \item{\code{type}}{The HC type used.}
#'     \item{\code{nobs}}{Number of observations.}
#'     \item{\code{sample_folds}}{Number of cross-fitting
#'         folds.}
#'     \item{\code{ensemble_type}}{Ensemble type labels.}
#' }
#'
#' @examples
#' \donttest{
#' y <- AE98[, "worked"]
#' D <- AE98[, "morekids"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#' plm_fit <- ddml_plm(y, D, X,
#'                     learners = list(what = ols),
#'                     sample_folds = 2, silent = TRUE)
#' summary(plm_fit)
#' summary(plm_fit, type = "HC3")
#' }
#'
#' @seealso \code{\link{vcov.ral}}
#'
#' @family ddml inference
#' @method summary ddml
#' @export
summary.ddml <- function(object, type = "HC1", ...) {
  type <- match.arg(type, c("HC0", "HC1", "HC3"))

  single_learner <- if (!is.null(object$ensemble_weights) &&
                        length(object$ensemble_weights) > 0) {
    ncol(object$coefficients) == 1L &&
      all(vapply(object$ensemble_weights, function(w) {
        is.null(w) || NROW(w) == 1L
      }, logical(1)))#VAPPLY
  } else if (!is.null(object$learners)) {
    is_single_learner(object$learners) && ncol(object$coefficients) == 1L
  } else {
    FALSE
  }#IFELSE
  ens_type <- if (single_learner) "single base learner" else
    object$ensemble_type
  object$fit_labels <- ens_type

  # Delegate table computation to ral
  result <- summary.ral(object, type = type, ...)

  # Attach DML-specific fields
  result$model_type    <- class(object)[1]
  result$sample_folds  <- object$sample_folds
  result$shortstack    <- object$shortstack
  result$ensemble_type <- ens_type

  class(result) <- c(
    paste0("summary.", class(object)[1]),
    "summary.ddml")
  result
}#SUMMARY.DDML

#' @rdname summary.ddml
#'
#' @param x An object of class \code{summary.ddml}.
#' @param digits Number of significant digits. Default 3.
#'
#' @method print summary.ddml
#' @export
print.summary.ddml <- function(x, digits = 3, ...) {
  model_name <- x$estimator_name
  if (is.null(model_name)) model_name <- x$model_type

  cat("DDML estimation:", model_name, "\n")
  cat("Obs:", x$nobs,
      "  Folds:", x$sample_folds)
  if (!is.null(x$shortstack) && x$shortstack) {
    cat("  Stacking: short-stack")
  }#IF
  if (!is.null(x$type) && x$type != "HC1") {
    cat("  SE:", x$type)
  }#IF
  cat("\n\n")

  print_coef_tables(x$coefficients, fit_label = "Ensemble type",
                    digits = digits)

  invisible(x)
}#PRINT.SUMMARY.DDML

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

#' Tidy a DDML Object
#'
#' DML-specific tidy method. Adds \code{ensemble_type}
#' column labeling based on the estimator's learner/ensemble
#' configuration. Delegates to \code{tidy.ral} for the base
#' table computation.
#'
#' @param x A \code{ddml} object.
#' @param ensemble_idx Integer index of the ensemble type to
#'     report. Defaults to 1. Set to \code{NULL} for all.
#' @param conf.int Logical. Include confidence intervals?
#'     Default \code{FALSE}.
#' @param conf.level Confidence level. Default 0.95.
#' @param type Character. HC type. Default \code{"HC1"}.
#' @param uniform Logical. Uniform CIs? Default \code{FALSE}.
#' @param bootstraps Integer. Bootstrap draws. Default 999.
#' @param ... Currently unused.
#'
#' @return A \code{data.frame} with columns \code{term},
#'     \code{estimate}, \code{std.error}, \code{statistic},
#'     \code{p.value}, and \code{ensemble_type}.
#'
#' @examples
#' \donttest{
#' y <- AE98[, "worked"]
#' D <- AE98[, "morekids"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#' plm_fit <- ddml_plm(y, D, X,
#'                     learners = list(what = ols),
#'                     sample_folds = 2, silent = TRUE)
#' tidy(plm_fit)
#' tidy(plm_fit, conf.int = TRUE)
#' }
#'
#' @export
#' @method tidy ddml
tidy.ddml <- function(x, ensemble_idx = 1, conf.int = FALSE,
                      conf.level = 0.95,
                      type = "HC1",
                      uniform = FALSE,
                      bootstraps = 999L, ...) {
  res <- tidy.ral(x, fit_idx = ensemble_idx,
                  conf.int = conf.int,
                  conf.level = conf.level,
                  type = type, uniform = uniform,
                  bootstraps = bootstraps)
  # Rename fit_label -> ensemble_type for DML compatibility
  names(res)[names(res) == "fit_label"] <- "ensemble_type"
  res
}#TIDY.DDML

#' Glance at a DDML Object
#'
#' DML-specific glance method. Includes DML fields like
#' \code{sample_folds}, \code{shortstack}, and
#' \code{model_type}.
#'
#' @param x A \code{ddml} object.
#' @param ... Currently unused.
#'
#' @return A one-row \code{data.frame}.
#'
#' @examples
#' \donttest{
#' y <- AE98[, "worked"]
#' D <- AE98[, "morekids"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#' plm_fit <- ddml_plm(y, D, X,
#'                     learners = list(what = ols),
#'                     sample_folds = 2, silent = TRUE)
#' glance(plm_fit)
#' }
#'
#' @export
#' @method glance ddml
glance.ddml <- function(x, ...) {
  data.frame(
    nobs = x$nobs,
    sample_folds = x$sample_folds,
    shortstack = if (is.null(x$shortstack)) FALSE else
      x$shortstack,
    ensemble_type = paste(x$ensemble_type, collapse = ", "),
    model_type = class(x)[1],
    estimator_name = if (is.null(x$estimator_name)) class(x)[1]
      else x$estimator_name,
    stringsAsFactors = FALSE
  )
}#GLANCE.DDML

# List conversion ==============================================================

# Fields explicitly assembled by the ddml() constructor.
# Everything else on the object is estimator-specific (passed via ...).
DDML_CORE_FIELDS <- c(
  "coefficients", "ensemble_weights", "mspe", "r2",
  "inf_func", "dinf_dtheta", "dfbeta", "scores", "J",
  "coef_names", "estimator_name", "ensemble_type",
  "nobs", "nfit", "fit_labels",
  "sample_folds", "cv_folds", "shortstack",
  "cluster_variable", "fitted", "splits", "loss", "call"
)

#' Split a DDML Object by Ensemble Type
#'
#' Returns a named list of single-ensemble \code{ddml}
#'     objects. Each element retains all S3 methods
#'     (\code{summary}, \code{tidy}, \code{glance},
#'     \code{confint}, \code{vcov}).
#'
#' @param x An object inheriting from class \code{ddml}.
#' @param ... Currently unused.
#'
#' @return A named list of length \code{nfit}.
#'
#' @examples
#' \donttest{
#' y <- AE98[, "worked"]
#' D <- AE98[, "morekids"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace")]
#' fit <- ddml_plm(y, D, X,
#'                 learners = list(
#'                   list(what = ols),
#'                   list(what = mdl_glmnet)),
#'                 ensemble_type = c("nnls", "singlebest"),
#'                 sample_folds = 2, silent = TRUE)
#' as.list(fit)
#' }
#'
#' @method as.list ddml
#' @export
as.list.ddml <- function(x, ...) {
  nfit <- ncol(x$coefficients)
  labels <- x$fit_labels
  if (is.null(labels)) labels <- x$ensemble_type
  if (is.null(labels)) labels <- paste0("fit", seq_len(nfit))

  sub <- setdiff(class(x), c("ddml", "ral"))[1]

  out <- vector("list", nfit)
  names(out) <- labels
  for (j in seq_len(nfit)) {
    dinf_j <- if (!is.null(x$dinf_dtheta)) {
      x$dinf_dtheta[, , , j, drop = FALSE]
    }#IF
    dfb_j <- if (!is.null(x$dfbeta)) {
      x$dfbeta[, , j, drop = FALSE]
    }#IF
    obj <- ddml(
      coefficients = x$coefficients[, j, drop = FALSE],
      scores = x$scores[, , j, drop = FALSE],
      J = x$J[, , j, drop = FALSE],
      inf_func = x$inf_func[, , j, drop = FALSE],
      dinf_dtheta = dinf_j,
      dfbeta = dfb_j,
      nobs = x$nobs,
      coef_names = x$coef_names,
      estimator_name = x$estimator_name,
      ensemble_type = labels[j],
      cluster_variable = x$cluster_variable,
      sample_folds = x$sample_folds,
      cv_folds = x$cv_folds,
      shortstack = x$shortstack,
      ensemble_weights = x$ensemble_weights,
      mspe = x$mspe,
      r2 = x$r2,
      fitted = x$fitted,
      splits = x$splits,
      loss = x$loss,
      call = x$call,
      subclass = sub)
    # Carry through estimator-specific fields generically
    for (nm in setdiff(names(x), DDML_CORE_FIELDS)) {
      obj[[nm]] <- x[[nm]]
    }#FOR
    out[[j]] <- obj
  }#FOR
  out
}#AS.LIST.DDML

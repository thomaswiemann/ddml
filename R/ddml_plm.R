#' Estimator for the Partially Linear Regression Coefficient
#'
#' @family ddml estimators
#'
#' @description Estimator for the partially linear regression coefficient.
#'
#' @details
#' \strong{Parameter of Interest:} \code{ddml_plm} provides a Double/Debiased
#'     Machine Learning estimator for the partially linear regression
#'     coefficient \eqn{\theta_0} on endogenous variables \eqn{D} given
#'     outcome \eqn{Y} and controls \eqn{X}, defined by the model
#'
#' \deqn{Y = D^\top \theta_0 + g_0(X) + \varepsilon, \quad E[D\varepsilon] = 0, \quad E[\varepsilon \mid X] = 0,}
#'
#' where \eqn{W \equiv (Y, D, X)} is the observed random vector such
#'     that \eqn{E[\mathrm{Var}(D \mid X)]} is positive definite, and
#'     \eqn{g_0(X)} is an unknown nuisance function.
#'
#' \strong{Nuisance Parameters:} The nuisance parameters are
#'     \eqn{\eta = (\ell, r)} taking true values
#'     \eqn{\ell_0(X) = E[Y \mid X]} and \eqn{r_0(X) = E[D \mid X]}.
#'
#' \strong{Neyman Orthogonal Score:} The Neyman orthogonal score is:
#'
#' \deqn{m(W; \theta, \eta) = (D - r(X))[(Y - \ell(X)) - (D - r(X))^\top \theta]}
#'
#' \strong{Jacobian:}
#'
#' \deqn{J = -E[(D - r_0(X))(D - r_0(X))^\top]}
#'
#' See \code{\link{ddml-intro}} for how the influence function
#' and inference are derived from these components.
#'
#' @param y The outcome variable.
#' @param D A matrix of endogenous variables.
#' @param X A (sparse) matrix of control variables.
#' @param learners May take one of two forms, depending on whether a
#'     single learner or stacking with multiple learners is used for
#'     estimation of the conditional expectation functions.
#'     If a single learner is used, \code{learners} is a list with
#'     two named elements:
#'     \describe{
#'         \item{\code{what}}{The base learner function. The function
#'             must be such that it predicts a named input \code{y}
#'             using a named input \code{X}.}
#'         \item{\code{args}}{Optional arguments to be passed to
#'             \code{what}.}
#'     }
#'     If stacking with multiple learners is used, \code{learners} is
#'     a list of lists, each containing three named elements:
#'     \describe{
#'         \item{\code{what}}{The base learner function. The function
#'             must be such that it predicts a named input \code{y}
#'             using a named input \code{X}.}
#'         \item{\code{args}}{Optional arguments to be passed to
#'             \code{what}.}
#'         \item{\code{assign_X}}{An optional vector of column indices
#'             corresponding to control variables in \code{X} that
#'             are passed to the base learner.}
#'     }
#'     Omission of the \code{args} element results in default
#'     arguments being used in \code{what}. Omission of
#'     \code{assign_X} results in inclusion of all variables in
#'     \code{X}.
#' @param learners_DX Optional argument to allow for different estimators of
#'     \eqn{E[D|X]}. Setup is identical to \code{learners}.
#' @param sample_folds Number of cross-fitting folds.
#' @param ensemble_type Ensemble method to combine base learners into
#'     final estimate of the conditional expectation functions.
#'     Possible values are:
#'     \describe{
#'         \item{\code{"nnls"}}{Non-negative least squares.}
#'         \item{\code{"nnls1"}}{Non-negative least squares with the
#'             constraint that all weights sum to one.}
#'         \item{\code{"singlebest"}}{Select base learner with minimum
#'             mean squared prediction error (MSPE, or evaluation loss).}
#'         \item{\code{"ols"}}{Ordinary least squares.}
#'         \item{\code{"average"}}{Simple average over base learners.}
#'     }
#'     Multiple ensemble types may be passed as a vector of strings.
#' @param shortstack Boolean to use short-stacking.
#' @param cv_folds Number of folds used for cross-validation in
#'     ensemble construction.
#' @param custom_ensemble_weights A numerical matrix with
#'     user-specified ensemble weights. Each column corresponds to a
#'     custom ensemble specification, each row corresponds to a base
#'     learner in \code{learners} (in chronological order). Optional
#'     column names are used to name the estimation results
#'     corresponding to the custom ensemble specification.
#' @param custom_ensemble_weights_DX Optional argument to allow for different
#'     custom ensemble weights for \code{learners_DX}. Setup is identical to
#'     \code{custom_ensemble_weights}. Note: \code{custom_ensemble_weights} and
#'     \code{custom_ensemble_weights_DX} must have the same number of columns.
#' @param cluster_variable A vector of cluster indices.
#' @param silent Boolean to silence estimation updates.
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
#' @param fitted An optional named list of per-equation cross-fitted
#'     predictions, typically obtained from a previous fit via
#'     \code{fit$fitted}. When supplied (together with \code{splits}),
#'     base learners are not re-fitted; only ensemble weights are
#'     recomputed. This allows fast re-estimation with a different
#'     \code{ensemble_type}.
#' @param splits An optional list of sample split objects, typically
#'     obtained from a previous fit via \code{fit$splits}. Must be
#'     supplied when \code{fitted} is provided. Can also be used
#'     standalone to provide pre-computed sample folds.
#' @param save_crossval Logical indicating whether to store the inner
#'     cross-validation residuals used for ensemble weight
#'     computation. Default \code{TRUE}. When \code{TRUE}, subsequent
#'     pass-through calls with data-driven ensembles (e.g.,
#'     \code{"nnls"}) reproduce per-fold weights exactly. Set to
#'     \code{FALSE} to reduce object size at the cost of approximate
#'     weight recomputation.
#' @param ... Additional arguments passed to internal methods.
#'
#' @return \code{ddml_plm} returns an object of S3 class
#'     \code{c("ddml_plm", "ddml", "ral")}. See \code{\link{ddml}}
#'     for the common output structure. Additional pass-through
#'     fields: \code{learners}, \code{learners_DX}.
#' @export
#'
#' @examples
#' # Construct variables from the included Angrist & Evans (1998) data
#' y <- AE98[, "worked"]
#' D <- AE98[, "morekids"]
#' X <- AE98[, c("age","agefst","black","hisp","othrace","educ")]
#'
#' # Estimate the partially linear model using a single base learner, ridge.
#' plm_fit <- ddml_plm(y, D, X,
#'                     learners = list(what = mdl_glmnet,
#'                                     args = list(alpha = 0)),
#'                     sample_folds = 2,
#'                     silent = TRUE)
#' summary(plm_fit)
#'
#' # Estimate the partially linear model using short-stacking with base learners
#' #     ols, lasso, and ridge. We can also use custom_ensemble_weights
#' #     to estimate the PLM using every individual base learner.
#' weights_everylearner <- diag(1, 3)
#' colnames(weights_everylearner) <- c("mdl:ols", "mdl:lasso", "mdl:ridge")
#' plm_fit <- ddml_plm(y, D, X,
#'                     learners = list(list(what = ols),
#'                                     list(what = mdl_glmnet),
#'                                     list(what = mdl_glmnet,
#'                                          args = list(alpha = 0))),
#'                     ensemble_type = 'nnls',
#'                     custom_ensemble_weights = weights_everylearner,
#'                     shortstack = TRUE,
#'                     sample_folds = 2,
#'                     silent = TRUE)
#' summary(plm_fit)
#'
#' \donttest{
#' # Re-estimate with a different ensemble type using pass-through
#' #     (skips cross-fitting, only recomputes ensemble weights).
#' plm_fit2 <- ddml_plm(y, D, X,
#'                      learners = list(list(what = ols),
#'                                      list(what = mdl_glmnet),
#'                                      list(what = mdl_glmnet,
#'                                           args = list(alpha = 0))),
#'                      ensemble_type = 'average',
#'                      shortstack = TRUE,
#'                      sample_folds = 2,
#'                      silent = TRUE,
#'                      fitted = plm_fit$fitted,
#'                      splits = plm_fit$splits)
#' summary(plm_fit2)
#' }
ddml_plm <- function(y, D, X,
                     learners,
                     learners_DX = learners,
                     sample_folds = 10,
                     ensemble_type = "nnls",
                     shortstack = FALSE,
                     cv_folds = 10,
                     custom_ensemble_weights = NULL,
                     custom_ensemble_weights_DX = custom_ensemble_weights,
                     cluster_variable = seq_along(y),
                     silent = FALSE,
                     parallel = NULL,
                     fitted = NULL,
                     splits = NULL,
                     save_crossval = TRUE,
                     ...) {
  cl <- match.call()

  # Preliminaries

  dots <- list(...)
  messages <- resolve_messages(dots, "ddml_plm", list(
    y_X = "E[Y|X]"))

  validate_inputs(y = y, D = D, X = X, learners = learners,
                  ensemble_type = ensemble_type,
                  cluster_variable = cluster_variable)
  validate_custom_weights(custom_ensemble_weights, learners)
  validate_custom_weights(custom_ensemble_weights_DX,
                          learners_DX)

  nobs <- length(y)
  D <- as.matrix(D)
  nD <- ncol(D)

  validate_fitted_splits_pair(fitted, splits)

  indxs <- get_sample_splits(
    cluster_variable = cluster_variable,
    sample_folds = sample_folds,
    cv_folds = if (uses_cv(shortstack, learners, learners_DX)) cv_folds,
    subsamples = splits[[1]]$subsamples,
    cv_subsamples = splits[[1]]$cv_subsamples)

  t0 <- proc.time()[3]
  announce_start(messages, parallel, silent)

  # Reduced-form estimation

  # E[Y|X]
  y_X_res <- get_CEF(y, X,
                     learners = learners,
                     ensemble_type = ensemble_type,
                     shortstack = shortstack,
                     custom_ensemble_weights = custom_ensemble_weights,
                     subsamples = indxs$subsamples,
                     cv_subsamples = indxs$cv_subsamples,
                     silent = silent, label = messages$y_X,
                     parallel = parallel,
                     fitted = fitted$y_X)

  # E[D|X]
  D_X_res_list <- vector("list", nD)
  for (k in seq_len(nD)) {
    D_X_res_list[[k]] <- get_CEF(
      D[, k, drop = FALSE], X,
      learners = learners_DX,
      ensemble_type = ensemble_type,
      shortstack = shortstack,
      custom_ensemble_weights = custom_ensemble_weights_DX,
      subsamples = indxs$subsamples,
      cv_subsamples = indxs$cv_subsamples,
      silent = silent,
      label = paste0("E[D", k, "|X]"),
      parallel = parallel,
      fitted = fitted[[paste0("D", k, "_X")]])
  }#FOR

  ensemble_type <- y_X_res$ensemble_type
  nensb <- if (is.null(ensemble_type)) 1L
    else length(ensemble_type)

  # Target parameter & influence function

  coef <- matrix(0, nD + 1, nensb)
  scores <- array(NA_real_, dim = c(nobs, nD + 1, nensb))
  J <- array(NA_real_, dim = c(nD + 1, nD + 1, nensb))
  inf_func <- array(NA_real_, dim = c(nobs, nD + 1, nensb))
  dinf_dtheta <- array(NA_real_, dim = c(nobs, nD + 1, nD + 1, nensb))
  for (j in seq_len(nensb)) {
    D_r <- D - get_cf_fitted(D_X_res_list, j)
    y_r <- y - cbind(y_X_res$cf_fitted)[, j]

    D_r_mat <- as.matrix(D_r)
    X_full <- cbind(D_r_mat, 1)
    
    coef_ols_j <- as.vector(qr.solve(X_full, y_r))
    coef[, j] <- coef_ols_j
    e_j <- as.vector(y_r - X_full %*% coef_ols_j)
    
    scores[, , j] <- X_full * e_j
    J[, , j] <- -crossprod(X_full) / nobs

    # Influence function
    J_inv <- csolve(matrix(J[, , j], nD + 1, nD + 1))
    inf_func[, , j] <- -matrix(scores[, , j], nobs, nD + 1) %*% t(J_inv)
    
    # Derivative of the influence function with respect to theta
    U <- X_full %*% t(J_inv)
    dinf_dtheta[, , , j] <- sapply(seq_len(nD + 1), function(k) {
      X_full[, k] * U
    }, simplify = "array")#SAPPLY
  }#FOR

  cn_weights <- dimnames(y_X_res$weights)[[2]]
  colnames(coef) <- if (is.null(cn_weights)) ensemble_type else cn_weights
  cn_j <- colnames(D)
  if (is.null(cn_j)) cn_j <- paste0("D", seq_len(nD))
  rownames(coef) <- c(cn_j, "(Intercept)")
  coef_names <- rownames(coef)

  # Output

  # Ensemble metrics
  ensemble_weights <- list(y_X = y_X_res$weights)
  mspe <- list(y_X = y_X_res$mspe)
  r2 <- list(y_X = y_X_res$r2)
  for (k in seq_len(nD)) {
    eq <- paste0("D", k, "_X")
    ensemble_weights[[eq]] <- D_X_res_list[[k]]$weights
    mspe[[eq]] <- D_X_res_list[[k]]$mspe
    r2[[eq]] <- D_X_res_list[[k]]$r2
  }#FOR

  announce_finish(t0, messages, silent)

  ddml(
    coefficients = coef,
    ensemble_weights = ensemble_weights,
    mspe = mspe,
    r2 = r2,
    inf_func = inf_func, dinf_dtheta = dinf_dtheta,
    scores = scores, J = J,
    coef_names = coef_names,
    estimator_name = "Partially Linear Model",
    ensemble_type = ensemble_type,
    nobs = nobs,
    sample_folds = sample_folds,
    cv_folds = if (shortstack) NULL else cv_folds,
    shortstack = shortstack,
    cluster_variable = cluster_variable,
    fitted = c(
      list(y_X = build_fitted_entry(y_X_res, save_crossval)),
      build_fitted_flat(D_X_res_list, save_crossval,
                        "D", "_X")),
    splits = stats::setNames(
      rep(list(list(subsamples = indxs$subsamples,
                    cv_subsamples = indxs$cv_subsamples)),
          length(ensemble_weights)),
      names(ensemble_weights)),
    call = cl,
    subclass = "ddml_plm",
    # ddml_plm-specific fields
    learners = learners,
    learners_DX = learners_DX
  )
}#DDML_PLM

# Collection of small internal functions

# Resolve estimator progress messages.
#
# Merges user-supplied message overrides (passed via dots by
# internal callers like ddml_ate) with estimator defaults.
# Standard start/finish templates are derived from `name`.
#
# @param dots The `list(...)` captured in the estimator.
# @param name Estimator name, e.g. "ddml_apo".
# @param labels Named list of equation-specific labels,
#   e.g. list(y_X = "E[Y|D=1,X]", D_X = "P(D=1|X)").
# @return A named list of message strings.
resolve_messages <- function(dots, name, labels = list()) {
  defaults <- c(
    list(start = paste0(name, ": estimating (%s)"),
         finish = paste0(name, ": completed in %s s")),
    labels)
  user <- dots[["messages"]]
  if (is.null(user)) return(defaults)
  c(user, defaults[setdiff(names(defaults), names(user))])
}#RESOLVE_MESSAGES

# Emit the estimator start message with mode info.
announce_start <- function(messages, parallel, silent) {
  mode_str <- if (!is.null(parallel)) {
    p <- parse_parallel(parallel)
    paste0("parallel, ", p$num_cores, " cores")
  } else {
    "sequential"
  }#IFELSE
  if (!is.null(messages$start) && messages$start != "") {
    info_msg(sprintf(messages$start, mode_str),
             silent = silent)
  }#IF
}#ANNOUNCE_START

# Emit the estimator finish message with elapsed time.
announce_finish <- function(t0, messages, silent) {
  elapsed <- round(proc.time()[3] - t0, 1)
  if (!is.null(messages$finish) && messages$finish != "") {
    info_msg(sprintf(messages$finish, elapsed),
             silent = silent)
  }#IF
}#ANNOUNCE_FINISH

# Solve linear system or compute (generalized) inverse.
csolve <- function(X, b = NULL) {
  if (is.null(b)) {
    X_inv <- tryCatch(solve(X), error = function(e) NULL)
    if (is.null(X_inv) || anyNA(X_inv)) {
      X_inv <- MASS::ginv(X)
    }#IF
    return(X_inv)
  }#IF
  sol <- tryCatch(
    suppressWarnings(Matrix::solve(X, b)),
    error = function(e) NULL)
  if (is.null(sol) || anyNA(sol)) {
    sol <- MASS::ginv(as.matrix(X)) %*% as.matrix(b)
  }#IF
  sol
}#CSOLVE

# Extract ensemble cross-fitted predictions from a CEF result list.
get_cf_fitted <- function(res_list, j) {
  vapply(res_list, function(x) x$cf_fitted[, j],
         FUN.VALUE = res_list[[1]]$cf_fitted[, 1])
}#GET_CF_FITTED

# Function to trim propensity scores and warn user
trim_propensity_scores <- function(m_X, trim, ensemble_type,
                                   silent = FALSE) {
  nensb <- length(ensemble_type)
  for (j in seq_len(nensb)) {
    indx_trim_0 <- which(m_X[, j] <= trim)
    indx_trim_1 <- which(m_X[, j] >= 1 - trim)
    ntrim <- length(c(indx_trim_0, indx_trim_1))
    if (ntrim > 0) {
      if (!silent) {
        if (nensb == 1) {
          warning(paste0(ntrim,
                         " propensity scores were trimmed."),
                  call. = FALSE)
        } else {
          warning(paste0(ensemble_type[j], ": ", ntrim,
                         " propensity scores were trimmed."),
                  call. = FALSE)
        }#IFELSE
      }#IF
      m_X[indx_trim_0, j] <- trim
      m_X[indx_trim_1, j] <- 1 - trim
    }#IF
  }#FOR
  # Return trimmed scores
  m_X
}#TRIM_PROPENSITY_SCORES

# Detect whether learners is a single-learner spec or stacking.
# Single: list(what = fn, args = ...) — first element is not a list.
# Stacking: list(list(what = fn), list(what = fn2)) — first element is a list.
is_single_learner <- function(learners) {
  is.list(learners) && !is.list(learners[[1]])
}#IS_SINGLE_LEARNER

# Check whether inner cross-validation splits are needed.
uses_cv <- function(shortstack, ...) {
  !shortstack && any(!vapply(list(...), is_single_learner, logical(1)))
}#USES_CV

# Ensure all learner specs have $what set.
# Accepts $fun as deprecated alias. Removes $fun after resolving.
normalize_learners <- function(learners) {
  resolve <- function(l) {
    if (!is.null(l$what)) return(l$what)
    if (!is.null(l$fun)) {
      message("Note: 'fun' in learner specifications ",
              "is deprecated. Use 'what' instead.")
      return(l$fun)
    }#IF
    stop("Learner must have a 'what' element.",
         call. = FALSE)
  }#RESOLVE

  if (is_single_learner(learners)) {
    learners$what <- resolve(learners)
    learners$fun <- NULL
    return(learners)
  }#IF
  for (i in seq_along(learners)) {
    learners[[i]]$what <- resolve(learners[[i]])
    learners[[i]]$fun <- NULL
  }#FOR
  learners
}#NORMALIZE_LEARNERS

# Fit a single base learner to y and X, with tryCatch wrapping.
fit_learner <- function(learner, y, X) {
  if (is.null(learner$assign_X))
    learner$assign_X <- seq_len(ncol(X))
  mdl_fun <- list(what = learner$what, args = learner$args)
  mdl_fun$args$y <- y
  mdl_fun$args$X <- X[, learner$assign_X, drop = FALSE]
  tryCatch(
    do.call(do.call, mdl_fun),
    error = function(e) {
      stop("Learner fitting failed: ", conditionMessage(e),
           call. = FALSE)
    })#TRYCATCH
}#FIT_LEARNER

# Count custom ensemble weight columns (0L when NULL).
n_custom <- function(custom_weights) {
  if (is.null(custom_weights)) 0L else ncol(custom_weights)
}#N_CUSTOM

validate_fitted_splits_pair <- function(fitted, splits) {
  if (is.null(fitted)) return(invisible(NULL))
  if (is.null(splits)) {
    stop("'splits' must be supplied when 'fitted' is ",
         "supplied.", call. = FALSE)
  }#IF
}#VALIDATE_FITTED_SPLITS_PAIR

build_fitted_entry <- function(res, save_crossval,
                               include_auxiliary = FALSE) {
  entry <- list(cf_fitted = res$cf_fitted,
                cf_fitted_bylearner = res$cf_fitted_bylearner,
                cf_loss_bylearner = res$cf_loss_bylearner,
                cf_resid_bylearner = res$cf_resid_bylearner)
  if (save_crossval) {
    entry$cv_fitted_byfold <- res$cv_fitted_byfold
    entry$cv_resid_byfold <- res$cv_resid_byfold
  }#IF
  if (include_auxiliary) {
    entry$auxiliary_fitted <- res$auxiliary_fitted
    entry$auxiliary_fitted_bylearner <-
      res$auxiliary_fitted_bylearner
  }#IF
  entry
}#BUILD_FITTED_ENTRY

build_fitted_flat <- function(res_list, save_crossval,
                              key_prefix, key_suffix) {
  out <- list()
  for (k in seq_along(res_list)) {
    key <- paste0(key_prefix, k, key_suffix)
    out[[key]] <- build_fitted_entry(res_list[[k]],
                                     save_crossval)
  }#FOR
  out
}#BUILD_FITTED_FLAT

# Input validation checks for DDML estimators.
validate_inputs <- function(y = NULL, D = NULL, X = NULL, Z = NULL,
                            learners = NULL,
                            sample_folds = NULL, cv_folds = NULL,
                            ensemble_type = NULL, trim = NULL,
                            weights = NULL,
                            cluster_variable = NULL,
                            require_binary_D = FALSE) {
  nobs <- NROW(y)
  if (!is.null(y) && (!is.numeric(y) || anyNA(y) || nobs == 0L)) {
    stop("y must be numeric with no NAs.", call. = FALSE)
  }#IF
  if (!is.null(D) && !is.null(y)) {
    if (NROW(D) != nobs || anyNA(D)) {
      stop("Length/number of rows of D must match NROW(y) with no NAs.",
           call. = FALSE)
    }#IF
    if (require_binary_D &&
        (!all(D %in% c(0, 1)) || length(unique(D)) < 2L)) {
      stop("D must be binary with both 0 and 1 observed.", call. = FALSE)
    }#IF
  }#IF
  if (!is.null(X) && !is.null(y) && NROW(X) != nobs) {
    stop("Number of rows of X must match NROW(y).", call. = FALSE)
  }#IF
  if (!is.null(Z) && !is.null(y) && NROW(Z) != nobs) {
    stop("Number of rows of Z must match NROW(y).", call. = FALSE)
  }#IF
  if (!is.null(learners) && !is.list(learners)) {
    stop("learners must be a list.", call. = FALSE)
  }#IF
  if (!is.null(ensemble_type)) {
    allowed_types <- c("nnls", "nnls1", "singlebest", "ols", "average")
    if (!is.character(ensemble_type) || !all(ensemble_type %in% allowed_types)) {
      stop("ensemble_type must be one or more of: ",
           "nnls, nnls1, singlebest, ols, average.", call. = FALSE)
    }#IF
  }#IF
  if (!is.null(trim) && (trim <= 0 || trim >= 0.5)) {
    stop("trim must be strictly between 0 and 0.5.", call. = FALSE)
  }#IF
  if (!is.null(weights) && !is.null(y) &&
      (!is.numeric(weights) || anyNA(weights) || length(weights) != nobs)) {
    stop("weights must be a numeric vector of length NROW(y) with no NAs.",
         call. = FALSE)
  }#IF
  if (!is.null(cluster_variable) && anyNA(cluster_variable)) {
    stop("cluster_variable must not contain NAs.", call. = FALSE)
  }#IF
}#VALIDATE_INPUTS

validate_custom_weights <- function(custom_weights, learners) {
  if (is.null(custom_weights)) return(invisible(NULL))
  n_learners <- if (is_single_learner(learners)) 1L else length(learners)
  if (NROW(custom_weights) != n_learners) {
    stop("Number of rows in custom_ensemble_weights must match ",
         "the number of base learners.", call. = FALSE)
  }#IF
}#VALIDATE_CUSTOM_WEIGHTS

# Print a 3D coefficient array for summary.ral and summary.ddml.
print_coef_tables <- function(coefficients, fit_label = "Fit", digits = 3) {
  nfit <- dim(coefficients)[3]
  for (j in seq_len(nfit)) {
    if (nfit > 1) {
      cat(fit_label, ": ", dimnames(coefficients)[[3]][j], "\n", sep = "")
    }#IF
    tbl <- coefficients[, , j]
    if (!is.matrix(tbl)) {
      tbl <- matrix(tbl, nrow = 1, dimnames = list(
        dimnames(coefficients)[[1]],
        dimnames(coefficients)[[2]]))
    }#IF
    stats::printCoefmat(tbl, digits = digits, has.Pvalue = TRUE,
                        signif.stars = TRUE)
    if (j < nfit) cat("\n")
  }#FOR
}#PRINT_COEF_TABLES

# Row-subset a vector or matrix outcome y.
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

# Fit a constant M-estimator on y_tr and evaluate per-obs loss on y_te.
fit_eval_null <- function(y_tr, y_te, d, loss) {
  if (identical(loss$name, "mse")) {
    c_hat <- colMeans(as.matrix(y_tr))
    pred_te <- matrix(c_hat, nrow = NROW(y_te), ncol = d, byrow = TRUE)
    return(rowSums((as.matrix(y_te) - pred_te)^2))
  }#IF

  lo <- loss$domain[1]
  hi <- loss$domain[2]
  bounded <- is.finite(lo) || is.finite(hi)
  eps_b <- if (is.finite(lo) && is.finite(hi)) {
    min(1e-8, 0.01 * (hi - lo))
  } else {
    1e-8
  }#IFELSE
  c0 <- if (is.finite(lo) && is.finite(hi)) {
    rep(0.5 * (lo + hi), d)
  } else if (is.finite(lo)) {
    rep(lo + 1, d)
  } else if (is.finite(hi)) {
    rep(hi - 1, d)
  } else {
    numeric(d)
  }#IFELSE

  n_tr <- NROW(y_tr)
  fn <- function(c_vec) {
    pred <- matrix(c_vec, nrow = n_tr, ncol = d, byrow = TRUE)
    mean(loss$fun(y_tr, pred))
  }#FN
  gr <- if (!is.null(loss$grad)) {
    function(c_vec) {
      pred <- matrix(c_vec, nrow = n_tr, ncol = d, byrow = TRUE)
      colMeans(as.matrix(loss$grad(y_tr, pred)))
    }#GR
  }#IF

  c_hat <- tryCatch({
    opt <- if (bounded) {
      stats::optim(
        c0, fn, gr, method = "L-BFGS-B",
        lower = rep(if (is.finite(lo)) lo + eps_b else -Inf, d),
        upper = rep(if (is.finite(hi)) hi - eps_b else Inf, d))
    } else {
      stats::optim(c0, fn, gr, method = "BFGS")
    }#IFELSE
    opt$par
  }, error = function(e) c0)#TRYCATCH

  pred_te <- matrix(c_hat, nrow = NROW(y_te), ncol = d, byrow = TRUE)
  as.numeric(loss$fun(y_te, pred_te))
}#FIT_EVAL_NULL

# Out-of-sample generalized R-squared relative to cross-fitted constant model.
compute_r2 <- function(mspe, min_loss, y, subsamples, d, loss) {
  na_vec <- stats::setNames(rep(NA_real_, length(mspe)), names(mspe))
  if (!is.finite(min_loss) || min_loss < -1e-12) return(na_vec)

  null_loss <- if (!is.null(subsamples) && length(subsamples) >= 2L) {
    unlist(lapply(subsamples, function(idx) {
      fit_eval_null(subset_y(y, -idx), subset_y(y, idx), d, loss)
    }))#LAPPLY
  } else {
    fit_eval_null(y, y, d, loss)
  }#IFELSE

  denom <- mean(null_loss)
  if (!all(is.finite(null_loss)) || min(null_loss) < -1e-12 || denom <= 0) {
    return(na_vec)
  }#IF
  1 - mspe / denom
}#COMPUTE_R2

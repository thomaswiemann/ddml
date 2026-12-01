# Tests for stack_loss and generalized ensemble_weights ========================

test_that("stack_loss constructs S3 object", {
  loss <- stack_loss_mse()
  expect_s3_class(loss, "stack_loss")
  expect_equal(loss$name, "mse")
  expect_equal(loss$domain, c(-Inf, Inf))
})#TEST_THAT

test_that("smooth convex MSE solver matches closed-form MSE weights", {
  set.seed(101)
  n <- 150
  X <- cbind(1, matrix(rnorm(n * 8), n, 8))
  y <- as.numeric(X[, 1:4] %*% c(1, -0.5, 0.8, 0.3) + rnorm(n))
  oof <- cbind(
    X[, 1:3] %*% qr.solve(X[, 1:3], y),
    X[, 1:6] %*% qr.solve(X[, 1:6], y),
    mean(y) + rnorm(n, sd = 0.2)
  )

  # Closed-form path (name == "mse")
  w_closed <- ensemble_weights(
    y, type = c("average", "singlebest", "nnls1", "nnls", "ols"),
    cv_results = list(cv_fitted = oof),
    loss = stack_loss_mse())$weights

  # General smooth convex path (same loss function with non-"mse" name)
  mse_smooth <- stack_loss(
    fun = stack_loss_mse()$fun,
    grad = stack_loss_mse()$grad,
    name = "mse_smooth")
  w_smooth <- ensemble_weights(
    y, type = c("average", "singlebest", "nnls1", "nnls", "ols"),
    cv_results = list(cv_fitted = oof),
    loss = mse_smooth)$weights

  expect_equal(w_smooth[, "average"], w_closed[, "average"])
  expect_equal(w_smooth[, "singlebest"], w_closed[, "singlebest"])
  expect_equal(w_smooth[, "nnls1"], w_closed[, "nnls1"], tolerance = 1e-5)
  expect_equal(w_smooth[, "nnls"], w_closed[, "nnls"], tolerance = 1e-4)
  expect_equal(w_smooth[, "ols"], w_closed[, "ols"], tolerance = 1e-5)

  # Numerical gradient fallback (grad = NULL) matches analytical gradient
  mse_numgrad <- stack_loss(
    fun = stack_loss_mse()$fun,
    grad = NULL,
    name = "mse_numgrad")
  w_num <- ensemble_weights(
    y, type = c("nnls1", "nnls", "ols"),
    cv_results = list(cv_fitted = oof),
    loss = mse_numgrad)$weights
  expect_equal(w_num, w_smooth[, c("nnls1", "nnls", "ols")], tolerance = 1e-4)
})#TEST_THAT

test_that("bounded-domain custom loss enforces convex combinations and KKT", {
  set.seed(202)
  n <- 200
  p_true <- plogis(rnorm(n))
  y <- rbinom(n, 1, p_true)
  oof <- cbind(
    pmin(pmax(p_true + rnorm(n, sd = 0.08), 0.02), 0.98),
    rep(mean(y), n),
    runif(n, 0.1, 0.9)
  )

  eps <- 1e-12
  ll_fun <- function(y, pred) {
    p <- pmin(pmax(pred[, 1], eps), 1 - eps)
    -(y * log(p) + (1 - y) * log(1 - p))
  }#LL_FUN
  ll_grad <- function(y, pred) {
    p <- pmin(pmax(pred[, 1], eps), 1 - eps)
    matrix((p - y) / (p * (1 - p)), ncol = 1)
  }#LL_GRAD
  logloss <- stack_loss(fun = ll_fun, grad = ll_grad,
                        domain = c(0, 1), name = "logloss")

  w <- ensemble_weights(
    y, type = c("average", "singlebest", "nnls1"),
    cv_results = list(cv_fitted = oof),
    loss = logloss)$weights

  w_s <- w[, "nnls1"]
  expect_true(all(w_s >= -1e-12))
  expect_equal(sum(w_s), 1, tolerance = 1e-10)

  # KKT stationarity on the simplex: <grad, e_j - w*> >= 0 for all j
  p_star <- oof %*% w_s
  g_star <- as.numeric(crossprod(oof, as.vector(logloss$grad(y, p_star)))) / n
  kkt_gap <- min(g_star - sum(w_s * g_star))
  expect_gt(kkt_gap, -1e-6)

  expect_error(
    ensemble_weights(y, type = "ols", cv_results = list(cv_fitted = oof),
                     loss = logloss),
    "unbounded loss domain")
  expect_error(
    ensemble_weights(y, type = "nnls", cv_results = list(cv_fitted = oof),
                     loss = logloss),
    "unbounded loss domain")
})#TEST_THAT

test_that("3D multi-parameter M-estimation loss works with matrix y", {
  set.seed(303)
  n <- 250
  # 3-choice multinomial logit with 2 alternative-specific covariates (d = 2)
  D <- matrix(rnorm(n * 4), n, 4) # [d_{1,1}, d_{1,2}, d_{2,1}, d_{2,2}]
  theta0 <- c(1.0, -0.8)
  u1 <- D[, 1:2] %*% theta0
  u2 <- D[, 3:4] %*% theta0
  denom <- 1 + exp(u1) + exp(u2)
  probs <- cbind(exp(u1) / denom, exp(u2) / denom, 1 / denom)
  y_choice <- apply(probs, 1, function(pr) sample.int(3, 1, prob = pr))
  y_data <- cbind(y_choice, D)

  mnl_fun <- function(y_mat, theta_mat) {
    yc <- y_mat[, 1]
    v1 <- rowSums(y_mat[, 2:3, drop = FALSE] * theta_mat)
    v2 <- rowSums(y_mat[, 4:5, drop = FALSE] * theta_mat)
    m <- pmax(0, v1, v2)
    lse <- m + log(exp(-m) + exp(v1 - m) + exp(v2 - m))
    v_chosen <- ifelse(yc == 1, v1, ifelse(yc == 2, v2, 0))
    lse - v_chosen
  }#MNL_FUN
  mnl_grad <- function(y_mat, theta_mat) {
    yc <- y_mat[, 1]
    d1 <- y_mat[, 2:3, drop = FALSE]
    d2 <- y_mat[, 4:5, drop = FALSE]
    v1 <- rowSums(d1 * theta_mat)
    v2 <- rowSums(d2 * theta_mat)
    m <- pmax(0, v1, v2)
    s1 <- exp(v1 - m)
    s2 <- exp(v2 - m)
    tot <- exp(-m) + s1 + s2
    p1 <- s1 / tot
    p2 <- s2 / tot
    (p1 - (yc == 1)) * d1 + (p2 - (yc == 2)) * d2
  }#MNL_GRAD
  mnl_loss <- stack_loss(fun = mnl_fun, grad = mnl_grad, name = "mnl_nll")

  # Learner 1: near truth; Learner 2: zero; Learner 3: wrong sign
  oof_3d <- array(0, dim = c(n, 2, 3))
  oof_3d[, , 1] <- matrix(theta0, n, 2, byrow = TRUE) +
    matrix(rnorm(n * 2, sd = 0.1), n, 2)
  oof_3d[, , 2] <- 0
  oof_3d[, , 3] <- matrix(-theta0, n, 2, byrow = TRUE)

  ew <- ensemble_weights(
    y_data,
    type = c("average", "singlebest", "nnls1", "nnls", "ols"),
    cv_results = list(cv_fitted = oof_3d),
    loss = mnl_loss)

  expect_equal(dim(ew$weights), c(3, 5))
  expect_equal(ew$weights[, "singlebest"], c(1, 0, 0))
  expect_gt(ew$weights[1, "nnls1"], 0.85)
  expect_equal(sum(ew$weights[, "nnls1"]), 1, tolerance = 1e-10)
  expect_true(all(ew$weights[, "nnls"] >= 0))

  # KKT check for unconstrained "ols" (gradient ~ 0 up to 1e-10 ridge)
  w_ols <- ew$weights[, "ols"]
  theta_ols <- weight_predictions(oof_3d, w_ols)
  G_ols <- mnl_loss$grad(y_data, theta_ols[, , 1])
  grad_w <- as.numeric(crossprod(matrix(oof_3d, n * 2, 3), as.vector(G_ols))) / n
  expect_lt(max(abs(grad_w)), 1e-5)
})#TEST_THAT

test_that("crossval and ensemble support custom stack_loss end-to-end", {
  set.seed(404)
  n <- 120
  X <- matrix(rnorm(n * 4), n, 4)
  y <- rbinom(n, 1, plogis(X[, 1] - 0.7 * X[, 2]))
  learners <- list(
    list(what = mdl_glm, args = list(family = binomial())),
    list(what = ols)
  )
  brier_custom <- stack_loss(
    fun = function(y, pred) (y - pred[, 1])^2,
    grad = function(y, pred) -2 * matrix(y - pred[, 1], ncol = 1),
    name = "brier")

  ens <- ensemble(y, X, type = c("nnls1", "singlebest"),
                  learners = learners, cv_folds = 3,
                  silent = TRUE, loss = brier_custom)
  expect_equal(dim(ens$weights), c(2, 2))
  expect_equal(sum(ens$weights[, "nnls1"]), 1, tolerance = 1e-8)
  expect_equal(dim(ens$cv_results$cv_fitted), c(n, 2))
  expect_equal(dim(ens$cv_results$cv_loss), c(n, 2))
  expect_true(all(is.finite(ens$cv_results$r2)))

  # Intercept-only learner achieves exact 0 OOS R2; unanchored loss gets NA
  subs <- suppressWarnings(
    get_sample_splits(seq_len(n), sample_folds = 3)$subsamples)
  cp_const <- crosspred(y, matrix(1, n, 1),
                        learners = list(what = ols, args = list(const = FALSE)),
                        subsamples = subs, silent = TRUE)
  expect_equal(as.numeric(cp_const$r2), 0, tolerance = 1e-12)

  riesz_loss <- stack_loss(
    fun = function(y, pred) pred[, 1]^2 - 2 * y * pred[, 1],
    grad = function(y, pred) 2 * matrix(pred[, 1] - y, ncol = 1),
    name = "riesz")
  cp_riesz <- crosspred(y, X, learners = learners,
                        subsamples = subs, cv_folds = 3,
                        ensemble_type = "nnls1",
                        silent = TRUE, loss = riesz_loss)
  expect_true(all(is.na(cp_riesz$r2)))
})#TEST_THAT

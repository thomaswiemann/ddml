# Tests for stack_predictions and get_pair_splits ==============================

test_that("stack_predictions handles 3D fold-wise and short-stacking arrays", {
  set.seed(505)
  n <- 180
  K <- 3
  splits <- get_sample_splits(seq_len(n), sample_folds = K)
  subs <- splits$subsamples

  # 3-choice MNL nuisance parameter (d = 2, J = 3 learners)
  D <- matrix(rnorm(n * 4), n, 4)
  theta0 <- c(0.9, -0.6)
  u1 <- D[, 1:2] %*% theta0
  u2 <- D[, 3:4] %*% theta0
  denom <- 1 + exp(u1) + exp(u2)
  probs <- cbind(exp(u1) / denom, exp(u2) / denom, 1 / denom)
  yc <- apply(probs, 1, function(pr) sample.int(3, 1, prob = pr))
  y_data <- cbind(yc, D)

  mnl_fun <- function(ym, tm) {
    y1 <- ym[, 1]
    v1 <- rowSums(ym[, 2:3, drop = FALSE] * tm)
    v2 <- rowSums(ym[, 4:5, drop = FALSE] * tm)
    m <- pmax(0, v1, v2)
    lse <- m + log(exp(-m) + exp(v1 - m) + exp(v2 - m))
    lse - ifelse(y1 == 1, v1, ifelse(y1 == 2, v2, 0))
  }#MNL_FUN
  mnl_grad <- function(ym, tm) {
    y1 <- ym[, 1]
    d1 <- ym[, 2:3, drop = FALSE]
    d2 <- ym[, 4:5, drop = FALSE]
    v1 <- rowSums(d1 * tm)
    v2 <- rowSums(d2 * tm)
    m <- pmax(0, v1, v2)
    s1 <- exp(v1 - m)
    s2 <- exp(v2 - m)
    tot <- exp(-m) + s1 + s2
    (s1 / tot - (y1 == 1)) * d1 + (s2 / tot - (y1 == 2)) * d2
  }#MNL_GRAD
  mnl_r2 <- function(ym) {
    tab <- tabulate(ym[, 1], nbins = 3) / nrow(ym)
    -sum(tab[tab > 0] * log(tab[tab > 0]))
  }#MNL_R2
  mnl_loss <- stack_loss(fun = mnl_fun, grad = mnl_grad,
                         r2_denom = mnl_r2, name = "mnl_nll")

  cf_3d <- array(0, dim = c(n, 2, 3))
  cf_3d[, , 1] <- matrix(theta0, n, 2, byrow = TRUE) +
    matrix(rnorm(n * 2, sd = 0.08), n, 2)
  cf_3d[, , 2] <- 0
  cf_3d[, , 3] <- matrix(-0.5 * theta0, n, 2, byrow = TRUE)

  cv_3d <- lapply(seq_len(K), function(k) {
    tr <- setdiff(seq_len(n), subs[[k]])
    cf_3d[tr, , , drop = FALSE]
  })#LAPPLY

  aux_3d <- lapply(seq_len(K), function(k) {
    cf_3d[1:10, , , drop = FALSE]
  })#LAPPLY

  # Fold-wise stacking on 3D array
  res_fw <- stack_predictions(
    y = y_data,
    cf_fitted_bylearner = cf_3d,
    ensemble_type = c("nnls1", "singlebest", "average"),
    loss = mnl_loss,
    shortstack = FALSE,
    subsamples = subs,
    cv_fitted_byfold = cv_3d,
    auxiliary_bylearner = aux_3d)

  expect_equal(dim(res_fw$cf_fitted), c(n, 2, 3))
  expect_equal(dim(res_fw$weights), c(3, 3, K))
  expect_equal(dim(res_fw$cf_loss_bylearner), c(n, 3))
  expect_null(res_fw$cf_resid_bylearner)
  expect_equal(length(res_fw$mspe), 6)
  expect_equal(length(res_fw$r2), 6)
  expect_true(all(is.finite(res_fw$r2)))
  expect_equal(dim(res_fw$auxiliary_fitted[[1]]), c(10, 2, 3))

  # Short-stacking on 3D array
  res_ss <- stack_predictions(
    y = y_data,
    cf_fitted_bylearner = cf_3d,
    ensemble_type = c("nnls1", "singlebest"),
    loss = mnl_loss,
    shortstack = TRUE,
    subsamples = subs)

  expect_equal(dim(res_ss$cf_fitted), c(n, 2, 2))
  expect_equal(dim(res_ss$weights), c(3, 2))
  expect_gt(res_ss$weights[1, "nnls1"], 0.85)
})#TEST_THAT

test_that("crosspred and shortstacking accept custom stack_loss", {
  set.seed(606)
  n <- 120
  X <- matrix(rnorm(n * 4), n, 4)
  p_true <- plogis(X[, 1] - 0.8 * X[, 2])
  y <- rbinom(n, 1, p_true)

  learners <- list(
    list(what = mdl_glm, args = list(family = binomial())),
    list(what = mdl_glm, args = list(family = binomial()), assign_X = 1:2)
  )
  eps <- 1e-10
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

  cp <- crosspred(y, X, learners = learners,
                  sample_folds = 3, cv_folds = 3,
                  ensemble_type = c("nnls1", "singlebest", "average"),
                  silent = TRUE, loss = logloss)
  expect_equal(dim(cp$cf_fitted), c(n, 3))
  expect_equal(dim(cp$cf_loss_bylearner), c(n, 2))
  expect_true(all(cp$cf_fitted > 0 & cp$cf_fitted < 1))

  ss <- shortstacking(y, X, learners = learners,
                      sample_folds = 3,
                      ensemble_type = c("nnls1", "singlebest"),
                      silent = TRUE, loss = logloss)
  expect_equal(dim(ss$cf_fitted), c(n, 2))
  expect_equal(dim(ss$weights), c(2, 2))
})#TEST_THAT

test_that("get_pair_splits partitions training folds and enables half-fit reuse", {
  set.seed(707)
  n <- 120
  K <- 4
  X <- cbind(1, matrix(rnorm(n * 5), n, 5))
  y <- as.numeric(X[, 1:3] %*% c(1, 0.7, -0.5) + rnorm(n))
  learners <- list(
    list(what = ols, assign_X = 1:3),
    list(what = ols, assign_X = 1:6)
  )

  splits <- get_sample_splits(seq_len(n), sample_folds = K)
  subs <- splits$subsamples
  ps <- get_pair_splits(subs)

  expect_equal(length(ps$cv_subsamples), K)
  expect_equal(length(ps$pairs), K * (K - 1) / 2)

  # Every inner fold list partitions 1:|train_k|
  for (k in seq_len(K)) {
    n_tr <- n - length(subs[[k]])
    expect_equal(length(ps$cv_subsamples[[k]]), K - 1)
    expect_equal(sort(unlist(ps$cv_subsamples[[k]])), seq_len(n_tr))
  }#FOR

  # Fit each unordered pair once and compare to crosspred with cv_subsamples
  cv_fitted_byfold <- lapply(seq_len(K), function(k) {
    matrix(0, nrow = n - length(subs[[k]]), ncol = 2)
  })#LAPPLY
  cf_fitted_bylearner <- matrix(0, nrow = n, ncol = 2)
  for (k in seq_len(K)) {
    tr <- setdiff(seq_len(n), subs[[k]])
    f1 <- ols(y[tr], X[tr, 1:3], const = TRUE)
    f2 <- ols(y[tr], X[tr, 1:6], const = TRUE)
    cf_fitted_bylearner[subs[[k]], 1] <- predict(f1, X[subs[[k]], 1:3])
    cf_fitted_bylearner[subs[[k]], 2] <- predict(f2, X[subs[[k]], 1:6])
  }#FOR
  for (pr in ps$pairs) {
    f1 <- ols(y[pr$train_idx], X[pr$train_idx, 1:3], const = TRUE)
    f2 <- ols(y[pr$train_idx], X[pr$train_idx, 1:6], const = TRUE)
    cv_fitted_byfold[[pr$k1]][pr$pos_k2_in_train_k1, 1] <-
      predict(f1, X[pr$test_k2, 1:3])
    cv_fitted_byfold[[pr$k1]][pr$pos_k2_in_train_k1, 2] <-
      predict(f2, X[pr$test_k2, 1:6])
    cv_fitted_byfold[[pr$k2]][pr$pos_k1_in_train_k2, 1] <-
      predict(f1, X[pr$test_k1, 1:3])
    cv_fitted_byfold[[pr$k2]][pr$pos_k1_in_train_k2, 2] <-
      predict(f2, X[pr$test_k1, 1:6])
  }#FOR

  res_pair <- stack_predictions(
    y = y,
    cf_fitted_bylearner = cf_fitted_bylearner,
    ensemble_type = c("nnls1", "nnls", "ols", "singlebest", "average"),
    subsamples = subs,
    cv_fitted_byfold = cv_fitted_byfold)

  res_cp <- crosspred(
    y, X, learners = learners,
    sample_folds = K,
    ensemble_type = c("nnls1", "nnls", "ols", "singlebest", "average"),
    subsamples = subs,
    cv_subsamples = ps$cv_subsamples,
    silent = TRUE)

  expect_equal(res_pair$weights, res_cp$weights, tolerance = 1e-10)
  expect_equal(res_pair$cf_fitted, res_cp$cf_fitted, tolerance = 1e-10)

  expect_error(get_pair_splits(list(1:50, 51:100)), "at least 3")
})#TEST_THAT

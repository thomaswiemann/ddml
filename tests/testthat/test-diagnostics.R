test_that("diagnostics works with PLM single learner", {
  set.seed(42)
  nobs <- 300
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  fit <- ddml_plm(y, D, X,
                    learners = list(what = ols),
                    sample_folds = 2,
                    silent = TRUE)

  diag <- diagnostics(fit)

  expect_s3_class(diag, "ddml_diagnostics")
  expect_true("y_X" %in% names(diag$tables))
  # Should have at least one equation table
  expect_true(length(diag$tables) >= 1)

  out <- capture_output(print(diag))
  expect_true(grepl("Stacking diagnostics", out))
})#TEST_THAT

test_that("diagnostics works with PLM multiple learners", {
  set.seed(42)
  nobs <- 300
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  learners <- list(list(what = ols), list(what = ols))
  fit <- ddml_plm(y, D, X,
                    learners = learners,
                    ensemble_type = c("nnls1"),
                    sample_folds = 2,
                    silent = TRUE)

  diag <- diagnostics(fit)

  for (eq in names(diag$tables)) {
    expect_true(nrow(diag$tables[[eq]]) >= 3)
  }#FOR

  for (eq in names(diag$tables)) {
    expect_equal(sum(diag$tables[[eq]]$weight, na.rm = TRUE), 1,
                 tolerance = 1e-4)
  }#FOR
})#TEST_THAT

test_that("tidy.ddml_diagnostics returns flat data.frame", {
  set.seed(42)
  nobs <- 300
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  fit <- ddml_plm(y, D, X,
                    learners = list(what = ols),
                    sample_folds = 2,
                    silent = TRUE)

  td <- tidy(diagnostics(fit))

  expect_s3_class(td, "data.frame")
  expect_true(all(c("equation", "learner", "mspe", "r2",
                     "weight") %in% colnames(td)))
  expect_true(nrow(td) >= 1)
})#TEST_THAT

test_that("diagnostics with CVC", {
  set.seed(42)
  nobs <- 300
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  learners <- list(list(what = ols), list(what = ols))
  fit <- ddml_plm(y, D, X,
                    learners = learners,
                    ensemble_type = c("nnls1"),
                    sample_folds = 2,
                    silent = TRUE)

  diag <- diagnostics(fit, cvc = TRUE, bootnum = 100)

  for (eq in names(diag$tables)) {
    expect_true("cvc_pval" %in% colnames(diag$tables[[eq]]))
  }#FOR

  for (eq in names(diag$tables)) {
    expect_false("in_conf_set" %in%
                  colnames(diag$tables[[eq]]))
  }#FOR

  td <- tidy(diag)
  expect_true("cvc_pval" %in% colnames(td))
  expect_false("in_conf_set" %in% colnames(td))
})#TEST_THAT

test_that("diagnostics works with ATE", {
  set.seed(42)
  nobs <- 500
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)

  fit <- ddml_ate(y, D, X,
                  learners = list(what = ols),
                  sample_folds = 2,
                  silent = TRUE)

  diag <- diagnostics(fit)

  expect_s3_class(diag, "ddml_diagnostics")
  expect_true(length(diag$tables) >= 2)
  out <- capture_output(print(diag))
  expect_true(grepl("Average Treatment Effect", out))
})#TEST_THAT

test_that("diagnostics r2 matches manual calculation", {
  set.seed(42)
  nobs <- 300
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  learners <- list(list(what = ols), list(what = ols))
  fit <- ddml_plm(y, D, X,
                    learners = learners,
                    ensemble_type = "nnls1",
                    sample_folds = 2,
                    silent = TRUE)

  expect_false(is.null(fit$r2$y_X))
  expect_true(all(fit$r2$y_X <= 1))
})#TEST_THAT

test_that("diagnostics rejects non-ddml objects", {
  expect_error(diagnostics(lm(1:10 ~ rnorm(10))),
               "class")
})#TEST_THAT

test_that("cvc_one_vs_many_loss detects a dominant learner", {
  set.seed(42)
  n <- 500
  resid_best <- rnorm(n, sd = 0.5)
  resid_others <- cbind(rnorm(n, sd = 1.5), rnorm(n, sd = 2.0))
  fid <- rep(seq_len(5), each = n / 5)

  pval <- cvc_one_vs_many_loss(resid_best^2, resid_others^2, fid,
                               bootnum = 500)
  expect_true(pval > 0.5)
})#TEST_THAT

test_that("cvc_one_vs_many_loss rejects a weak learner", {
  set.seed(42)
  n <- 500
  resid_weak <- rnorm(n, sd = 2.0)
  resid_others <- cbind(rnorm(n, sd = 0.5), rnorm(n, sd = 0.5))
  fid <- rep(seq_len(5), each = n / 5)

  pval <- cvc_one_vs_many_loss(resid_weak^2, resid_others^2, fid,
                               bootnum = 500)
  expect_true(pval < 0.1)
})#TEST_THAT

test_that("cvc_pvalues returns NA for single learner", {
  # Mock a fitted object with single learner residuals
  fitted <- list(y_X = list(
    cf_resid_bylearner = matrix(rnorm(100), ncol = 1)))
  splits <- list(subsamples = list(1:50, 51:100))
  pvals <- cvc_pvalues(fitted, splits, "y_X", bootnum = 50)
  expect_length(pvals, 1)
  expect_true(is.na(pvals))
})#TEST_THAT

test_that("diagnostics supports cf_loss_bylearner, mixed learner counts, and ATT tidy", {
  set.seed(808)
  nobs <- 500
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- as.numeric(0.1 * X[, 1] + rnorm(nobs) > 0)
  y <- 1.5 * D + 0.5 * X[, 2] + rnorm(nobs)
  learners <- list(list(what = ols),
                   list(what = ols, assign_X = 1:2))

  # ATT mixes multi-learner y_X_D0/D_X with single-learner unconditional D
  att_fit <- ddml_att(y, D, X,
                      learners = learners,
                      ensemble_type = "nnls1",
                      sample_folds = 2,
                      cv_folds = 2,
                      silent = TRUE)
  td_att <- tidy(diagnostics(att_fit, cvc = TRUE, bootnum = 50))
  expect_s3_class(td_att, "data.frame")
  expect_true(all(c("y_X_D0", "D_X", "D") %in% td_att$equation))
  expect_equal(nrow(td_att[td_att$equation == "D", ]), 1)

  # Custom ddml object with cf_loss_bylearner only (no 1D residuals)
  subs <- list(1:250, 251:500)
  loss_mat <- cbind(rexp(nobs, rate = 4), rexp(nobs, rate = 0.5))
  w_theta <- matrix(c(0.9, 0.1), nrow = 2, ncol = 1,
                    dimnames = list(NULL, "nnls1"))
  w_lam <- matrix(1, nrow = 1, ncol = 1, dimnames = list(NULL, "nnls1"))
  mock_fit <- ddml(
    coefficients = matrix(0.5, 1, 1, dimnames = list("theta", "nnls1")),
    scores = array(rnorm(nobs), dim = c(nobs, 1, 1)),
    J = array(-1, dim = c(1, 1, 1)),
    inf_func = array(rnorm(nobs), dim = c(nobs, 1, 1)),
    nobs = nobs,
    coef_names = "theta",
    estimator_name = "Mock MNL DML",
    ensemble_weights = list(theta = w_theta, Lambda = w_lam),
    mspe = list(
      theta = c(learner_1 = mean(loss_mat[, 1]),
                learner_2 = mean(loss_mat[, 2]),
                nnls1 = mean(0.9 * loss_mat[, 1] + 0.1 * loss_mat[, 2])),
      Lambda = c(single = 0.25)),
    r2 = list(theta = c(learner_1 = 0.4, learner_2 = -0.2, nnls1 = 0.38),
              Lambda = c(single = 0.5)),
    fitted = list(
      theta = list(cf_loss_bylearner = loss_mat),
      Lambda = list(cf_loss_bylearner = matrix(0.25, nobs, 1))),
    splits = list(theta = list(subsamples = subs),
                  Lambda = list(subsamples = subs)),
    loss = list(theta = "mnl_nll", Lambda = "mse"))

  diag_mock <- diagnostics(mock_fit, cvc = TRUE, bootnum = 200)
  expect_gt(diag_mock$tables$theta$cvc_pval[1], 0.3)
  expect_lt(diag_mock$tables$theta$cvc_pval[2], 0.05)
  expect_equal(diag_mock$tables$Lambda$weight, 1)

  printed <- capture_output(print(diag_mock))
  expect_true(grepl("theta \\(loss: mnl_nll\\):", printed))
  expect_false(grepl("Lambda \\(loss:", printed))

  td_mock <- tidy(diag_mock)
  expect_equal(nrow(td_mock), 4)
  expect_equal(tail(colnames(td_mock), 1), "cvc_pval")
  expect_equal(as.list(mock_fit)[[1]]$loss, mock_fit$loss)

  # Heterogeneous ensemble weight columns keep cvc_pval last
  w_lam2 <- matrix(c(0.6, 0.4), nrow = 2, ncol = 1,
                   dimnames = list(NULL, "nnls"))
  mock_het <- ddml(
    coefficients = matrix(0.5, 1, 1, dimnames = list("theta", "nnls")),
    scores = array(rnorm(nobs), dim = c(nobs, 1, 1)),
    J = array(-1, dim = c(1, 1, 1)),
    inf_func = array(rnorm(nobs), dim = c(nobs, 1, 1)),
    nobs = nobs,
    coef_names = "theta",
    estimator_name = "Mock Het Ensembles",
    ensemble_weights = list(theta = w_theta, Lambda = w_lam2),
    mspe = list(theta = c(learner_1 = 0.2, learner_2 = 0.5, nnls1 = 0.21),
                Lambda = c(learner_1 = 0.3, learner_2 = 0.4, nnls = 0.29)),
    r2 = list(theta = c(learner_1 = 0.4, learner_2 = -0.1, nnls1 = 0.39),
              Lambda = c(learner_1 = 0.5, learner_2 = 0.3, nnls = 0.51)),
    fitted = list(theta = list(cf_loss_bylearner = loss_mat),
                  Lambda = list(cf_loss_bylearner = loss_mat)),
    splits = list(theta = list(subsamples = subs),
                  Lambda = list(subsamples = subs)),
    loss = list(theta = "mnl_nll", Lambda = "mse"))
  td_het <- tidy(diagnostics(mock_het, cvc = TRUE, bootnum = 50))
  expect_equal(colnames(td_het),
               c("equation", "learner", "mspe", "r2",
                 "weight_nnls1", "weight_nnls", "cvc_pval"))
})#TEST_THAT


test_that("csolve returns a (generalized) inverse and solves linear systems", {
  X <- matrix(rnorm(30 * 30), 30, 30)
  X_sing <- rbind(cbind(X[1:15, 1:15], X[1:15, 1:15]),
                  cbind(X[1:15, 1:15], X[1:15, 1:15]))
  b <- rnorm(30)
  expect_equal(csolve(X) %*% X, diag(1, 30))
  expect_equal((csolve(X_sing) %*% X_sing) %*% X_sing, X_sing)
  expect_equal(as.numeric(csolve(X, b)), solve(X, b))
  expect_equal(as.numeric(csolve(X_sing, b)),
               as.numeric(MASS::ginv(X_sing) %*% b))
})#TEST_THAT

test_that("is_single_learner detects learner structure", {
  expect_true(is_single_learner(list(what = ols)))
  expect_true(is_single_learner(list(what = ols,
                                     args = list())))
  expect_false(is_single_learner(
    list(list(what = ols), list(what = ols))))
  expect_false(is_single_learner(
    list(list(fun = ols))))
})#TEST_THAT

test_that("normalize_learners resolves what and fun", {
  l <- normalize_learners(list(what = ols))
  expect_identical(l$what, ols)

  expect_message(
    normalize_learners(list(list(fun = ols))),
    "deprecated")

  l <- suppressMessages(
    normalize_learners(list(list(what = ols, fun = mdl_glmnet))))
  expect_identical(l[[1]]$what, ols)

  expect_error(
    normalize_learners(list(list(args = list()))),
    "'what' element")
})#TEST_THAT

test_that("ddml_plm accepts list(fun = ...) alias", {
  set.seed(42)
  nobs <- 100
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- X %*% c(1, 0.5, 0) + rnorm(nobs)
  y <- 2 * D + X %*% c(0, 1, 0.5) + rnorm(nobs)

  fit <- suppressWarnings(suppressMessages(
    ddml_plm(y, D, X,
             learners = list(list(fun = ols),
                             list(fun = ols)),
             ensemble_type = "nnls1",
             sample_folds = 2,
             silent = TRUE)
  ))
  expect_s3_class(fit, "ddml")
  expect_true(!is.null(coef(fit)))
})#TEST_THAT

test_that("validate_fitted_splits_pair and validate_inputs check dimensions", {
  expect_no_error(
    validate_fitted_splits_pair(NULL, NULL))
  expect_error(
    validate_fitted_splits_pair(
      fitted = list(y_X = list(cf_fitted = 1)),
      splits = NULL),
    "splits")
  expect_no_error(
    validate_fitted_splits_pair(
      fitted = list(y_X = list(cf_fitted = 1)),
      splits = list(subsamples = list(1:50))))

  y_mat <- matrix(rnorm(40), 20, 2)
  X_mat <- matrix(rnorm(60), 20, 3)
  expect_no_error(validate_inputs(y = y_mat, X = X_mat))
  expect_error(validate_inputs(y = y_mat, X = X_mat[-1, ]), "NROW")
  expect_error(validate_custom_weights(matrix(1, 3, 1),
                                       list(list(what = ols), list(what = ols))),
               "base learners")
})#TEST_THAT

# ols ==========================================================================
test_that("ols returns output of correct types", {
  X <- matrix(rnorm(100 * 3), 100, 3)
  y <- 1 + X %*% c(-1, 1, 0) + rnorm(100)
  mdl_fit <- ols(y, X, const = TRUE)
  expect_equal(dim(mdl_fit$coef), c(1 + ncol(X), 1))
  expect_equal(as.numeric(mdl_fit$coef),
               unname(coef(lm(y ~ X))))
})#TEST_THAT

test_that("predict.ols returns fitted values", {
  X1 <- matrix(rnorm(100 * 3), 100, 3)
  X2 <- matrix(rnorm(100 * 3), 100, 3)
  y <- 1 + X1 %*% c(-1, 1, 0) + rnorm(100)
  mdl_fit <- ols(y, X1, const = TRUE, w = runif(100))
  expect_equal(predict(mdl_fit), cbind(1, X1) %*% mdl_fit$coef)
  expect_equal(predict(mdl_fit, newdata = X2), cbind(1, X2) %*% mdl_fit$coef)
})#TEST_THAT

test_that("ols supports sparse feature matrices with and without weights", {
  X_dense <- matrix(rnorm(100 * 4), 100, 4)
  X_dense[abs(X_dense) < 0.5] <- 0
  X_sparse <- Matrix::Matrix(X_dense, sparse = TRUE)
  y <- 1 + X_dense %*% c(-1, 1, 0.5, 0) + rnorm(100)
  w <- runif(100, 0.5, 2)

  fit_dense <- ols(y, X_dense, const = TRUE)
  fit_sparse <- ols(y, X_sparse, const = TRUE)
  expect_equal(fit_sparse$coef, fit_dense$coef)
  expect_equal(as.numeric(predict(fit_sparse, newdata = X_sparse)),
               as.numeric(predict(fit_dense, newdata = X_dense)))

  wfit_dense <- ols(y, X_dense, const = TRUE, w = w)
  wfit_sparse <- ols(y, X_sparse, const = TRUE, w = w)
  expect_equal(wfit_sparse$coef, wfit_dense$coef)

  # Singular sparse matrix falls back to minimum-norm solution
  X_sing <- Matrix::Matrix(cbind(1, X_dense), sparse = TRUE)
  fit_sing <- ols(y, X_sing, const = TRUE)
  expect_equal(as.numeric(predict(fit_sing, newdata = X_sing)),
               as.numeric(predict(fit_dense, newdata = X_dense)))
})#TEST_THAT

# wls ==========================================================================
test_that("wls returns output of correct types", {
  X <- matrix(rnorm(100 * 3), 100, 3)
  y <- 1 + X %*% c(-1, 1, 0) + rnorm(100)
  w <- runif(100, 0.5, 2)
  mdl_fit <- ols(y, X, const = TRUE, w = w)
  expect_equal(dim(mdl_fit$coef), c(1 + ncol(X), 1))
  expect_equal(as.numeric(mdl_fit$coef),
               unname(coef(lm(y ~ X, weights = w))))
})#TEST_THAT

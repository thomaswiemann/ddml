test_that("mdl_glmnet with cv is working", {
  # Simulate a small dataset
  nobs <- 100
  X <- matrix(rnorm(nobs*50), nobs, 50) # Simulate features
  y <- 1 + X %*% (10*runif(50) * (runif(50) < 0.1)) + rnorm(nobs)
  # Estimate the learner
  mdl_fit <- mdl_glmnet(y, X)
  # Check methods predict()
  fitted <- predict(mdl_fit, newdata = X)
  # Check output with expectations
  expect_equal(length(fitted), 100)
})#TEST_THAT

test_that("mdl_glmnet w/o cv is working", {
  # Simulate a small dataset
  nobs <- 100
  X <- matrix(rnorm(nobs*50), nobs, 50) # Simulate features
  y <- 1 + X %*% (10*runif(50) * (runif(50) < 0.1)) + rnorm(nobs)
  # Estimate the learner
  mdl_fit <- mdl_glmnet(y, X, cv = FALSE)
  # Check methods predict()
  fitted <- predict(mdl_fit, newdata = X)
  # Check output with expectations
  expect_equal(length(fitted), 100)
})#TEST_THAT

test_that("mdl_xgboost is working", {
  # Simulate a small dataset
  nobs <- 100
  X <- matrix(rnorm(nobs*50), nobs, 50) # Simulate features
  y <- 1 + X %*% (10*runif(50) * (runif(50) < 0.1))
  y_num <- as.numeric(y - mean(y) >= rnorm(nobs))
  y_bin <- factor(y_num)
  # Estimate the learner
  mdl_fit_reg <- mdl_xgboost(y_num, X)
  mdl_fit_probability <- mdl_xgboost(y_bin, X, objective = "binary:logistic")
  # Check methods predict()
  fitted_ref <- predict(mdl_fit_reg, newdata = X)
  fitted_probability <- predict(mdl_fit_probability, newdata = X)
  # Check output with expectations
  expect_equal(length(fitted_ref), 100)
  expect_equal(length(fitted_probability), 100)
})#TEST_THAT

test_that("mdl_ranger is working", {
  # Simulate a small dataset
  nobs <- 100
  X <- matrix(rnorm(nobs*50), nobs, 50) # Simulate features
  y <- 1 + X %*% (10*runif(50) * (runif(50) < 0.1))
  y <- 1 * (y - mean(y) >= rnorm(nobs))
  # Estimate learners
  mdl_fit_reg <- mdl_ranger(y, X)
  mdl_fit_probability <- mdl_ranger(y, X, probability = TRUE)
  mdl_fit_classification <- mdl_ranger(y, X, classification = TRUE)
  # Check methods predict()
  fitted_reg <- predict(mdl_fit_reg, newdata = X)
  fitted_probability <- predict(mdl_fit_probability, newdata = X)
  expect_warning(
    fitted_classification <- predict(mdl_fit_classification, newdata = X)
  )
  # Check output with expectations
  expect_equal(length(fitted_reg), 100)
  expect_equal(length(fitted_probability), 100)
})#TEST_THAT


test_that("ML wrappers predict probabilities for binary outcomes", {
  # Simulate a small dataset
  nobs <- 1000
  X <- matrix(rnorm(nobs*10), nobs, 10) # Simulate features
  y <- 1 * (X %*% (runif(10) * (runif(10) < 0.1)) + rnorm(nobs) > 0.5)
  y_factor <- factor(y)
  # Estimate the learner
  glm_fit <- mdl_glm(y, X, family = binomial)
  glmnet_fit <- mdl_glmnet(y, X, family = binomial)
  xgboost_fit <- mdl_xgboost(y_factor, X, objective = "binary:logistic",
                             eval_metric = "logloss")
  ranger_fit <- mdl_ranger(y, X, probability = TRUE)
  # Check methods predict()
  fitted_glm <- predict(glm_fit, newdata = X)
  fitted_glmnet <- predict(glmnet_fit, newdata = X)
  fitted_xgboost <- predict(xgboost_fit, newdata = X)
  fitted_ranger <- predict(ranger_fit, newdata = X)
  fitted <- cbind(fitted_glm, fitted_glmnet, fitted_xgboost, fitted_ranger)
  # Check output with expectations
  expect_true(max(fitted) <= 1)
  expect_true(min(fitted) >= 0)
})#TEST_THAT

test_that("ML wrappers target P(Y=1) rather than P(Y=0)", {
  set.seed(42)
  nobs <- 200
  X <- matrix(rnorm(nobs * 2), nobs, 2)
  y <- rbinom(nobs, 1, 0.9)

  glmnet_fit <- suppressWarnings(mdl_glmnet(y, X, family = binomial))
  xgboost_fit <- suppressWarnings(
    mdl_xgboost(y, X, objective = "binary:logistic", nrounds = 5, verbosity = 0)
  )
  ranger_fit <- mdl_ranger(y, X, probability = TRUE)

  fitted_glmnet <- predict(glmnet_fit, newdata = X)
  fitted_xgboost <- predict(xgboost_fit, newdata = X)
  fitted_ranger <- predict(ranger_fit, newdata = X)

  expect_true(mean(fitted_glmnet) > 0.8)
  expect_true(mean(fitted_xgboost) > 0.8)
  expect_true(mean(fitted_ranger) > 0.8)
})#TEST_THAT

test_that("mdl_xgboost and mdl_ranger default to single-thread execution", {
  set.seed(1)
  X <- matrix(rnorm(60 * 3), 60, 3)
  y <- rnorm(60)

  xgb_fit <- mdl_xgboost(y, X, nrounds = 2)
  expect_equal(attributes(xgb_fit)$params$nthread, 1)

  rf_fit <- mdl_ranger(y, X, num.trees = 10)
  expect_s3_class(rf_fit, "mdl_ranger")
  expect_equal(formals(mdl_ranger)$num.threads, 1L)
  expect_equal(formals(mdl_xgboost)$nthreads, 1L)
})#TEST_THAT

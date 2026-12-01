test_that("ddml_apo computes with a single model", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(what = ols)
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 1)
  expect_equal(ddml_apo_fit$d, 1)
})#TEST_THAT

test_that("ddml_apo computes with weights", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  weights <- runif(nobs)
  # Define arguments
  learners <- list(what = ols)
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 0,
                             weights = weights,
                             learners = learners,
                             stratify = TRUE,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 1)
})#TEST_THAT

test_that("ddml_apo computes with a single model and dependence", {
  set.seed(1)
  n_cluster <- 200
  nobs <- 500
  X <- matrix(rnorm(n_cluster * 5), n_cluster, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(n_cluster)
  D <- 1 * (D_tld > 0)
  cluster_variable <- sample(seq_len(n_cluster), nobs,
                             replace = TRUE)
  D <- D[cluster_variable]
  X <- X[cluster_variable, , drop = FALSE]
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(what = ols)
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             cluster_variable = cluster_variable,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 1)
})#TEST_THAT

test_that("ddml_apo computes with an ensemble procedure", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(list(what = ols),
                   list(what = ols))
  # Compute DDML PLM estimator
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             ensemble_type = "ols",
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 1)
})#TEST_THAT

test_that("ddml_apo computes w/ multiple ensembles + custom weights", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(list(what = ols),
                   list(what = ols))
  # Compute DDML PLM estimator
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 0,
                             weights = rep(1, nobs),
                             learners = learners,
                             ensemble_type = c("ols", "nnls",
                                               "singlebest", "average"),
                             cv_folds = 3,
                             custom_ensemble_weights = diag(1, 2),
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 6)
})#TEST_THAT

test_that("ddml_apo computes with multiple ensemble procedures & shortstack", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(list(what = ols))
  # Compute DDML PLM estimator
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             ensemble_type = c("ols", "nnls",
                                               "singlebest", "average"),
                             shortstack = TRUE,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Check output with expectations
  expect_equal(length(coef(ddml_apo_fit)), 4)
})#TEST_THAT

test_that("summary.ddml_apo computes with a single model", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(what = ols)
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Compute inference results & test print
  inf_res <- summary(ddml_apo_fit)
  capture_output({print(inf_res)}, print = FALSE)
  # Check output with expectations
  expect_s3_class(inf_res, "summary.ddml")
  expect_equal(dim(inf_res$coefficients), c(1, 4, 1))
})#TEST_THAT

test_that("summary.ddml_apo computes with a single model and dependence", {
  # Simulate small dataset
  n_cluster <- 200
  nobs <- 500
  X <- matrix(rnorm(n_cluster * 5), n_cluster, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(n_cluster)
  D <- 1 * (D_tld > 0)
  cluster_variable <- sample(seq_len(n_cluster), nobs,
                             replace = TRUE)
  D <- D[cluster_variable]
  X <- X[cluster_variable, , drop = FALSE]
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(what = ols)
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             cluster_variable = cluster_variable,
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Compute inference results & test print
  inf_res <- summary(ddml_apo_fit)
  capture_output({print(inf_res)}, print = FALSE)
  # Check output with expectations
  expect_s3_class(inf_res, "summary.ddml")
  expect_equal(dim(inf_res$coefficients), c(1, 4, 1))
})#TEST_THAT

test_that("summary.ddml_apo computes with multiple ensemble procedures", {
  # Simulate small dataset
  nobs <- 500
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)
  # Define arguments
  learners <- list(list(what = ols))
  # Compute DDML PLM estimator
  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners,
                             ensemble_type = c("ols", "nnls",
                                               "singlebest", "average"),
                             cv_folds = 3,
                             sample_folds = 3,
                             silent = TRUE)
  # Compute inference results & test print
  inf_res <- summary(ddml_apo_fit)
  capture_output({print(inf_res)}, print = FALSE)
  # Check output with expectations
  expect_s3_class(inf_res, "summary.ddml")
  expect_equal(dim(inf_res$coefficients), c(1, 4, 4))
})#TEST_THAT

test_that("ddml_apo fitted pass-through works", {
  set.seed(42)
  nobs <- 500
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D_tld <- 0.1 * X[, 1] + rnorm(nobs)
  D <- 1 * (D_tld > 0)
  y <- D + 0.1 * X[, 1] + rnorm(nobs)

  learners <- list(list(what = ols), list(what = ols))
  fit <- ddml_apo(y, D, X,
                  d = 1,
                  learners = learners,
                  ensemble_type = "average",
                  sample_folds = 2,
                  silent = TRUE)

  # Pass-through with average ensemble reproduces exactly
  fit2 <- ddml_apo(y, D, X,
                   d = 1,
                   learners = learners,
                   ensemble_type = "average",
                   sample_folds = 2,
                   silent = TRUE,
                   fitted = fit$fitted,
                   splits = fit$splits)
  expect_equal(coef(fit2), coef(fit), tolerance = 1e-6)

  expect_error(
    ddml_apo(y, D, X,
             d = 1,
             learners = learners,
             ensemble_type = "average",
             sample_folds = 2,
             silent = TRUE,
             fitted = fit$fitted),
    "must be supplied when 'fitted' is supplied"
  )
})#TEST_THAT

test_that("ddml_apo classification w/ glmnet, ranger, xgboost works", {
  set.seed(42)
  nobs <- 1000
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D <- rbinom(nobs, 1, 0.5)
  # Binary outcome
  y <- rbinom(nobs, 1, plogis(0.5 * X[, 1] + 1.5 * D))

  learners_class <- list(
    list(what = mdl_glmnet, args = list(family = "binomial")),
    list(what = mdl_ranger, args = list(probability = TRUE)),
    list(what = mdl_xgboost, args = list(objective = "binary:logistic", nrounds = 10, verbosity = 0))
  )

  ddml_apo_fit <- ddml_apo(y, D, X,
                             d = 1,
                             learners = learners_class,
                             ensemble_type = "nnls",
                             cv_folds = 2,
                             sample_folds = 2,
                             silent = TRUE)

  expect_true(inherits(ddml_apo_fit, "ddml_apo"))
  expect_equal(length(coef(ddml_apo_fit)), 1)
})#TEST_THAT

test_that("ddml_apo validates discrete target level representation", {
  set.seed(42)
  nobs <- 500
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D_cont <- rnorm(nobs)
  y <- D_cont + X[, 1] + rnorm(nobs)

  expect_error(
    ddml_apo(y, D_cont, X, d = 1,
             learners = list(what = ols),
             sample_folds = 3, silent = TRUE),
    "both 0 and 1 observed"
  )

  D_sparse <- c(rep(1, 2), rep(0, nobs - 2))
  expect_error(
    ddml_apo(y, D_sparse, X, d = 1,
             learners = list(what = ols),
             stratify = TRUE,
             sample_folds = 3, silent = TRUE),
    "smaller than the number of sample folds"
  )

  # Non-integer discrete treatment levels remain supported
  D_disc <- sample(c(0, 0.5, 1), nobs, replace = TRUE)
  y_disc <- 2 * (D_disc == 0.5) + X[, 1] + rnorm(nobs)
  fit_disc <- ddml_apo(y_disc, D_disc, X, d = 0.5,
                       learners = list(what = ols),
                       sample_folds = 3, silent = TRUE)
  expect_s3_class(fit_disc, "ddml_apo")
})#TEST_THAT

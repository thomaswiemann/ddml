# get_sample_splits ============================================================

test_that("get_sample_splits returns correct structure without D", {
  nobs <- 200
  cl <- seq_len(nobs)

  # Without CV
  res <- get_sample_splits(cl, sample_folds = 5)
  expect_equal(length(res$subsamples), 5)
  expect_equal(length(unlist(res$subsamples)), nobs)
  expect_null(res$cv_subsamples)
  expect_null(res$subsamples_byD)
  expect_null(res$cv_subsamples_byD)
  expect_null(res$aux_indx)

  # With CV
  res_cv <- get_sample_splits(cl, sample_folds = 5, cv_folds = 3)
  expect_equal(length(res_cv$subsamples), 5)
  expect_equal(length(res_cv$cv_subsamples), 5)
  expect_equal(length(res_cv$cv_subsamples[[1]]), 3)
  # CV fold sizes should sum to training set size
  expect_equal(
    length(unlist(res_cv$cv_subsamples[[1]])),
    nobs - length(res_cv$subsamples[[1]]))
})#TEST_THAT

test_that("get_sample_splits returns correct structure with D", {
  nobs <- 300
  cl <- seq_len(nobs)
  D <- rep(c(0, 1), each = nobs / 2)

  res <- get_sample_splits(cl, sample_folds = 5, cv_folds = 3, D = D)

  # Basic structure
  expect_equal(length(res$subsamples), 5)
  expect_equal(length(res$subsamples_byD), 2)
  expect_equal(length(res$subsamples_byD[[1]]), 5)
  expect_equal(length(res$cv_subsamples), 5)
  expect_equal(length(res$cv_subsamples_byD), 2)
  expect_false(is.null(res$aux_indx))
  expect_equal(length(res$aux_indx), 2)

  # CV fold sizes match training set for D=0 subsample
  n_D0 <- sum(D == 0)
  n_D0_fold1 <- length(res$subsamples_byD[[1]][[1]])
  expect_equal(
    length(unlist(res$cv_subsamples_byD[[1]][[1]])),
    n_D0 - n_D0_fold1)
})#TEST_THAT

test_that("get_sample_splits works with multi-valued D", {
  nobs <- 700
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- X %*% runif(5) + rnorm(nobs)
  fun <- stepfun(quantile(D_tld, probs = c(0.25, 0.5, 0.75)),
                 c(1, 2, 3, 4))
  D <- fun(D_tld)

  res <- get_sample_splits(seq_len(nobs), sample_folds = 5,
                           cv_folds = 3, D = D)

  # 4 treatment levels
  expect_equal(length(res$subsamples_byD), 4)
  expect_equal(length(res$cv_subsamples_byD), 4)
  expect_equal(length(res$aux_indx), 4)

  # Subsamples partition 1:nobs
  all_indx <- sort(unlist(res$subsamples))
  expect_equal(all_indx, seq_len(nobs))
})#TEST_THAT

test_that("get_sample_splits respects clusters and rejects mixed-D stratify", {
  set.seed(12)
  nobs <- 1000
  n_cluster <- 100
  cluster_variable <- sample(seq_len(n_cluster), nobs, replace = TRUE)
  D_mixed <- ifelse(rnorm(nobs) > 0, 1, 0)

  # Default stratify = FALSE succeeds on mixed-D clusters
  res <- get_sample_splits(cluster_variable, sample_folds = 5,
                           cv_folds = 3, D = D_mixed)

  cl_fold1 <- unique(cluster_variable[res$subsamples[[1]]])
  cl_fold2 <- unique(cluster_variable[res$subsamples[[2]]])
  expect_equal(length(intersect(cl_fold1, cl_fold2)), 0)

  # stratify = TRUE errors when D varies within clusters
  expect_error(
    get_sample_splits(cluster_variable, sample_folds = 5,
                      D = D_mixed, stratify = TRUE),
    "constant within clusters")

  # Cluster-constant D with stratify = TRUE balances per-arm cluster counts
  D_cl_vec <- rep(c(0, 1), times = c(80, 20))
  D_const <- D_cl_vec[cluster_variable]
  set.seed(101)
  s1 <- get_sample_splits(cluster_variable, sample_folds = 5,
                          D = D_const, stratify = TRUE)
  set.seed(202)
  s2 <- get_sample_splits(cluster_variable, sample_folds = 5,
                          D = D_const, stratify = TRUE)
  set.seed(101)
  s1_rep <- get_sample_splits(cluster_variable, sample_folds = 5,
                              D = D_const, stratify = TRUE)
  expect_false(identical(s1$subsamples, s2$subsamples))
  expect_identical(s1$subsamples, s1_rep$subsamples)
  expect_equal(s1$subsamples_byD, derive_subsamples_byD(s1$subsamples, D_const))

  d1_clusters_per_fold <- vapply(s1$subsamples, function(idx) {
    length(unique(cluster_variable[idx][D_const[idx] == 1]))
  }, integer(1))#VAPPLY
  expect_lte(max(d1_clusters_per_fold) - min(d1_clusters_per_fold), 1)
})#TEST_THAT

test_that("pre-specified subsamples pass through unchanged", {
  nobs <- 100
  cl <- seq_len(nobs)
  my_subsamples <- list(1:25, 26:50, 51:75, 76:100)

  res <- get_sample_splits(cl, subsamples = my_subsamples)

  for (k in seq_along(my_subsamples)) {
    expect_equal(res$subsamples[[k]], my_subsamples[[k]])
  }#FOR
})#TEST_THAT

test_that("subsamples_byD without subsamples auto-merges", {
  nobs <- 100
  D <- rep(c(0, 1), each = 50)
  cl <- seq_len(nobs)

  # Create by-D subsamples manually
  byD <- list(
    list(1:25, 26:50),   # D=0 folds (indices within D=0 subsample)
    list(1:25, 26:50)    # D=1 folds
  )

  res <- get_sample_splits(cl, D = D, subsamples_byD = byD)

  # subsamples should have been auto-merged
  expect_equal(length(res$subsamples), 2)
  all_indx <- sort(unlist(res$subsamples))
  expect_equal(all_indx, seq_len(nobs))
})#TEST_THAT

# Stratified folds and checks ==================================================

test_that("stratified folds have balanced treatment counts", {
  nobs <- 700
  D <- c(rep(0, 550), rep(1, 150))
  cl <- seq_len(nobs)

  res <- get_sample_splits(cl, sample_folds = 5, cv_folds = 4, D = D,
                           stratify = TRUE)

  # Count D=1 observations in each outer fold
  d1_per_fold <- vapply(res$subsamples, function(idx) {
    sum(D[idx] == 1)
  }, FUN.VALUE = integer(1))#VAPPLY

  # Outer and inner per-arm folds are balanced (max - min <= 1)
  expect_lte(max(d1_per_fold) - min(d1_per_fold), 1)
  for (k in seq_len(5)) {
    inner_d1_lens <- lengths(res$cv_subsamples_byD[[2]][[k]])
    expect_lte(max(inner_d1_lens) - min(inner_d1_lens), 1)
  }#FOR

  # Near-boundary nobs = 11 into 10 folds never produces empty folds
  for (r in seq_len(30)) {
    lens <- lengths(generate_subsamples(11, 10))
    expect_true(all(lens >= 1L))
    expect_lte(max(lens) - min(lens), 1L)
  }#FOR
})#TEST_THAT

test_that("check_subsamples warns for small training sets", {
  # 50 obs split into 5 folds = 10 obs per fold = 40 training
  small_subsamples <- split(seq_len(50), rep(1:5, each = 10))
  names(small_subsamples) <- NULL

  expect_warning(
    check_subsamples(small_subsamples, NULL, stratify = FALSE),
    "only uses")
})#TEST_THAT

test_that("check_subsamples does not warn for large training sets", {
  large_subsamples <- split(seq_len(500), rep(1:5, each = 100))
  names(large_subsamples) <- NULL

  expect_silent(
    check_subsamples(large_subsamples, NULL, stratify = FALSE))
})#TEST_THAT

# Auxiliary indices and derivation =============================================

test_that("auxiliary_X construction works with multi-valued D", {
  nobs <- 700
  X <- matrix(rnorm(nobs * 5), nobs, 5)
  D_tld <- X %*% runif(5) + rnorm(nobs)
  fun <- stepfun(quantile(D_tld, probs = c(0.25, 0.5, 0.75)),
                 c(1, 2, 3, 4))
  D <- fun(D_tld)

  res <- get_sample_splits(seq_len(nobs), sample_folds = 5, D = D)

  # Get auxiliary_X for first treatment level
  auxiliary_X_d <- get_auxiliary_X(res$aux_indx[[1]], X)

  # Check sizes across all folds and within fold 1
  expect_equal(sort(unlist(res$aux_indx[[1]])), which(D != min(D)))
  expect_equal(
    length(res$aux_indx[[1]][[1]]),
    length(res$subsamples[[1]]) - length(res$subsamples_byD[[1]][[1]]))
  expect_equal(dim(auxiliary_X_d[[1]])[1],
               length(res$aux_indx[[1]][[1]]))
})#TEST_THAT

test_that("derive_subsamples_byD matches get_sample_splits", {
  set.seed(42)
  nobs <- 300
  D <- rep(c(0, 1), each = nobs / 2)
  cl <- seq_len(nobs)

  ref <- get_sample_splits(
    cluster_variable = cl, sample_folds = 3,
    cv_folds = 3, D = D, stratify = TRUE)

  derived <- derive_subsamples_byD(ref$subsamples, D)
  expect_equal(derived, ref$subsamples_byD)
})#TEST_THAT

test_that("get_sample_splits derives subsamples_byD when missing", {
  set.seed(42)
  nobs <- 300
  D <- rep(c(0, 1), each = nobs / 2)
  cl <- seq_len(nobs)

  ref <- get_sample_splits(
    cluster_variable = cl, sample_folds = 3,
    cv_folds = 3, D = D, stratify = TRUE)

  derived <- get_sample_splits(
    cluster_variable = cl, sample_folds = 3,
    cv_folds = 3, D = D, stratify = TRUE,
    subsamples = ref$subsamples)

  expect_equal(derived$subsamples, ref$subsamples)
  expect_equal(derived$subsamples_byD, ref$subsamples_byD)

  expect_error(
    get_sample_splits(seq_len(10), subsamples = list(integer(0), 1:5, 6:10)),
    "fold is empty")
  expect_error(
    get_sample_splits(seq_len(10), D = c(1, rep(0, 9)),
                      subsamples = list(1:5, 6:10)),
    "zero observations for a treatment level")
})#TEST_THAT

test_that("get_sample_splits checks subsamples once on fresh splits", {
  collect_warnings <- function(expr) {
    warns <- character(0)
    withCallingHandlers(
      expr,
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })#WITHCALLINGHANDLERS
    warns
  }#COLLECT_WARNINGS

  set.seed(11)
  n_s <- 60
  X_s <- matrix(rnorm(n_s * 2), n_s, 2)
  Z_s <- rep(c(0, 1), each = n_s / 2)
  D_s <- as.numeric(0.5 * Z_s + rnorm(n_s) > 0)
  y_s <- D_s + X_s[, 1] + rnorm(n_s)

  w_ate_f <- collect_warnings(
    fit_ate <- ddml_ate(y_s, D_s, X_s, learners = list(what = ols),
                        sample_folds = 3, cv_folds = 2,
                        stratify = FALSE, silent = TRUE))
  expect_length(w_ate_f, 1L)
  expect_match(w_ate_f, "stratify=TRUE")

  w_ate_t <- collect_warnings(
    ddml_ate(y_s, D_s, X_s, learners = list(what = ols),
             sample_folds = 3, cv_folds = 2,
             stratify = TRUE, silent = TRUE))
  expect_length(w_ate_t, 1L)
  expect_no_match(w_ate_t, "stratify=TRUE")

  # Re-entry with pre-built splits does not re-warn
  w_reentry <- collect_warnings(
    ddml_ate(y_s, D_s, X_s, learners = list(what = ols),
             sample_folds = 3, cv_folds = 2,
             splits = fit_ate$splits, silent = TRUE))
  expect_length(w_reentry, 0L)

  w_late <- collect_warnings(
    ddml_late(y_s, D_s, Z_s, X_s, learners = list(what = ols),
              sample_folds = 3, cv_folds = 2,
              stratify = TRUE, silent = TRUE))
  expect_length(w_late, 1L)
  expect_no_match(w_late, "stratify=TRUE")

  D_pol <- rep(c(0, 1, 2), each = n_s / 3)
  pol <- rep(c(0, 1, 2), length.out = n_s)
  w_pol <- collect_warnings(
    ddml_policy(y_s, D_pol, X_s, policy = pol,
                learners = list(what = ols),
                sample_folds = 3, cv_folds = 2,
                stratify = TRUE, silent = TRUE))
  expect_length(w_pol, 1L)

  G_s <- rep(c(3, 4, Inf), each = n_s / 3)
  Y_s <- matrix(rnorm(n_s * 4), n_s, 4)
  w_attgt_s <- collect_warnings(
    ddml_attgt(Y_s, X_s, t = 1:4, G = G_s,
               learners = list(what = ols),
               sample_folds = 3, cv_folds = 2,
               stratify = TRUE, silent = TRUE))
  expect_length(w_attgt_s, 1L)
})#TEST_THAT

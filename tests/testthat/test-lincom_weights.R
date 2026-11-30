# Tests for lincom_weights_did =================================================

# Shared DGP
make_attgt_fit <- function(seed = 42, n = 800, T_ = 4) {
  set.seed(seed)
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)
  for (i in seq_len(n)) {
    if (is.finite(G[i])) {
      for (tt in seq_len(T_)) {
        if (tt >= G[i]) y[i, tt] <- y[i, tt] + 1
      }#FOR
    }#IF
  }#FOR
  ddml_attgt(y, X, t = 1:T_, G = G,
            learners = list(what = ols),
            sample_folds = 2, cv_folds = 3,
            silent = TRUE)
}#MAKE_ATTGT_FIT

test_that("did_weights dynamic structure", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "dynamic")

  C <- nrow(fit$coefficients)
  n <- fit$nobs

  # R is C x q
  expect_equal(nrow(w$R), C)
  expect_true(ncol(w$R) > 0)

  # inf_func_R is n x C x q
  q <- ncol(w$R)
  expect_equal(dim(w$inf_func_R), c(n, C, q))

  # Labels exist and match R columns
  expect_equal(length(w$labels), ncol(w$R))
  expect_equal(colnames(w$R), w$labels)

  # Columns of R sum to 1 (or 0 for excluded)
  col_sums <- colSums(w$R)
  for (s in col_sums) {
    expect_true(abs(s - 1) < 1e-10 || abs(s) < 1e-10)
  }#FOR

  # Labels start with "e="
  expect_true(all(grepl("^e=", w$labels)))
})#TEST_THAT

test_that("did_weights group structure", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "group")

  # Labels start with "g="
  expect_true(all(grepl("^g=", w$labels)))

  # Columns of R sum to 1
  col_sums <- colSums(w$R)
  expect_true(all(abs(col_sums - 1) < 1e-10 |
    abs(col_sums) < 1e-10))
})#TEST_THAT

test_that("did_weights calendar structure", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "calendar")

  # Labels start with "t="
  expect_true(all(grepl("^t=", w$labels)))
})#TEST_THAT

test_that("did_weights simple structure", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "simple")

  # Single column
  expect_equal(ncol(w$R), 1)
  expect_equal(w$labels, "ATT")

  # Weights sum to 1
  expect_equal(sum(w$R), 1, tolerance = 1e-10)
})#TEST_THAT

test_that("did_weights min_e/max_e filter", {
  fit <- make_attgt_fit()
  w_all <- lincom_weights_did(fit, type = "dynamic")
  w_sub <- lincom_weights_did(fit, type = "dynamic",
                               min_e = 0, max_e = 1)

  # Filtered has fewer columns
  expect_true(ncol(w_sub$R) <= ncol(w_all$R))

  # All e= labels within range
  evals <- as.numeric(sub("^e=", "", w_sub$labels))
  expect_true(all(evals >= 0))
  expect_true(all(evals <= 1))
})#TEST_THAT

test_that("did_weights rejects non-attgt fit", {
  set.seed(42)
  nobs <- 500
  X <- matrix(rnorm(nobs * 3), nobs, 3)
  D <- 1 * (rnorm(nobs) > 0)
  y <- D + rnorm(nobs)

  fit <- ddml_ate(y, D, X,
                   learners = list(what = ols),
                   sample_folds = 2, silent = TRUE)

  expect_error(lincom_weights_did(fit),
               "ddml_attgt")
})#TEST_THAT

test_that("did_weights dynamic point estimates match manual", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "dynamic")
  lc <- lincom(fit, R = w$R,
                     inf_func_R = w$inf_func_R,
                     labels = w$labels)

  # Manual: R'theta
  manual <- as.numeric(crossprod(w$R, coef(fit)))
  expect_equal(as.numeric(coef(lc)), manual,
               tolerance = 1e-10)

  # delta-method was applied
  expect_false(lc$fixed_R)
})#TEST_THAT

test_that("delta method matters for SEs", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "dynamic")

  # With delta-method correction
  lc_dm <- lincom(fit, R = w$R,
                   inf_func_R = w$inf_func_R,
                   labels = w$labels)

  # Without delta-method (fixed R)
  lc_fixed <- lincom(fit, R = w$R,
                      labels = w$labels)

  # SEs should differ (delta-method adds weight IF)
  se_dm <- sqrt(diag(vcov(lc_dm)))
  se_fixed <- sqrt(diag(vcov(lc_fixed)))
  expect_false(all(abs(se_dm - se_fixed) < 1e-10))
})#TEST_THAT

test_that("simple aggregation equals group-share weighted average", {
  fit <- make_attgt_fit()

  # Native
  w <- lincom_weights_did(fit, type = "simple")
  lc <- lincom(fit, R = w$R,
                     inf_func_R = w$inf_func_R,
                     labels = w$labels)

  # Manual: group-share weighted average of GT-ATTs
  ci <- fit$cell_info
  post <- which(ci$time >= ci$group)
  pg <- ci$n_treated[post] / sum(ci$n_treated[post])
  theta <- coef(fit)[post]
  manual_att <- sum(pg * theta)

  expect_equal(as.numeric(coef(lc)), manual_att, tolerance = 1e-10)
})#TEST_THAT

test_that("lincom_weights_did returns R, inf_func_R, dfbeta_R, and labels", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "dynamic")

  expect_identical(names(w), c("R", "inf_func_R", "dfbeta_R", "labels"))
  expect_equal(dim(w$inf_func_R), c(fit$nobs, nrow(w$R), ncol(w$R)))
  expect_equal(dim(w$dfbeta_R), c(fit$nobs, nrow(w$R), ncol(w$R)))
})#TEST_THAT

test_that("inf_func_R and dfbeta_R are zero for group aggregation", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "group")

  expect_equal(max(abs(w$inf_func_R)), 0, tolerance = 1e-12)
  expect_equal(max(abs(w$dfbeta_R)), 0, tolerance = 1e-12)
})#TEST_THAT

test_that("dfbeta_R equals exact leave-one-(cluster)-out weight change for all types", {
  set.seed(77)
  n_cl <- 180
  cl <- rep(seq_len(n_cl), each = 5)
  n <- length(cl)
  T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- rep(rep(c(3, 4, Inf), times = c(55, 55, 70)), each = 5)
  y <- matrix(rnorm(n * T_), n, T_)

  fit_uncl <- ddml_attgt(y, X, t = 1:T_, G = G,
                         learners = list(what = ols),
                         sample_folds = 2, cv_folds = 2,
                         silent = TRUE)
  fit_cl <- ddml_attgt(y, X, t = 1:T_, G = G,
                       learners = list(what = ols),
                       cluster_variable = cl,
                       sample_folds = 2, cv_folds = 2,
                       silent = TRUE)

  for (tp in c("dynamic", "group", "calendar", "simple")) {
    # Unclustered: each unit i matches R - R^{(-i)}
    w_u <- lincom_weights_did(fit_uncl, type = tp)
    for (k in seq_len(ncol(w_u$R))) {
      active <- which(w_u$R[, k] != 0)
      if (length(active) == 0L) next
      g_act <- fit_uncl$cell_info$group[active]
      for (i in c(1L, 17L, 53L, n)) {
        G_minus <- G[-i]
        pg_m <- vapply(g_act, function(g) mean(G_minus == g), numeric(1))
        R_minus <- pg_m / sum(pg_m)
        expect_equal(as.numeric(w_u$dfbeta_R[i, active, k]),
                     as.numeric(w_u$R[active, k] - R_minus),
                     tolerance = 1e-13)
      }#FOR
    }#FOR

    # Clustered: cluster sum matches R - R^{(-g)} for every cluster g
    w_c <- lincom_weights_did(fit_cl, type = tp)
    for (k in seq_len(ncol(w_c$R))) {
      active <- which(w_c$R[, k] != 0)
      if (length(active) == 0L) next
      g_act <- fit_cl$cell_info$group[active]
      dfb_cl <- rowsum(matrix(w_c$dfbeta_R[, active, k], nrow = n,
                              ncol = length(active)),
                       cl, reorder = TRUE)
      for (g_id in seq_len(n_cl)) {
        G_minus <- G[cl != g_id]
        pg_m <- vapply(g_act, function(g) mean(G_minus == g), numeric(1))
        R_minus <- pg_m / sum(pg_m)
        expect_equal(as.numeric(dfb_cl[g_id, ]),
                     as.numeric(w_c$R[active, k] - R_minus),
                     tolerance = 1e-13)
      }#FOR
    }#FOR
  }#FOR
})#TEST_THAT

test_that("lincom HC3 works with dfbeta_R and warns with NA when dfbeta_R omitted", {
  fit <- make_attgt_fit()
  w <- lincom_weights_did(fit, type = "dynamic")

  lc_full <- lincom(fit, R = w$R, inf_func_R = w$inf_func_R,
                    dfbeta_R = w$dfbeta_R, labels = w$labels)
  V_hc3 <- vcov(lc_full, type = "HC3")
  expect_true(all(is.finite(V_hc3)))
  expect_equal(unname(V_hc3), unname(crossprod(dfbeta(lc_full))),
               tolerance = 1e-12)

  # Omitting dfbeta_R when inf_func_R is supplied leaves dfbeta NULL
  lc_no_dfb <- lincom(fit, R = w$R, inf_func_R = w$inf_func_R,
                      labels = w$labels)
  expect_null(lc_no_dfb$dfbeta)
  expect_true(all(diag(vcov(lc_no_dfb, type = "HC0")) >= 0))
  expect_true(all(diag(vcov(lc_no_dfb, type = "HC1")) >= 0))
  expect_warning(V_na <- vcov(lc_no_dfb, type = "HC3"), "dfbeta not available")
  expect_true(all(is.na(V_na)))
})#TEST_THAT

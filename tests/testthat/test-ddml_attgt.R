# Tests for ddml_attgt =========================================================

test_that("ddml_attgt computes with a single learner", {
  set.seed(42)
  n <- 800; T_ <- 4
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

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 3, cv_folds = 3,
                  silent = TRUE)

  # Class and structure
  expect_s3_class(fit, "ddml_attgt")
  expect_s3_class(fit, "ddml")

  # Coefficient count = number of (g,t) cells
  expect_true(length(coef(fit)) > 0)

  # All cell info populated
  expect_equal(nrow(fit$cell_info), length(coef(fit)))
  expect_true(all(fit$cell_info$n_treated > 0))
  expect_true(all(fit$cell_info$n_control > 0))

  # Post-treatment cells: true effect is 1.0
  post <- fit$cell_info$time >= fit$cell_info$group
  expect_true(all(abs(coef(fit)[post] - 1) < 0.5))
  # Pre-treatment cells: placebo, true effect is 0
  if (any(!post)) {
    expect_true(all(abs(coef(fit)[!post]) < 0.5))
  }#IF
})#TEST_THAT

test_that("ddml_attgt computes with multiple ensemble types", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(list(what = ols),
                                  list(what = ols)),
                  ensemble_type = c("ols", "average"),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  # Multiple ensembles: coefficients is a matrix
  expect_true(is.matrix(fit$coefficients))
  expect_equal(ncol(fit$coefficients), 2)
})#TEST_THAT

test_that("summary.ddml works for ddml_attgt", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, Inf), n, replace = TRUE,
              prob = c(0.4, 0.6))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  inf_res <- summary(fit)
  capture_output({print(inf_res)}, print = FALSE)
  expect_s3_class(inf_res, "summary.ddml")
  # Rows = number of cells, cols = 4 (est, se, z, p)
  expect_equal(dim(inf_res$coefficients)[2], 4)
})#TEST_THAT

test_that("vcov.ddml returns correct dimensions for ddml_attgt", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  V <- vcov(fit)
  C_ <- length(coef(fit))
  expect_equal(dim(V), c(C_, C_))
  # Diagonal must be positive
  expect_true(all(diag(V) > 0))
})#TEST_THAT

test_that("ddml_attgt control_group = 'nevertreated' works", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  control_group = "nevertreated",
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  expect_s3_class(fit, "ddml_attgt")
  n_never <- sum(is.infinite(G))
  for (idx in seq_len(nrow(fit$cell_info))) {
    expect_equal(fit$cell_info$n_control[idx], n_never)
  }#FOR
})#TEST_THAT

test_that("ddml_attgt cross-fitting consistency across cells", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 3, cv_folds = 3,
                  silent = TRUE)

  # Structure: cell_info has right dimensions
  expect_equal(nrow(fit$cell_info), length(coef(fit)))
  expect_true(all(fit$cell_info$n_treated > 0))
})#TEST_THAT

test_that("ddml_attgt with X = NULL works", {
  set.seed(42)
  n <- 800; T_ <- 4
  G <- sample(c(3, Inf), n, replace = TRUE,
              prob = c(0.4, 0.6))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X = NULL, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  expect_s3_class(fit, "ddml_attgt")
})#TEST_THAT

test_that("ddml_attgt diagnostics works", {
  set.seed(42)
  n <- 800; T_ <- 3
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(2, Inf), n, replace = TRUE,
              prob = c(0.4, 0.6))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(list(what = ols),
                                  list(what = ols)),
                  ensemble_type = "ols",
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  d <- diagnostics(fit)
  expect_s3_class(d, "ddml_diagnostics")
  # Should have 3 equations (y_X_D0, D_X, D) per cell
  C_ <- nrow(fit$cell_info)
  expect_equal(length(d$tables), 3 * C_)
  # All equation names follow the cell:eq pattern
  expect_true(all(grepl("^ATT\\(", names(d$tables))))
  capture_output({print(d)}, print = FALSE)
})#TEST_THAT

test_that("ddml_attgt fitted pass-through works", {
  set.seed(42)
  n <- 800; T_ <- 3
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(2, Inf), n, replace = TRUE,
              prob = c(0.4, 0.6))
  y <- matrix(rnorm(n * T_), n, T_)

  learners <- list(list(what = ols), list(what = ols))
  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = learners,
                  ensemble_type = "average",
                  sample_folds = 2,
                  silent = TRUE)

  fit2 <- ddml_attgt(y, X, t = 1:T_, G = G,
                   learners = learners,
                   ensemble_type = "average",
                   sample_folds = 2,
                   silent = TRUE,
                   fitted = fit$fitted,
                   splits = fit$splits)
  expect_equal(coef(fit2), coef(fit), tolerance = 1e-6)

  # Error when fitted provided without splits
  expect_error(
    ddml_attgt(y, X, t = 1:T_, G = G,
             learners = learners,
             ensemble_type = "average",
             sample_folds = 2,
             silent = TRUE,
             fitted = fit$fitted),
    "must be supplied when 'fitted' is supplied"
  )
})#TEST_THAT

test_that("confint.ddml works for ddml_attgt", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, Inf), n, replace = TRUE,
              prob = c(0.4, 0.6))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  ci <- confint(fit)
  expect_equal(nrow(ci), length(coef(fit)))
  expect_equal(ncol(ci), 2)
  # Lower < upper
  expect_true(all(ci[, 1] < ci[, 2]))
})#TEST_THAT

test_that("confint uniform produces wider bands for ddml_attgt", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                  learners = list(what = ols),
                  sample_folds = 2, cv_folds = 3,
                  silent = TRUE)

  ci_pw <- confint(fit)

  set.seed(1)
  ci_uf <- confint(fit, uniform = TRUE,
                    bootstraps = 499)

  # Uniform bands are wider (multiple cells -> p > 1)
  width_pw <- ci_pw[, 2] - ci_pw[, 1]
  width_uf <- ci_uf[, 2] - ci_uf[, 1]
  expect_true(all(width_uf >= width_pw))

  # Critical value attribute
  expect_false(is.null(attr(ci_uf, "crit_val")))
  expect_true(attr(ci_uf, "crit_val") > qnorm(0.975))

  # Pointwise has Gaussian quantile
  expect_equal(attr(ci_pw, "crit_val"), qnorm(0.975), tolerance = 1e-6)
})#TEST_THAT

test_that("ddml_attgt skips cells with empty control pool", {
  set.seed(42)
  n <- 2000; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  # All units treated at period 2, 3, or 4 — no never-treated.
  # With notyettreated, the last period will have no controls.
  G <- sample(c(2, 3, 4), n, replace = TRUE,
              prob = c(0.3, 0.4, 0.3))
  y <- matrix(rnorm(n * T_), n, T_)

  # Should not error — empty-control cells are skipped
  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                   learners = list(what = ols),
                   control_group = "notyettreated",
                   sample_folds = 2, cv_folds = 3,
                   silent = TRUE)

  expect_s3_class(fit, "ddml_attgt")
  expect_true(all(fit$cell_info$n_control > 0))
  expect_true(length(coef(fit)) > 0)
})#TEST_THAT

test_that("ddml_attgt dinf_dtheta is diagonal across cells", {
  set.seed(42)
  n <- 800; T_ <- 4
  X <- matrix(rnorm(n * 2), n, 2)
  G <- sample(c(3, 4, Inf), n, replace = TRUE,
              prob = c(0.3, 0.3, 0.4))
  y <- matrix(rnorm(n * T_), n, T_)

  fit <- ddml_attgt(y, X, t = 1:T_, G = G,
                    learners = list(what = ols),
                    sample_folds = 2, cv_folds = 2,
                    silent = TRUE)
  C_ <- nrow(fit$cell_info)
  expect_gt(C_, 1)
  expect_equal(sum(hatvalues(fit)), C_, tolerance = 1e-10)

  for (c1 in seq_len(C_)) {
    for (c2 in seq_len(C_)) {
      if (c1 != c2) {
        expect_true(all(fit$dinf_dtheta[, c1, c2, 1] == 0))
      }#IF
    }#FOR
  }#FOR

  # HC3 adjusts each cell by its own 1 - h_{i,c} rather than summing C_ cells,
  # and propagates linearly through rectangular contrasts R
  for (cc in seq_len(C_)) {
    h_cc <- -fit$dinf_dtheta[, cc, cc, 1] / n
    phi_cc_hc3 <- fit$inf_func[, cc, 1] / (1 - h_cc)
    expect_equal(vcov(fit, type = "HC3")[cc, cc],
                 sum(phi_cc_hc3^2) / n^2,
                 tolerance = 1e-12)
  }#FOR

  R <- matrix(1 / C_, nrow = C_, ncol = 1,
              dimnames = list(rownames(fit$coefficients), "avg"))
  lc <- lincom(fit, R = R)
  expect_null(lc$dinf_dtheta)
  expect_equal(as.numeric(vcov(lc, type = "HC3")),
               as.numeric(t(R) %*% vcov(fit, type = "HC3") %*% R),
               tolerance = 1e-12)
  lc_100 <- lincom(fit, R = 100 * R)
  expect_equal(as.numeric(vcov(lc_100, type = "HC3")),
               1e4 * as.numeric(vcov(lc, type = "HC3")),
               tolerance = 1e-12)
})#TEST_THAT

test_that("ddml_attgt excludes anticipating and future-cohort controls", {
  set.seed(101)
  n_per <- 250
  G <- rep(c(3, 4, 5, Inf), each = n_per)
  n <- length(G)
  X <- matrix(rnorm(n * 2), n, 2)

  # 5-period panel with anticipation = 1:
  # For (g = 3, t = 3), base_t = 1 and cutoff = max(3, 1) + 1 = 4, so cohort 4
  # (anticipating at t = 3) is excluded while cohorts 5 and Inf remain controls.
  y5 <- matrix(rnorm(n * 5), n, 5)
  fit_a1 <- ddml_attgt(y5, X, t = 1:5, G = G,
                       learners = list(what = ols),
                       control_group = "notyettreated",
                       anticipation = 1,
                       sample_folds = 2, cv_folds = 2,
                       silent = TRUE)
  ci_33 <- fit_a1$cell_info[fit_a1$cell_info$group == 3 &
                            fit_a1$cell_info$time == 3, ]
  expect_equal(ci_33$base_period, 1L)
  expect_equal(ci_33$n_control, 2L * n_per)

  # Pre-treatment cell (g = 5, t = 1) with anticipation = 1 has base_t = 3 and
  # cutoff = max(1, 3) + 1 = 4, excluding cohorts 3 and 4 (retaining Inf only).
  ci_51 <- fit_a1$cell_info[fit_a1$cell_info$group == 5 &
                            fit_a1$cell_info$time == 1, ]
  expect_equal(ci_51$base_period, 3L)
  expect_equal(ci_51$n_control, n_per)

  # 4-period panel where G = 5 > max(t):
  # At t = 4 with anticipation = 1, cohort 5 already anticipates treatment and
  # must be excluded from "notyettreated"; it is never in "nevertreated".
  y4 <- y5[, 1:4]
  fit_nyt4 <- ddml_attgt(y4, X, t = 1:4, G = G,
                         learners = list(what = ols),
                         control_group = "notyettreated",
                         anticipation = 1,
                         sample_folds = 2, cv_folds = 2,
                         silent = TRUE)
  expect_false(5 %in% fit_nyt4$cell_info$group)
  ci_33_t4 <- fit_nyt4$cell_info[fit_nyt4$cell_info$group == 3 &
                                 fit_nyt4$cell_info$time == 3, ]
  ci_34_t4 <- fit_nyt4$cell_info[fit_nyt4$cell_info$group == 3 &
                                 fit_nyt4$cell_info$time == 4, ]
  expect_equal(ci_33_t4$n_control, 2L * n_per)
  expect_equal(ci_34_t4$n_control, n_per)

  fit_nt4 <- ddml_attgt(y4, X, t = 1:4, G = G,
                        learners = list(what = ols),
                        control_group = "nevertreated",
                        anticipation = 1,
                        sample_folds = 2, cv_folds = 2,
                        silent = TRUE)
  expect_true(all(fit_nt4$cell_info$n_control == n_per))
})#TEST_THAT

test_that("ddml_attgt supports stratify = TRUE on cluster-constant G", {
  set.seed(77)
  n_cl <- 120
  G_cl <- rep(c(3, 4, Inf), each = n_cl / 3)
  cl_id <- rep(seq_len(n_cl), each = 4)
  n <- length(cl_id)
  G_const <- G_cl[cl_id]
  X <- matrix(rnorm(n * 2), n, 2)
  y <- matrix(rnorm(n * 4), n, 4)

  set.seed(88)
  fit_strat <- ddml_attgt(y, X, t = 1:4, G = G_const,
                          learners = list(what = ols),
                          cluster_variable = cl_id,
                          stratify = TRUE,
                          sample_folds = 3, cv_folds = 2,
                          silent = TRUE)
  expect_s3_class(fit_strat, "ddml_attgt")

  # Mixing 0 and Inf for never-treated units normalizes to one cohort
  G_0inf <- G_const
  nt_idx <- which(is.infinite(G_0inf))
  G_0inf[nt_idx[seq(1, length(nt_idx), by = 2)]] <- 0
  set.seed(88)
  fit_0inf <- ddml_attgt(y, X, t = 1:4, G = G_0inf,
                         learners = list(what = ols),
                         cluster_variable = cl_id,
                         stratify = TRUE,
                         sample_folds = 3, cv_folds = 2,
                         silent = TRUE)
  expect_equal(coef(fit_0inf), coef(fit_strat))

  G_mixed <- sample(c(3, 4, Inf), n, replace = TRUE)
  expect_error(
    ddml_attgt(y, X, t = 1:4, G = G_mixed,
               learners = list(what = ols),
               cluster_variable = cl_id,
               stratify = TRUE,
               sample_folds = 3, cv_folds = 2,
               silent = TRUE),
    "constant within clusters")

  # Skipped small cohort (G = 1, 2 clusters) does not trigger global CV error
  G_skip <- c(rep(1, 2), rep(3, 40), rep(Inf, 40))
  X_skip <- matrix(rnorm(length(G_skip) * 2), length(G_skip), 2)
  y_skip <- matrix(rnorm(length(G_skip) * 4), length(G_skip), 4)
  stack_learners <- list(list(what = ols),
                         list(what = ols, args = list(const = FALSE)))
  fit_skip <- suppressWarnings(
    ddml_attgt(y_skip, X_skip, t = 1:4, G = G_skip,
               learners = stack_learners,
               ensemble_type = "average",
               sample_folds = 2, cv_folds = 5,
               stratify = TRUE, silent = TRUE))
  expect_s3_class(fit_skip, "ddml_attgt")
})#TEST_THAT

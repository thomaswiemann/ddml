# Parallel Execution Tests =====================================================

test_that("parse_parallel handles NULL inputs", {
  res <- parse_parallel(NULL)
  expect_equal(res$num_cores, 1L)
  expect_null(res$export)
  expect_null(res$packages)
})#TEST_THAT

test_that("parse_parallel extracts list structures", {
  pl <- list(cores = 4, export = c("var1"), packages = c("utils"))
  res <- parse_parallel(pl)

  expect_equal(res$num_cores, 4L)
  expect_equal(res$export, "var1")
  expect_equal(res$packages, "utils")
})#TEST_THAT

test_that("parse_parallel catches malformed arguments", {
  expect_error(parse_parallel(4), "'parallel' must be a list or NULL")
  expect_error(parse_parallel(TRUE), "'parallel' must be a list or NULL")
  expect_error(with_parallel(0L, identity, parallel = 4),
               "'parallel' must be a list or NULL")
})#TEST_THAT

test_that("with_parallel handles sequential fast paths", {
  expect_equal(with_parallel(0L, identity, silent = TRUE), list())
  expect_equal(
    with_parallel(3L, function(i) i^2, parallel = NULL, silent = TRUE),
    list(1, 4, 9)
  )
  expect_equal(
    with_parallel(3L, function(i) i + 1L, parallel = list(cores = 1L),
                  silent = TRUE),
    list(2L, 3L, 4L)
  )
  expect_equal(
    with_parallel(1L, function(i) 42L, parallel = list(cores = 2L),
                  silent = TRUE),
    list(42L)
  )
})#TEST_THAT

test_that("with_parallel executes on PSOCK workers and configures environment", {
  skip_on_cran()
  skip_if_not_installed("parallel")

  assign(".ddml_par_test_val", 100L, envir = globalenv())
  on.exit(rm(".ddml_par_test_val", envir = globalenv()), add = TRUE)

  host_libs <- .libPaths()
  worker_fn <- function(i) {
    list(
      val = i + get(".ddml_par_test_val", envir = globalenv()),
      libs = .libPaths(),
      omp = Sys.getenv("OMP_NUM_THREADS"),
      ranger = Sys.getenv("R_RANGER_NUM_THREADS"),
      stats_attached = "package:stats" %in% search(),
      u = stats::runif(1L)
    )
  }#WORKER_FN

  res <- with_parallel(
    njobs = 4L,
    fun = worker_fn,
    parallel = list(
      cores = 2L,
      export = ".ddml_par_test_val",
      packages = "stats"
    ),
    silent = TRUE
  )

  expect_length(res, 4L)
  expect_equal(vapply(res, `[[`, integer(1L), "val"), 101:104)
  expect_equal(res[[1L]]$libs, host_libs)
  expect_equal(res[[1L]]$omp, "1")
  expect_equal(res[[1L]]$ranger, "1")
  expect_true(res[[1L]]$stats_attached)
  expect_false(identical(res[[1L]]$u, res[[2L]]$u))
})#TEST_THAT

test_that("with_parallel stops workers and falls back cleanly on setup error", {
  skip_on_cran()
  skip_if_not_installed("parallel")

  con_before <- nrow(showConnections())
  expect_warning(
    res <- with_parallel(
      njobs = 3L,
      fun = function(i) i * 10L,
      parallel = list(cores = 2L, packages = "ddml_nonexistent_pkg_xyz"),
      silent = TRUE
    ),
    "Parallel setup failed"
  )
  con_after <- nrow(showConnections())

  expect_equal(res, list(10L, 20L, 30L))
  expect_equal(con_after, con_before)
})#TEST_THAT

# Parallel Execution ===========================================================

setup_parallel_cluster <- function(num_cores,
                                   parallel_export = NULL,
                                   parallel_packages = NULL) {
  cl <- parallel::makeCluster(num_cores, type = "PSOCK")
  ok <- FALSE
  on.exit(if (!ok) parallel::stopCluster(cl), add = TRUE)

  lib_paths <- .libPaths()
  parallel::clusterCall(cl, function(lp) {
    .libPaths(lp, include.site = FALSE)
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      R_RANGER_NUM_THREADS = "1"
    )
    library("ddml", character.only = TRUE)
    NULL
  }, lib_paths)#CLUSTERCALL

  if (!is.null(parallel_export)) {
    parallel::clusterExport(cl, varlist = parallel_export,
                            envir = globalenv())
  }#IF
  if (!is.null(parallel_packages)) {
    for (pkg in parallel_packages) {
      parallel::clusterCall(cl, library, pkg, character.only = TRUE)
    }#FOR
  }#IF

  # L'Ecuyer-CMRG streams across workers
  parallel::clusterSetRNGStream(cl)
  ok <- TRUE
  cl
}#SETUP_PARALLEL_CLUSTER

parse_parallel <- function(parallel) {
  if (is.null(parallel)) {
    return(list(num_cores = 1L, export = NULL, packages = NULL))
  }#IF
  if (!is.list(parallel)) {
    stop("'parallel' must be a list or NULL.", call. = FALSE)
  }#IF
  list(
    num_cores = if (!is.null(parallel$cores)) as.integer(parallel$cores) else 1L,
    export = parallel$export,
    packages = parallel$packages
  )
}#PARSE_PARALLEL

#' Evaluate Independent Jobs Across Optional PSOCK Workers
#'
#' Evaluates \code{fun(i)} for \code{i = 1, ..., njobs} sequentially or across
#' a temporary PSOCK cluster configured by \code{parallel}, with progress
#' reporting controlled by \code{silent}. Intended for \pkg{ddml} and companion
#' packages.
#'
#' @param njobs Non-negative integer giving the number of jobs.
#' @param fun Function of a single integer index in \code{seq_len(njobs)}.
#' @param parallel Optional list \code{list(cores = ..., export = ...,
#'     packages = ...)} or \code{NULL}.
#' @param silent Logical; if \code{TRUE}, suppresses the \pkg{pbapply} progress
#'     bar.
#'
#' @return A list of length \code{njobs} containing \code{fun(i)}.
#'
#' @export
with_parallel <- function(njobs, fun, parallel = NULL, silent = FALSE) {
  njobs <- as.integer(njobs)
  p <- parse_parallel(parallel)
  if (njobs <= 0L) return(list())

  cl <- NULL
  if (p$num_cores > 1L && njobs > 1L &&
      requireNamespace("parallel", quietly = TRUE)) {
    ncores <- min(p$num_cores, njobs)
    cl <- tryCatch(
      setup_parallel_cluster(ncores, p$export, p$packages),
      error = function(e) {
        warning("Parallel setup failed: ", conditionMessage(e),
                ". Falling back to sequential.", call. = FALSE)
        NULL
      })#TRYCATCH
  }#IF
  on.exit({
    if (!is.null(cl)) parallel::stopCluster(cl)
  }, add = TRUE)#ON.EXIT

  if (silent) {
    op <- pbapply::pboptions(type = "none")
    on.exit(pbapply::pboptions(op), add = TRUE)
  }#IF
  pbapply::pblapply(seq_len(njobs), fun, cl = cl)
}#WITH_PARALLEL

info_msg <- function(..., silent = FALSE) {
  if (!silent) message(...)
}#INFO_MSG

#!/usr/bin/env Rscript
# Precompile vignettes that depend on external packages, large data,
# or long-running computations.
#
# Usage (from package root):
#   Rscript vignettes/precompile.R              # knit all vignettes
#   Rscript vignettes/precompile.R sparse did   # knit selected only

library(knitr)
set.seed(54321)

VIGNETTES <- list(
  list(name = "ddml",
       src  = "vignettes/ddml.Rmd.txt",
       out  = "vignettes/ddml.Rmd",
       deps = "ddml"),
  list(name = "example_BLP95",
       src  = "vignettes/articles/example_BLP95.Rmd.txt",
       out  = "vignettes/articles/example_BLP95.Rmd",
       deps = c("ddml", "AER", "hdm")),
  list(name = "example_401k",
       src  = "vignettes/articles/example_401k.Rmd.txt",
       out  = "vignettes/articles/example_401k.Rmd",
       deps = "ddml"),
  list(name = "sparse",
       src  = "vignettes/articles/sparse.Rmd.txt",
       out  = "vignettes/articles/sparse.Rmd",
       deps = c("ddml", "Matrix")),
  list(name = "stacking",
       src  = "vignettes/articles/stacking.Rmd.txt",
       out  = "vignettes/articles/stacking.Rmd",
       deps = "ddml"),
  list(name = "new_ml_wrapper",
       src  = "vignettes/articles/new_ml_wrapper.Rmd.txt",
       out  = "vignettes/articles/new_ml_wrapper.Rmd",
       deps = c("ddml", "gbm", "torch")),
  list(name = "did",
       src  = "vignettes/articles/did.Rmd.txt",
       out  = "vignettes/articles/did.Rmd",
       deps = c("ddml", "did")),
  list(name = "stacking_diagnostics",
       src  = "vignettes/articles/stacking_diagnostics.Rmd.txt",
       out  = "vignettes/articles/stacking_diagnostics.Rmd",
       deps = "ddml"),
  list(name = "modelsummary_integration",
       src  = "vignettes/articles/modelsummary_integration.Rmd.txt",
       out  = "vignettes/articles/modelsummary_integration.Rmd",
       deps = c("ddml", "broom", "modelsummary", "tinytable")),
  list(name = "repeated_resampling",
       src  = "vignettes/articles/repeated_resampling.Rmd.txt",
       out  = "vignettes/articles/repeated_resampling.Rmd",
       deps = "ddml"),
  list(name = "neyman_orthogonality",
       src  = "vignettes/articles/neyman_orthogonality.Rmd.txt",
       out  = "vignettes/articles/neyman_orthogonality.Rmd",
       deps = c("ddml", "sandwich", "lmtest"))
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0L) {
  VIGNETTES <- Filter(function(v) v$name %in% args, VIGNETTES)
  if (length(VIGNETTES) == 0L) {
    known <- vapply(VIGNETTES, `[[`, character(1L), "name")
    stop("No matching vignettes. Known names: ",
         paste(known, collapse = ", "))
  }#IF
}#IF

message("=== Precompiling ", length(VIGNETTES), " vignette(s) ===\n")

for (v in VIGNETTES) {
  missing <- vapply(v$deps, function(pkg) {
    if (pkg == "torch") {
      !(requireNamespace("torch", quietly = TRUE) &&
          torch::torch_is_installed())
    } else {
      !requireNamespace(pkg, quietly = TRUE)
    }#IFELSE
  }, logical(1L))#VAPPLY
  if (any(missing)) {
    message("[SKIP] ", v$name, " -- missing: ",
            paste(v$deps[missing], collapse = ", "))
    next
  }#IF

  if (!file.exists(v$src)) {
    message("[SKIP] ", v$name, " -- source not found: ", v$src)
    next
  }#IF

  message("[KNIT] ", v$name, " (", v$src, " -> ", v$out, ")")
  t0 <- proc.time()

  opts_chunk$restore()
  opts_chunk$set(error = FALSE)

  old_wd <- setwd(dirname(v$src))
  tryCatch(
    knit(basename(v$src), basename(v$out)),
    finally = setwd(old_wd))

  err_lines <- grep("^#> Error", readLines(v$out, warn = FALSE), value = TRUE)
  if (length(err_lines) > 0L) {
    stop("Knitted output for ", v$name, " contains error lines:\n",
         paste(err_lines, collapse = "\n"))
  }#IF

  elapsed <- (proc.time() - t0)[["elapsed"]]
  message("       done in ", round(elapsed, 1L), "s\n")
}#FOR

message("=== Session info ===")
print(utils::sessionInfo())

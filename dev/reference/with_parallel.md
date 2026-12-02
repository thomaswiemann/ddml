# Evaluate Independent Jobs Across Optional PSOCK Workers

Evaluates `fun(i)` for `i = 1, ..., njobs` sequentially or across a
temporary PSOCK cluster configured by `parallel`, with progress
reporting controlled by `silent`. Intended for ddml and companion
packages.

## Usage

``` r
with_parallel(njobs, fun, parallel = NULL, silent = FALSE)
```

## Arguments

- njobs:

  Non-negative integer giving the number of jobs.

- fun:

  Function of a single integer index in `seq_len(njobs)`.

- parallel:

  Optional list `list(cores = ..., export = ..., packages = ...)` or
  `NULL`.

- silent:

  Logical; if `TRUE`, suppresses the pbapply progress bar.

## Value

A list of length `njobs` containing `fun(i)`.

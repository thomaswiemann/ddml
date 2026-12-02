# Constructing a User-Provided Base Learner

## Introduction

This article illustrates how to write custom base learners for `ddml`. A
base learner requires two components:

1.  An estimation function taking named arguments `y` and `X` and
    returning a fitted model object with an S3 class.
2.  A `predict` method for that S3 class taking `object` and `newdata`
    and returning a numeric vector (or matrix) of predictions on the
    scale of `y`.

We illustrate both requirements with two examples on the included random
subsample of 5,000 observations from Angrist & Evans (1998) (see
[`?AE98`](https://thomaswiemann.com/ddml/dev/reference/AE98.md)):

1.  A lightweight wrapper around `gbm::gbm.fit()` for generalized
    boosted regression.
2.  A feed-forward neural network wrapper built with
    [`torch`](https://CRAN.R-project.org/package=torch).

``` r

library(ddml)
set.seed(75039)

y <- AE98[, "worked"]
D <- AE98[, "morekids"]
Z <- AE98[, "samesex"]
X <- AE98[, c("age", "agefst", "black", "hisp", "othrace", "educ")]
```

## A Wrapper for `gbm::gbm.fit()`

We first write an estimation function taking `y` and `X`, forwarding
tuning arguments via `...` to `gbm::gbm.fit()`, and prepending a custom
`"mdl_gbm"` S3 class:

``` r

library(gbm)

mdl_gbm <- function(y, X, ...) {
  gbm_fit <- gbm.fit(x = X, y = y, ...)
  class(gbm_fit) <- c("mdl_gbm", class(gbm_fit))
  gbm_fit
}#MDL_GBM
```

Because `gbm::predict.gbm()` defaults to link-scale predictions rather
than response-scale probabilities (see `?gbm::predict.gbm`), we define
`predict.mdl_gbm()` to request `type = "response"` at `object$n.trees`:

``` r

predict.mdl_gbm <- function(object, newdata, ...) {
  class(object) <- class(object)[-1]
  predict(object, newdata, type = "response", n.trees = object$n.trees)
}#PREDICT.MDL_GBM
```

Before passing the wrapper to `ddml`, verify the class of the fitted
object and its predictions:

``` r

gbm_fit <- mdl_gbm(y, X,
                   distribution = "bernoulli",
                   n.trees = 500,
                   interaction.depth = 4,
                   verbose = FALSE)
fitted_values <- predict(gbm_fit, X)
class(gbm_fit)
#> [1] "mdl_gbm" "gbm"
class(fitted_values)
#> [1] "numeric"
```

We can now pass `mdl_gbm` to
[`ddml_late()`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md)
like any built-in learner:

``` r

learner_gbm <- list(what = mdl_gbm,
                    args = list(distribution = "bernoulli",
                                n.trees = 500,
                                interaction.depth = 4,
                                verbose = FALSE))

late_fit_gbm <- ddml_late(y, D, Z, X,
                          learners = learner_gbm,
                          sample_folds = 5,
                          stratify = TRUE,
                          silent = TRUE)
summary(late_fit_gbm)
#> DDML estimation: Local Average Treatment Effect 
#> Obs: 5000   Folds: 5
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.251      0.198   -1.27      0.2
```

## A Wrapper for Neural Networks Based on `torch`

We next construct a feed-forward neural network wrapper using
[`torch`](https://torch.mlverse.org/).

``` r

library(torch)
torch_manual_seed(75039)
```

Training a neural network involves four steps inside the estimation
wrapper:

1.  Standardizing `y` and `X` using training-fold moments so gradient
    updates are well-scaled, and storing those moments for out-of-sample
    prediction.
2.  Constructing a feed-forward ReLU network via `nn_sequential()`.
3.  Fitting network weights by mini-batch Adam with optional
    validation-loss early stopping.
4.  Returning the trained `nn_module` and standardization moments in an
    S3 `"mdl_torch"` list.

``` r

mdl_torch <- function(y, X,
                      units = 16, nhidden = 1,
                      lr = 1e-2, epochs = 50,
                      batch_size = min(512L, length(y)),
                      validation_split = 0.1,
                      patience = 10L,
                      threads = 1L) {
  torch_set_num_threads(threads)
  X <- as.matrix(X)
  nobs <- nrow(X)

  # Standardize outcome and features on the training sample
  mean_y <- mean(y)
  sd_y <- max(sd(y), 1e-6)
  mean_X <- colMeans(X)
  sd_X <- pmax(apply(X, 2, sd), 1e-3)
  y_std <- (y - mean_y) / sd_y
  X_std <- scale(X, center = mean_X, scale = sd_X)

  # Optional validation split for early stopping
  n_val <- floor(nobs * validation_split)
  if (n_val > 0L) {
    val_idx <- sample.int(nobs, n_val)
    train_idx <- setdiff(seq_len(nobs), val_idx)
    x_val <- torch_tensor(X_std[val_idx, , drop = FALSE], dtype = torch_float())
    y_val <- torch_tensor(matrix(y_std[val_idx], ncol = 1), dtype = torch_float())
  } else {
    train_idx <- seq_len(nobs)
  }#IFELSE
  x_trn <- torch_tensor(X_std[train_idx, , drop = FALSE], dtype = torch_float())
  y_trn <- torch_tensor(matrix(y_std[train_idx], ncol = 1), dtype = torch_float())
  n_trn <- length(train_idx)

  # Feed-forward ReLU architecture
  layers <- list(nn_linear(ncol(X), units), nn_relu())
  if (nhidden > 1L) {
    for (k in seq_len(nhidden - 1L)) {
      layers <- c(layers, list(nn_linear(units, units), nn_relu()))
    }#FOR
  }#IF
  layers <- c(layers, list(nn_linear(units, 1L)))
  net <- do.call(nn_sequential, layers)

  optimizer <- optim_adam(net$parameters, lr = lr)
  best_loss <- Inf
  best_state <- NULL
  wait <- 0L

  for (epoch in seq_len(epochs)) {
    net$train()
    perm <- sample.int(n_trn)
    n_batches <- ceiling(n_trn / batch_size)
    for (b in seq_len(n_batches)) {
      idx <- perm[((b - 1L) * batch_size + 1L):min(b * batch_size, n_trn)]
      optimizer$zero_grad()
      loss <- nnf_mse_loss(net(x_trn[idx, , drop = FALSE]),
                           y_trn[idx, , drop = FALSE])
      loss$backward()
      optimizer$step()
    }#FOR

    if (n_val > 0L) {
      net$eval()
      with_no_grad({
        val_loss <- as.numeric(nnf_mse_loss(net(x_val), y_val))
      })#WITH_NO_GRAD
      if (val_loss < best_loss - 1e-6) {
        best_loss <- val_loss
        best_state <- lapply(net$state_dict(), function(t) t$clone())
        wait <- 0L
      } else {
        wait <- wait + 1L
        if (wait >= patience) break
      }#IFELSE
    }#IF
  }#FOR

  if (!is.null(best_state)) net$load_state_dict(best_state)
  net$eval()

  structure(
    list(model = net, mean_y = mean_y, sd_y = sd_y,
         mean_X = mean_X, sd_X = sd_X),
    class = "mdl_torch")
}#MDL_TORCH
```

The corresponding `predict.mdl_torch()` method standardizes `newdata`
with the stored training-fold moments, evaluates the network under
`with_no_grad()`, and maps predictions back to the scale of `y`:

``` r

predict.mdl_torch <- function(object, newdata, ...) {
  X_std <- scale(as.matrix(newdata),
                 center = object$mean_X,
                 scale = object$sd_X)
  x_new <- torch_tensor(X_std, dtype = torch_float())
  object$model$eval()
  with_no_grad({
    fitted <- as.numeric(object$model(x_new))
  })#WITH_NO_GRAD
  object$sd_y * fitted + object$mean_y
}#PREDICT.MDL_TORCH
```

We can now estimate
[`ddml_late()`](https://thomaswiemann.com/ddml/dev/reference/ddml_late.md)
with `mdl_torch` (or combine `mdl_gbm`, `mdl_torch`, and linear learners
in a short-stacked ensemble):

``` r

learner_torch <- list(what = mdl_torch,
                      args = list(units = 16, nhidden = 1,
                                  epochs = 50, lr = 1e-2,
                                  validation_split = 0.1,
                                  patience = 10L))

late_fit_torch <- ddml_late(y, D, Z, X,
                            learners = learner_torch,
                            sample_folds = 5,
                            stratify = TRUE,
                            silent = TRUE)
summary(late_fit_torch)
#> DDML estimation: Local Average Treatment Effect 
#> Obs: 5000   Folds: 5
#> 
#>      Estimate Std. Error z value Pr(>|z|)
#> LATE   -0.206      0.186   -1.11     0.27
```

## References

Angrist J, Evans W (1998). “Children and Their Parents’ Labor Supply:
Evidence from Exogenous Variation in Family Size.” *American Economic
Review*, 88(3), 450-477.

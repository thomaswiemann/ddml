#' Difference-in-Differences Aggregation Weights for lincom
#'
#' @description Constructs aggregation weights and weight
#'     influence functions for group-time average treatment
#'     effects from \code{\link{ddml_attgt}}, for direct use in
#'     \code{\link{lincom}}.
#'
#' @details Let \eqn{n} denote the sample size, \eqn{G_i} unit
#'     \eqn{i}'s first treatment period (\code{0} or \code{Inf}
#'     if never treated), \eqn{\mathcal{T}} the set of observed
#'     time periods, and \eqn{\theta^{(g,t)}_0} the GT-ATTs from
#'     \code{\link{ddml_attgt}} across \eqn{C} estimated cells
#'     indexed by \eqn{c \in \{1, \ldots, C\}} with cohort
#'     \eqn{g_c} and period \eqn{t_c}. Write
#'     \eqn{\pi^g = \Pr(G_i = g)} for the population share of
#'     cohort \eqn{g}. \code{"group"}, \code{"calendar"}, and
#'     \code{"simple"} aggregate over post-treatment cells
#'     (\eqn{t \ge g}), while \code{"dynamic"} aggregates by
#'     event time \eqn{e = t - g} across both pre- and
#'     post-treatment cells.
#'
#' \strong{Dynamic} (\code{type = "dynamic"}): aggregates
#' by event time \eqn{e = t - g}. For each \eqn{e}:
#'
#' \deqn{\theta_0(e) = \sum_{g:\, g + e \in \mathcal{T}}
#'   \frac{\Pr(G_i = g)}{\sum_{g':\, g' + e \in \mathcal{T}}
#'   \Pr(G_i = g')}\, \theta^{(g,\, g+e)}_0.}
#'
#' \strong{Group} (\code{type = "group"}): aggregates by
#' cohort \eqn{g}. For each \eqn{g}:
#'
#' \deqn{\theta_0(g) = \frac{1}{|\mathcal{T}_g|}
#'   \sum_{t \in \mathcal{T}_g}
#'   \theta^{(g,t)}_0,}
#'
#' where \eqn{\mathcal{T}_g = \{t \in \mathcal{T} : t \ge g\}}
#' and the weights reduce to uniform within each cohort.
#'
#' \strong{Calendar} (\code{type = "calendar"}): aggregates
#' by time period \eqn{t}. For each \eqn{t}:
#'
#' \deqn{\theta_0(t) = \sum_{g:\, g \le t}
#'   \frac{\Pr(G_i = g)}{\sum_{g':\, g' \le t} \Pr(G_i = g')}\,
#'   \theta^{(g,t)}_0.}
#'
#' \strong{Simple} (\code{type = "simple"}): a single
#' weighted average across all post-treatment cells:
#'
#' \deqn{\theta_0^{\textrm{ATT}} = \sum_{(g,t):\, t \ge g}
#'   \frac{\Pr(G_i = g)}{\sum_{(g',t'):\, t' \ge g'}
#'   \Pr(G_i = g')}\, \theta^{(g,t)}_0.}
#'
#' \strong{Weight influence functions.} Let \eqn{q} denote the
#' number of aggregated target parameters. For column
#' \eqn{k \in \{1, \ldots, q\}} with active cell index set
#' \eqn{\mathcal{K}_k \subseteq \{1, \ldots, C\}} (the cells
#' receiving nonzero weight in column \eqn{k}), define
#' \eqn{\hat\pi^g = \frac{1}{n}\sum_{i=1}^{n} \mathbf{1}\{G_i = g\}},
#' \eqn{b_{i,c} = \mathbf{1}\{G_i = g_c\}} for
#' \eqn{c \in \mathcal{K}_k},
#' \eqn{a_{i,k} = \sum_{c' \in \mathcal{K}_k} b_{i,c'}}, and
#' \eqn{\hat{S}_k = \sum_{c' \in \mathcal{K}_k} \hat\pi^{g_{c'}}
#' = \frac{1}{n}\sum_{i=1}^{n} a_{i,k}}. The estimated weight
#' \eqn{\hat{R}_{c,k} = \hat\pi^{g_c} / \hat{S}_k} solves
#' \eqn{\frac{1}{n}\sum_{i=1}^{n}(b_{i,c} - a_{i,k} R_{c,k}) = 0},
#' yielding the influence function (\code{inf_func_R})
#'
#' \deqn{\hat\Psi_{R,i,c,k}
#'   = \frac{b_{i,c} - a_{i,k}\,\hat{R}_{c,k}}{\hat{S}_k}.}
#'
#' Single-cohort aggregations (such as \code{type = "group"})
#' have deterministic uniform weights with zero
#' \code{inf_func_R}.
#'
#' @param fit A \code{ddml_attgt} or \code{ddml_rep} object
#'     whose underlying fits are \code{ddml_attgt}.
#' @param type Aggregation type: \code{"dynamic"} (default),
#'     \code{"group"}, \code{"simple"}, or \code{"calendar"}.
#' @param min_e,max_e Event-time range filter (dynamic only).
#'     Cells with event time outside \code{[min_e, max_e]}
#'     are excluded.
#'
#' @return A list (passable directly to \code{\link{lincom}})
#'     with elements:
#' \describe{
#'   \item{\code{R}}{A \eqn{(C \times q)}{C x q} estimated
#'       contrast matrix \eqn{\hat{R}}, where \eqn{C} is the
#'       number of GT cells.}
#'   \item{\code{inf_func_R}}{An \eqn{(n \times C \times q)}{n x C x q}
#'       array of influence functions \eqn{\hat\Psi_{R,i}} for
#'       \eqn{\hat{R}}. Slice \code{[,,k]} contains the
#'       influence functions for column \eqn{k}.}
#'   \item{\code{dfbeta_R}}{An \eqn{(n \times C \times q)}{n x C x q}
#'       array of leave-one-out weight changes propagated by
#'       \code{\link{lincom}} when \code{type = "HC3"} is requested
#'       (see \code{\link{hatvalues.ral}}).}
#'   \item{\code{labels}}{Character vector of length
#'       \eqn{q} naming the aggregated quantities.}
#' }
#'
#' @seealso \code{\link{lincom}}
#'
#' @examples
#' \donttest{
#' set.seed(42)
#' n <- 200; T_ <- 4
#' X <- matrix(rnorm(n * 2), n, 2)
#' G <- sample(c(3, 4, Inf), n, replace = TRUE,
#'             prob = c(0.3, 0.3, 0.4))
#' y <- matrix(rnorm(n * T_), n, T_)
#' fit <- ddml_attgt(y, X, t = 1:T_, G = G,
#'                 learners = list(what = ols),
#'                 sample_folds = 2,
#'                 stratify = TRUE,
#'                 silent = TRUE)
#' w <- lincom_weights_did(fit, type = "dynamic")
#' dyn <- lincom(fit, w)
#' summary(dyn)
#' }
#'
#' @references
#' Callaway B, Sant'Anna P H C (2021). "Difference-in-Differences
#' with multiple time periods." Journal of Econometrics,
#' 225(2), 200-230.
#'
#' @export
lincom_weights_did <- function(fit,
                         type = c("dynamic", "group",
                                  "simple", "calendar"),
                         min_e = -Inf, max_e = Inf) {
  type <- match.arg(type)
  ref <- if (inherits(fit, "ddml_rep")) {
    fit[[1]]
  } else {
    fit
  }#IFELSE
  if (!inherits(ref, "ddml_attgt")) {
    stop("'fit' must be a ddml_attgt or ddml_rep object.", call. = FALSE)
  }#IF

  cell_info <- ref$cell_info
  group <- cell_info$group
  time  <- cell_info$time
  C     <- length(group)
  G     <- ref$G
  n     <- ref$nobs

  # Group probabilities
  glist <- sort(unique(group))
  pg_by_group <- vapply(glist, function(g) mean(G == g), numeric(1))
  pg <- pg_by_group[match(group, glist)]

  # Post-treatment cells
  post <- which(group <= time)

  # Build aggregation groups
  if (type == "dynamic") {
    et <- time - group
    all_et <- sort(unique(et))
    all_et <- all_et[all_et >= min_e & all_et <= max_e]
    agg <- lapply(all_et, function(e) {
      list(keepers = which(et == e), label = paste0("e=", e))
    })#LAPPLY
  } else if (type == "group") {
    agg <- lapply(glist, function(g) {
      list(keepers = which(group == g & seq_len(C) %in% post),
           label = paste0("g=", g))
    })#LAPPLY
  } else if (type == "calendar") {
    tlist <- sort(unique(time[post]))
    agg <- lapply(tlist, function(t1) {
      list(keepers = which(time == t1 & seq_len(C) %in% post),
           label = paste0("t=", t1))
    })#LAPPLY
  } else {
    agg <- list(list(keepers = post, label = "ATT"))
  }#IFELSE

  q <- length(agg)
  labels <- vapply(agg, `[[`, character(1), "label")
  R <- matrix(0, C, q)
  inf_func_R <- array(0, dim = c(n, C, q))
  dfbeta_R <- array(0, dim = c(n, C, q))

  cl <- ref$cluster_variable
  clustered <- !is.null(cl) && length(unique(cl)) < n
  if (clustered) {
    cl_idx <- match(cl, unique(cl))
  }#IF

  for (k in seq_len(q)) {
    keepers <- agg[[k]]$keepers
    if (length(keepers) == 0L) next  # reference period
    S <- sum(pg[keepers])
    w_norm <- pg[keepers] / S
    R[keepers, k] <- w_norm

    # Single-cohort aggregations have deterministic uniform weights
    if (length(unique(group[keepers])) <= 1L) next

    # Weight IF and exact leave-one-(cluster)-out perturbation
    b_mat <- vapply(keepers, function(kk) as.numeric(G == group[kk]),
                    numeric(n))#VAPPLY
    if (!is.matrix(b_mat)) b_mat <- matrix(b_mat, nrow = n)
    a_k <- rowSums(b_mat)
    wif_k <- (b_mat - outer(a_k, w_norm)) / S

    h_k <- if (clustered) {
      a_cl <- as.vector(rowsum(a_k, cl_idx, reorder = TRUE))
      a_cl[cl_idx] / (n * S)
    } else {
      a_k / (n * S)
    }#IFELSE
    denom_k <- 1 - h_k
    denom_k[abs(denom_k) <= .Machine$double.eps] <- NA_real_
    wdfb_k <- (wif_k / n) / denom_k

    for (j in seq_along(keepers)) {
      inf_func_R[, keepers[j], k] <- wif_k[, j]
      dfbeta_R[, keepers[j], k] <- wdfb_k[, j]
    }#FOR
  }#FOR

  colnames(R) <- labels
  list(R = R, inf_func_R = inf_func_R, dfbeta_R = dfbeta_R, labels = labels)
}#LINCOM_WEIGHTS_DID

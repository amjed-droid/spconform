#' Spatial Gaussian Kernel Proximity Weights
#'
#' Computes Gaussian-kernel spatial weights between a target location and a
#' set of reference locations.
#'
#' @param s0 A numeric vector (or 1-row matrix) giving the coordinates of the
#'   target (prediction) location.
#' @param s A numeric matrix of coordinates (one row per observation) for the
#'   reference (calibration) set.
#' @param bandwidth Positive numeric bandwidth of the Gaussian kernel. If
#'   \code{NULL} (default), the bandwidth is chosen automatically as the
#'   median pairwise distance among \code{s}. This is a deliberately
#'   wide, scale-only default (not a Silverman rule and not
#'   coverage-optimal); with more than 1000 reference points it is
#'   computed from a deterministic evenly spaced subsample of 1000 rows
#'   so memory stays bounded. See \code{\link{select_bandwidth}}.
#' @param t0 Optional numeric scalar: time index of the target observation,
#'   for spatio-temporal weighting. If supplied, \code{t} must be supplied too.
#' @param t Optional numeric vector: time indices for the reference set,
#'   same length as \code{nrow(s)}.
#' @param temporal_bandwidth Positive numeric bandwidth for the temporal
#'   kernel; only used if \code{t0}/\code{t} are supplied. Defaults to the
#'   spatial bandwidth logic applied to \code{t}.
#'
#' @return A numeric vector of weights (not necessarily summing to one),
#'   one per row of \code{s}, giving higher weight to reference points that
#'   are spatially (and, if requested, temporally) closer to \code{s0}.
#'
#' @details Weights are computed as
#'   \deqn{w_i = \exp(-\|s_0 - s_i\|^2 / (2 h^2))}
#'   for the spatial-only case, and multiplied by an analogous temporal
#'   kernel term when \code{t0}/\code{t} are provided. This is the core
#'   device used to relax the exchangeability assumption required by
#'   standard conformal prediction: observations located near the point to
#'   be predicted contribute more to the calibration of the prediction
#'   interval than distant ones (Mao, Martin and Reich, 2024).
#'
#' @references
#' Mao, H., Martin, R., and Reich, B. J. (2024). Valid Model-Free
#' Spatial Prediction. \emph{Journal of the American Statistical
#' Association}. \doi{10.1080/01621459.2022.2147531}.
#'
#' @examples
#' set.seed(1)
#' s <- matrix(runif(20), ncol = 2)
#' s0 <- c(0.5, 0.5)
#' w <- spatial_kernel_weights(s0, s)
#' round(w, 3)
#'
#' @export
spatial_kernel_weights <- function(s0, s, bandwidth = NULL,
                                    t0 = NULL, t = NULL,
                                    temporal_bandwidth = NULL) {
  if (!is.numeric(s) && !is.matrix(s)) {
    stop("'s' must be a numeric matrix of coordinates.", call. = FALSE)
  }
  s <- as.matrix(s)
  if (!is.numeric(s) || nrow(s) < 1L || ncol(s) < 1L ||
      any(!is.finite(s))) {
    stop("'s' must be a non-empty numeric matrix of finite coordinates.",
         call. = FALSE)
  }
  if (!is.numeric(s0) || any(!is.finite(s0))) {
    stop("'s0' must be a numeric vector of finite coordinates.",
         call. = FALSE)
  }
  s0 <- as.numeric(s0)
  if (length(s0) != ncol(s)) {
    stop("'s0' must have the same number of coordinates as columns in 's'.",
         call. = FALSE)
  }

  if (!is.null(bandwidth)) check_scalar(bandwidth, "bandwidth", lower = 0, open_lower = TRUE)
  if (!is.null(temporal_bandwidth)) {
    check_scalar(temporal_bandwidth, "temporal_bandwidth", lower = 0, open_lower = TRUE)
  }
  d <- sqrt(rowSums(sweep(s, 2, s0, "-")^2))

  if (is.null(bandwidth)) {
    # Bound the O(n^2) pairwise-distance computation: subsample
    # deterministically (no RNG use) above 1000 reference points.
    ref <- if (nrow(s) > 1000L) {
      s[unique(round(seq(1, nrow(s), length.out = 1000))), , drop = FALSE]
    } else {
      s
    }
    pd <- stats::dist(ref)
    bandwidth <- stats::median(pd)
    if (!is.finite(bandwidth) || bandwidth <= 0) bandwidth <- 1
  }

  w <- exp(-(d^2) / (2 * bandwidth^2))

  if (!is.null(t0) || !is.null(t)) {
    if (is.null(t0) || is.null(t)) {
      stop("Both 't0' and 't' must be supplied for spatio-temporal weighting.")
    }
    if (!is.numeric(t0) || length(t0) != 1L || !is.finite(t0)) {
      stop("'t0' must be a single finite numeric value.", call. = FALSE)
    }
    if (!is.numeric(t) || any(!is.finite(t))) {
      stop("'t' must be a numeric vector of finite values.", call. = FALSE)
    }
    if (length(t) != nrow(s)) {
      stop("'t' must have length equal to nrow(s).", call. = FALSE)
    }
    if (is.null(temporal_bandwidth)) {
      # Median pairwise |t_i - t_j|, subsampled deterministically
      # above 1000 points to bound the O(n^2) outer product.
      t_ref <- if (length(t) > 1000L) {
        t[unique(round(seq(1, length(t), length.out = 1000)))]
      } else {
        t
      }
      td <- abs(outer(t_ref, t_ref, "-"))
      temporal_bandwidth <- stats::median(td[upper.tri(td)])
      if (!is.finite(temporal_bandwidth) || temporal_bandwidth <= 0) {
        temporal_bandwidth <- 1
      }
    }
    wt <- exp(-((t - t0)^2) / (2 * temporal_bandwidth^2))
    w <- w * wt
  }

  w
}

#' Areal (Lattice) Graph Distance Proximity Weights
#'
#' Computes neighbourhood-based weights for areal (lattice) data based on
#' shortest-path graph distances.
#'
#' @param i0 Integer index of the target (unobserved / held-out) areal unit.
#' @param adjacency A square adjacency matrix describing the
#'   neighbourhood structure of the areal units (e.g. a spatial
#'   contiguity matrix). Row/column \code{i0} corresponds to the target
#'   unit. Only the presence of an edge matters: non-zero entries are
#'   binarised, so supplied edge weights are \emph{not} used as weights
#'   (weights come from graph-hop distance and \code{decay} only).
#'   Negative or missing entries are rejected. If the matrix is not
#'   symmetric it is symmetrised by union (an edge listed in either
#'   direction counts) with a warning, so transposing the input cannot
#'   silently change the result.
#' @param decay Numeric decay rate applied to graph distance (number of hops)
#'   from \code{i0}; larger values down-weight distant neighbours more
#'   aggressively. Defaults to 1.
#'
#' @return A numeric vector of length \code{nrow(adjacency)} with weights
#'   based on graph distance from \code{i0} (self-weight is 0, i.e. the
#'   target unit is excluded from its own calibration set).
#'
#' @export
areal_neighbor_weights <- function(i0, adjacency, decay = 1) {
  check_scalar(decay, "decay", lower = 0, open_lower = TRUE)
  if (!is.matrix(adjacency) || !is.numeric(adjacency)) {
    stop("'adjacency' must be a numeric square matrix.", call. = FALSE)
  }
  n <- nrow(adjacency)
  if (n < 1L || n != ncol(adjacency)) {
    stop("'adjacency' must be a square matrix.", call. = FALSE)
  }
  if (anyNA(adjacency) || any(!is.finite(adjacency))) {
    stop("'adjacency' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (any(adjacency < 0)) {
    stop("'adjacency' must not contain negative values.", call. = FALSE)
  }
  i0 <- check_positive_integer(i0, "i0")
  if (i0 > n) stop("'i0' out of range.", call. = FALSE)

  adj_bin <- (adjacency != 0) * 1
  diag(adj_bin) <- 0
  if (!isTRUE(all.equal(adj_bin, t(adj_bin), check.attributes = FALSE))) {
    warning(paste0("'adjacency' is not symmetric; symmetrising by union ",
                   "(an edge listed in either direction counts)."),
            call. = FALSE)
    adj_bin <- pmax(adj_bin, t(adj_bin))
    diag(adj_bin) <- 0
  }

  dist_hops <- rep(Inf, n)
  dist_hops[i0] <- 0
  frontier <- i0
  hop <- 0
  visited <- rep(FALSE, n)
  visited[i0] <- TRUE
  while (length(frontier) > 0) {
    hop <- hop + 1
    nbrs <- which(colSums(adj_bin[frontier, , drop = FALSE] != 0) > 0)
    nbrs <- nbrs[!visited[nbrs]]
    if (length(nbrs) == 0) break
    dist_hops[nbrs] <- hop
    visited[nbrs] <- TRUE
    frontier <- nbrs
  }

  w <- exp(-decay * dist_hops)
  w[i0] <- 0
  w[!is.finite(w)] <- 0
  w
}

#' Weighted Conformal Quantile
#'
#' Computes the weighted conformal quantile of calibration
#' nonconformity scores. This is the single implementation used by
#' both the geostatistical and areal paths.
#'
#' @param scores Numeric vector of calibration nonconformity scores.
#' @param weights Non-negative numeric vector of calibration weights,
#'   same length as \code{scores}.
#' @param alpha Miscoverage level in (0, 1).
#' @param weighting Either \code{"local"} (default) or \code{"exact"}.
#'   \code{"local"} normalises the calibration weights and applies the
#'   finite-sample level correction
#'   \eqn{(1-\alpha)(n+1)/n}, where \eqn{n} is the number of scores
#'   actually supplied (so a \code{k_neighbors} subset is corrected
#'   with \eqn{k}, not the full calibration size). This is the
#'   practical local-calibration form. \code{"exact"} implements the
#'   weighted-exchangeability form of Tibshirani et al. (2019): the
#'   test point contributes mass \code{test_weight} at \eqn{+\infty},
#'   so the result is \code{Inf} when the calibration weights carry
#'   too little mass relative to the test point.
#' @param test_weight Non-negative weight of the test point, used only
#'   when \code{weighting = "exact"}. For kernel localisation weights
#'   this is the kernel evaluated at zero distance, i.e. 1.
#'
#' @return A single numeric value: the conformal quantile of
#'   \code{scores}, possibly \code{Inf} in exact mode. In local mode,
#'   if \eqn{(1-\alpha)(n+1)/n > 1} (the requested coverage is not
#'   attainable with \eqn{n} calibration scores) the largest score is
#'   returned with a warning rather than silently. If all weights are
#'   zero in local mode, uniform weights are used with a warning:
#'   that is global, not local, calibration.
#'
#' @references
#' Tibshirani, R. J., Barber, R. F., Candes, E. J., and Ramdas, A.
#' (2019). Conformal Prediction Under Covariate Shift.
#' \emph{Advances in Neural Information Processing Systems} 32.
#'
#' @examples
#' conformal_quantile(1:10, rep(1, 10), alpha = 0.1)
#' conformal_quantile(1:10, rep(1e-9, 10), alpha = 0.1,
#'                    weighting = "exact")
#'
#' @export
conformal_quantile <- function(scores, weights, alpha = 0.1,
                               weighting = c("local", "exact"),
                               test_weight = 1) {
  weighting <- match.arg(weighting)
  if (!is.numeric(scores) || !is.numeric(weights)) {
    stop("'scores' and 'weights' must be numeric vectors.", call. = FALSE)
  }
  scores <- as.numeric(scores)
  weights <- as.numeric(weights)
  if (length(scores) == 0L) stop("'scores' must not be empty.", call. = FALSE)
  if (length(weights) != length(scores)) {
    stop("'weights' must have the same length as 'scores'.", call. = FALSE)
  }
  if (any(!is.finite(scores))) {
    stop("'scores' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (any(!is.finite(weights))) {
    stop("'weights' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (any(weights < 0)) stop("'weights' must be non-negative.", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("'alpha' must be a single value in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(test_weight) || length(test_weight) != 1L ||
      !is.finite(test_weight) || test_weight < 0) {
    stop("'test_weight' must be a single finite non-negative value.",
         call. = FALSE)
  }

  ord <- order(scores)
  s_sorted <- scores[ord]
  w_sorted <- weights[ord]

  if (weighting == "exact") {
    total <- sum(w_sorted) + test_weight
    if (total <= 0) return(Inf)
    cw <- cumsum(w_sorted) / total
    idx <- which(cw >= 1 - alpha)[1]
    if (is.na(idx)) return(Inf)
    return(s_sorted[idx])
  }

  # Local form: guard against degenerate (all-zero) weights. This
  # happens when the bandwidth is far too small for the distances, so
  # every Gaussian weight underflows to zero; falling back to uniform
  # weights is global calibration and must not happen silently.
  if (sum(w_sorted) <= 0) {
    warning(paste0("All calibration weights are zero (bandwidth too ",
                   "small for these distances?); using uniform weights, ",
                   "i.e. global rather than local calibration."),
            call. = FALSE)
    w_sorted <- rep(1, length(w_sorted))
  }
  n <- length(s_sorted)
  q_level_raw <- (1 - alpha) * (n + 1) / n
  if (q_level_raw > 1) {
    warning(sprintf(
      paste0("Requested coverage 1 - alpha = %g is not attainable with ",
             "n = %d calibration scores (finite-sample level %g > 1); ",
             "returning the largest score. Use a larger calibration ",
             "set or a larger alpha."),
      1 - alpha, n, q_level_raw), call. = FALSE)
  }
  q_level <- min(1, q_level_raw)
  cw <- cumsum(w_sorted) / sum(w_sorted)
  idx <- which(cw >= q_level)[1]
  if (is.na(idx)) idx <- n
  s_sorted[idx]
}

# Internal validation helpers -------------------------------------------

check_scalar <- function(x, name, lower = NULL, upper = NULL,
                         open_lower = FALSE, open_upper = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    stop(sprintf("'%s' must be a single finite numeric value.", name),
         call. = FALSE)
  }
  if (!is.null(lower) && (if (open_lower) x <= lower else x < lower)) {
    stop(sprintf("'%s' must be %s %g.", name,
                 if (open_lower) "greater than" else "at least", lower),
         call. = FALSE)
  }
  if (!is.null(upper) && (if (open_upper) x >= upper else x > upper)) {
    stop(sprintf("'%s' must be %s %g.", name,
                 if (open_upper) "less than" else "at most", upper),
         call. = FALSE)
  }
  invisible(x)
}

check_positive_integer <- function(x, name) {
  check_scalar(x, name, lower = 0, open_lower = TRUE)
  if (x != floor(x) || x > .Machine$integer.max) {
    stop(sprintf("'%s' must be a positive integer no larger than %d.",
                 name, .Machine$integer.max), call. = FALSE)
  }
  invisible(as.integer(x))
}

validate_prediction <- function(pred, expected_length, context = "pred_fun") {
  if (!is.numeric(pred) || length(pred) != expected_length) {
    stop(sprintf(
      "'%s' must return a numeric vector of length %d (got length %d).",
      context, expected_length, length(pred)
    ), call. = FALSE)
  }
  if (anyNA(pred) || any(!is.finite(pred))) {
    stop(sprintf("'%s' returned missing or non-finite predictions.", context),
         call. = FALSE)
  }
  as.numeric(pred)
}

# Weighted quantile at an arbitrary probability level (internal).
# Used for the two endpoints of CV+ / jackknife+ intervals.
weighted_quantile_general <- function(values, weights, prob) {
  if (!is.numeric(values) || !is.numeric(weights) ||
      length(values) == 0L || length(weights) != length(values) ||
      any(!is.finite(values)) || any(!is.finite(weights)) ||
      any(weights < 0)) {
    stop(paste0("'values' and 'weights' must be finite numeric vectors ",
                "of equal non-zero length, with non-negative weights."),
         call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
      prob < 0 || prob > 1) {
    stop("'prob' must be a single value in [0, 1].", call. = FALSE)
  }
  ord <- order(values)
  v <- values[ord]; w <- weights[ord]
  if (sum(w) <= 0) {
    warning(paste0("All weights are zero; using uniform weights, i.e. ",
                   "global rather than local calibration."),
            call. = FALSE)
    w <- rep(1, length(w))
  }
  cw <- cumsum(w) / sum(w)
  idx <- which(cw >= prob)[1]
  if (is.na(idx)) idx <- length(v)
  v[idx]
}

# Exact binomial test of empirical coverage against the nominal level.
coverage_binom_test <- function(covered, alpha) {
  check_scalar(alpha, "alpha", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  if (!is.logical(covered) &&
      !(is.numeric(covered) && all(covered[!is.na(covered)] %in% c(0, 1)))) {
    stop("'covered' must be a logical vector (or 0/1 numeric).",
         call. = FALSE)
  }
  covered <- covered[!is.na(covered)]
  n <- length(covered)
  if (n == 0L) return(list(p_value = NA_real_, conf_int = c(NA_real_, NA_real_)))
  bt <- stats::binom.test(sum(covered), n, p = 1 - alpha)
  list(p_value = bt$p.value, conf_int = as.numeric(bt$conf.int))
}

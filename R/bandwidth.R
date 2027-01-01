#' Select the Spatial Kernel Bandwidth by Spatial-Block Validation
#'
#' Coverage of locally weighted conformal intervals is sensitive to the
#' kernel bandwidth under spatial heteroskedasticity. This helper
#' evaluates candidate bandwidths by holding out spatial blocks
#' (clusters of nearby locations), fitting with CV+ calibration on the
#' remaining blocks, and scoring held-out intervals by coverage and the
#' Winkler interval score.
#'
#' The comparison is paired and reproducible: the spatial blocks and the
#' internal CV+ folds are identical for every candidate. If \code{seed}
#' is \code{NULL}, a fixed internal seed (42) is used, so repeated calls
#' on the same data give the same result; the user's RNG state is
#' preserved either way.
#'
#' Limitations, stated plainly: this helper has \strong{no covariate
#' support} -- \code{pred_fun} receives coordinates only, so the selected
#' bandwidth is tuned for a coordinate-only predictor and need not suit a
#' final model that uses covariates. Blocks come from a single k-means
#' partition with no buffer zone around held-out blocks, so measured
#' coverage is closer to interpolation than to extrapolation to a new
#' region. The reported coverage is the tuning criterion itself and is
#' therefore optimistic as an estimate of future coverage.
#'
#' @param s_train Spatial coordinates of training observations, as in
#'   \code{\link{scp_fit}}.
#' @param y_train Numeric response vector, or response column name in
#'   \code{s_train}. Factors are rejected, not converted to codes.
#' @param pred_fun Optional prediction function or built-in method name,
#'   as in \code{\link{scp_fit}}. Coordinates only; no covariates.
#' @param method Built-in predictor when \code{pred_fun} is \code{NULL}.
#'   Supplying it together with \code{pred_fun} warns that it is ignored.
#' @param coords Coordinate column names for data-frame input.
#' @param alpha Miscoverage level. Default 0.1.
#' @param candidates Positive finite candidate bandwidths, in coordinate
#'   units (standardised units if \code{scale_coords = TRUE}). If
#'   \code{NULL}, candidates are multiples (0.5 to 64) of the median
#'   positive nearest-neighbour distance. A warning is issued if the
#'   selected bandwidth is at either end of the grid.
#' @param n_blocks Number of spatial blocks. Default 5.
#' @param seed Optional integer seed. \code{NULL} (default) uses the
#'   fixed internal seed 42 for reproducibility. The user's RNG state
#'   is preserved.
#' @param scale_coords Logical; standardise coordinates before block
#'   construction and inside \code{\link{scp_fit}}.
#' @param coord_weights Optional positive finite numeric vector with one
#'   entry per coordinate column, as in \code{\link{scp_fit}}.
#'
#' @return A data frame with one row per candidate: \code{bandwidth},
#'   held-out \code{coverage}, \code{mean_width}, and
#'   \code{winkler_score}. Attributes: \code{best_bandwidth} (selected
#'   bandwidth), \code{nominal_coverage}, \code{coverage_threshold},
#'   and \code{seed} (the seed actually used). Selection rule: among
#'   candidates whose coverage is at least the nominal level minus one
#'   binomial standard error, \eqn{\sqrt{\alpha(1-\alpha)/n}} (and at
#'   least \eqn{1/n}), the one with the smallest Winkler score; if none
#'   qualifies, the candidate whose coverage is closest to nominal,
#'   with ties broken by the Winkler score normalised by the response
#'   scale, so the rule does not depend on the units of \code{y_train}.
#'
#' @examples
#' set.seed(1)
#' s <- cbind(runif(120), runif(120))
#' y <- sin(3 * s[, 1]) + rnorm(120, sd = 0.2 + 0.5 * s[, 1])
#' select_bandwidth(s, y, alpha = 0.1)
#'
#' @export
select_bandwidth <- function(s_train, y_train,
                             pred_fun = NULL,
                             method = c("trend", "idw", "gam", "mean"),
                             coords = NULL,
                             alpha = 0.1,
                             candidates = NULL,
                             n_blocks = 5,
                             seed = NULL,
                             scale_coords = FALSE,
                             coord_weights = NULL) {
  method_supplied <- !missing(method)
  method <- match.arg(method)
  if (!is.null(pred_fun)) {
    if (method_supplied) {
      warning("'method' is ignored because 'pred_fun' was supplied.",
              call. = FALSE)
    }
    if (!is.function(pred_fun) &&
        !(is.character(pred_fun) && length(pred_fun) == 1L &&
          pred_fun %in% c("trend", "idw", "gam", "mean"))) {
      stop(paste0("'pred_fun' must be a function, NULL, or one of ",
                  "\"trend\", \"idw\", \"gam\", \"mean\"."), call. = FALSE)
    }
  }
  check_scalar(alpha, "alpha", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  n_blocks <- check_positive_integer(n_blocks, "n_blocks")
  if (n_blocks < 2L) stop("'n_blocks' must be at least 2.", call. = FALSE)
  if (!is.logical(scale_coords) || length(scale_coords) != 1L ||
      is.na(scale_coords)) {
    stop("'scale_coords' must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(seed)) {
    seed <- 42L
  } else {
    check_scalar(seed, "seed")
    if (seed != floor(seed) || abs(seed) > .Machine$integer.max) {
      stop("'seed' must be a single integer within integer range.",
           call. = FALSE)
    }
    seed <- as.integer(seed)
  }

  if (is.character(y_train) && length(y_train) == 1L &&
      (is.data.frame(s_train) || inherits(s_train, "sf"))) {
    if (!y_train %in% names(s_train)) {
      stop(sprintf("Response column '%s' not found in 's_train'.", y_train),
           call. = FALSE)
    }
    y_train <- s_train[[y_train]]
  }
  s_mat <- extract_spatial_coords(s_train, coords = coords, arg_name = "s_train")
  if (!is.matrix(s_mat) || !is.numeric(s_mat)) {
    stop("'s_train' must resolve to a numeric coordinate matrix.",
         call. = FALSE)
  }
  if (is.factor(y_train) || !is.numeric(y_train) || !is.null(dim(y_train))) {
    stop("'y_train' must be a numeric vector (factors are not converted to codes).",
         call. = FALSE)
  }
  y_train <- as.numeric(y_train)
  n <- nrow(s_mat)
  if (length(y_train) != n) {
    stop("'y_train' must match nrow(s_train).", call. = FALSE)
  }
  if (anyNA(y_train) || any(!is.finite(y_train)) ||
      anyNA(s_mat) || any(!is.finite(s_mat))) {
    stop("'s_train' and 'y_train' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (n < 4 * n_blocks) {
    stop("Too few observations for the requested 'n_blocks'.", call. = FALSE)
  }
  if (!is.null(coord_weights)) {
    if (!is.numeric(coord_weights) ||
        length(coord_weights) != ncol(s_mat) ||
        anyNA(coord_weights) || any(!is.finite(coord_weights)) ||
        any(coord_weights <= 0)) {
      stop(paste0("'coord_weights' must be a positive finite numeric ",
                  "vector with one entry per coordinate column."),
           call. = FALSE)
    }
  }

  # Always seed (fixed default), always preserve the user's RNG state.
  # The same seed is passed to every scp_fit() call, so the internal
  # CV+ folds are identical across candidates for a given block.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  # Coordinate scaling for block construction / candidate units.
  center <- if (scale_coords) colMeans(s_mat) else rep(0, ncol(s_mat))
  scale_v <- if (scale_coords) apply(s_mat, 2, stats::sd) else rep(1, ncol(s_mat))
  scale_v[!is.finite(scale_v) | scale_v <= 0] <- 1
  if (is.null(coord_weights)) coord_weights <- rep(1, ncol(s_mat))
  s_scaled <- sweep(sweep(s_mat, 2, center, "-"), 2,
                    scale_v / coord_weights, "/")

  if (is.null(candidates)) {
    # Median positive nearest-neighbour distance; subsample for memory.
    ref <- s_scaled
    if (nrow(ref) > 1000L) {
      ref <- ref[unique(round(seq(1, nrow(ref), length.out = 1000L))), ,
                 drop = FALSE]
    }
    d <- as.matrix(stats::dist(ref))
    diag(d) <- Inf
    nn <- apply(d, 1, min)
    nn_pos <- nn[is.finite(nn) & nn > 0]
    if (length(nn_pos) == 0L) {
      stop(paste0("All coordinates are identical; cannot derive candidate ",
                  "bandwidths. Supply 'candidates' explicitly."),
           call. = FALSE)
    }
    base <- stats::median(nn_pos)
    candidates <- base * c(0.5, 1, 2, 4, 8, 16, 32, 64)
  }
  if (!is.numeric(candidates) || length(candidates) == 0L ||
      anyNA(candidates) || any(!is.finite(candidates)) ||
      any(candidates <= 0)) {
    stop("'candidates' must be positive finite bandwidth values.",
         call. = FALSE)
  }
  candidates <- sort(unique(as.numeric(candidates)))

  if (nrow(unique(s_scaled)) < n_blocks) {
    stop(sprintf(paste0("Only %d distinct coordinate locations for ",
                        "'n_blocks' = %d."),
                 nrow(unique(s_scaled)), n_blocks), call. = FALSE)
  }
  blocks <- stats::kmeans(s_scaled, centers = n_blocks, nstart = 10)$cluster
  block_sizes <- tabulate(blocks, nbins = n_blocks)
  if (any(block_sizes == 0L) || any(n - block_sizes < 5L)) {
    stop(paste0("Spatial blocks leave fewer than 5 training observations ",
                "for some block; reduce 'n_blocks'."), call. = FALSE)
  }

  rows <- lapply(candidates, function(h) {
    covered <- logical(0); widths <- numeric(0); wis <- numeric(0)
    for (b in seq_len(n_blocks)) {
      te <- which(blocks == b)
      tr <- which(blocks != b)
      fit <- scp_fit(
        s_mat[tr, , drop = FALSE], y_train[tr],
        pred_fun = pred_fun, method = method,
        alpha = alpha, bandwidth = h,
        calibration = "cv+", nfolds = 5,
        scale_coords = scale_coords, coord_weights = coord_weights,
        seed = seed
      )
      out <- stats::predict(fit, s_mat[te, , drop = FALSE], alpha = alpha)
      cov_b <- y_train[te] >= out$lower & y_train[te] <= out$upper
      wid_b <- out$upper - out$lower
      wis_b <- wid_b +
        (2 / alpha) * pmax(0, out$lower - y_train[te]) +
        (2 / alpha) * pmax(0, y_train[te] - out$upper)
      covered <- c(covered, cov_b); widths <- c(widths, wid_b); wis <- c(wis, wis_b)
    }
    data.frame(
      bandwidth = h,
      coverage = mean(covered),
      mean_width = mean(widths),
      winkler_score = mean(wis),
      stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, rows)

  nominal <- 1 - alpha
  # Tolerance from binomial sampling error at this n, not a fixed 0.02.
  tol <- max(1 / n, sqrt(alpha * (1 - alpha) / n))
  threshold <- nominal - tol
  ok <- which(res$coverage >= threshold)
  best <- if (length(ok) > 0L) {
    ok[which.min(res$winkler_score[ok])]
  } else {
    y_scale <- stats::sd(y_train)
    if (!is.finite(y_scale) || y_scale <= 0) y_scale <- 1
    which.min(abs(res$coverage - nominal) +
              1e-6 * res$winkler_score / y_scale)
  }
  if (length(candidates) > 1L && (best == 1L || best == nrow(res))) {
    warning(sprintf(paste0("Selected bandwidth (%g) is at the %s end of ",
                           "the candidate grid; the optimum may lie ",
                           "outside it. Consider supplying wider ",
                           "'candidates'."),
                    res$bandwidth[best],
                    if (best == 1L) "lower" else "upper"), call. = FALSE)
  }
  attr(res, "best_bandwidth") <- res$bandwidth[best]
  attr(res, "nominal_coverage") <- nominal
  attr(res, "coverage_threshold") <- threshold
  attr(res, "seed") <- seed
  res
}

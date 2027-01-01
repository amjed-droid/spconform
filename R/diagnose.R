
# Internal evaluation helpers (shared with methods.R at runtime) --------

# Dependence caveat printed with every diagnostic p-value. Coverage
# indicators share one calibration set and are spatially dependent, so
# binomial / Fisher / proportion p-values that assume independence are
# anti-conservative (too small) and are descriptive only.
.spconform_p_note <- paste0(
  "Note: p-value assumes independent evaluation points; spatial ",
  "dependence and the shared calibration set make it optimistic ",
  "(anti-conservative). Treat it as descriptive, not confirmatory.")

# Validate a true-response vector: numeric, not a factor/character
# (as.numeric() on a factor would silently use level codes).
.spconform_check_y <- function(y_true, n, arg = "y_true") {
  if (is.factor(y_true) || is.character(y_true) || !is.numeric(y_true)) {
    stop(sprintf("'%s' must be a numeric vector.", arg), call. = FALSE)
  }
  y_true <- as.numeric(y_true)
  if (length(y_true) != n) {
    stop(sprintf("length(%s) must equal %d (got %d).", arg, n, length(y_true)),
         call. = FALSE)
  }
  y_true
}

# Unified complete-case evaluation: coverage, width and Winkler are all
# computed on exactly the same rows -- those with finite y_true, pred,
# lower and upper. Missing/non-finite rows are counted, never silently
# recycled or counted as misses.
.spconform_eval_cases <- function(object, y_true) {
  pred <- as.numeric(object$pred); lower <- as.numeric(object$lower)
  upper <- as.numeric(object$upper)
  n_total <- length(pred)
  if (length(lower) != n_total || length(upper) != n_total) {
    stop("'object' has inconsistent pred/lower/upper lengths.", call. = FALSE)
  }
  y_true <- .spconform_check_y(y_true, n_total)
  alpha <- object$alpha
  check_scalar(alpha, "alpha", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  ok <- is.finite(y_true) & is.finite(pred) & is.finite(lower) & is.finite(upper)
  widths <- upper - lower
  covered <- (y_true >= lower) & (y_true <= upper)
  wis <- widths + (2 / alpha) * pmax(0, lower - y_true) +
    (2 / alpha) * pmax(0, y_true - upper)
  list(y_true = y_true, pred = pred, lower = lower, upper = upper,
       alpha = alpha, ok = ok, widths = widths, covered = covered,
       wis = wis, n_total = n_total, n = sum(ok),
       n_missing = n_total - sum(ok))
}

#' Spatial Autocorrelation Diagnostics (Moran's I) for Conformal Residuals
#'
#' Evaluates spatial autocorrelation and clustering among prediction residuals
#' and binary miscoverage indicators using Moran's \eqn{I} statistic.
#'
#' @param object An object of class \code{"spconform"} or numeric vector of predictions.
#' @param y_true Numeric vector of true observed responses.
#' @param s_test Numeric matrix of spatial coordinates (\eqn{m \times p}).
#'
#' @return An S3 object of class \code{"spconform_moran"} containing:
#' \describe{
#'   \item{moran_i}{Observed Moran's I statistic for prediction residuals.}
#'   \item{expected}{Theoretical expectation \eqn{-1/(n-1)} under spatial independence.}
#'   \item{z_score}{Standardized normal z-score under the randomization assumption.}
#'   \item{p_value}{Two-sided p-value against the null hypothesis of spatial randomness.}
#'   \item{is_random}{Logical; \code{TRUE} if p-value >= 0.05, \code{NA} if not
#'     computable. Non-rejection is not proof of spatial randomness.}
#'   \item{computable}{Logical; \code{FALSE} when Moran's I cannot be computed
#'     (constant residuals, all locations identical, or non-positive
#'     randomization variance); then \code{moran_i}, \code{z_score} and
#'     \code{p_value} are \code{NA} and \code{reason} explains why.}
#'   \item{reason}{Character; why the statistic is not computable, else \code{NA}.}
#'   \item{moran_i_miscoverage}{Moran's I on binary hit/miss indicators if available
#'     (descriptive only; no p-value is computed for it).}
#' }
#'
#' @references
#' Cliff, A. D. and Ord, J. K. (1981). \emph{Spatial Processes: Models & Applications}. Pion, London.
#'
#' Mao, H., Martin, R., and Reich, B. J. (2024). Valid Model-Free Spatial
#' Prediction. \emph{Journal of the American Statistical Association},
#' 119(546), 904--914. \doi{10.1080/01621459.2022.2147531}.
#'
#' @details
#' Weights are row-standardised inverse distances. Duplicate locations
#' (distance zero) are given the weight of the smallest positive distance
#' rather than weight zero. Missing or non-finite residuals/coordinates
#' are an error, not silently dropped. The normal-approximation p-value
#' is unreliable for small \code{n} (below about 10).
#'
#' @examples
#' set.seed(42)
#' n <- 50
#' s <- matrix(runif(n * 2), n, 2)
#' y <- sin(3 * s[, 1]) + rnorm(n, sd = 0.2)
#' pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
#' fit <- scp_geostatistical(s[1:35, ], y[1:35], s[36:50, ], pfun, alpha = 0.1)
#' m_res <- spatial_moran(fit, y[36:50], s[36:50, ])
#' print(m_res)
#'
#' @importFrom stats dist pnorm
#' @export
spatial_moran <- function(object, y_true, s_test) {
  if (inherits(object, "spconform")) {
    pred <- as.numeric(object$pred)
    lower <- as.numeric(object$lower); upper <- as.numeric(object$upper)
    has_interval <- length(lower) == length(pred) && length(upper) == length(pred)
  } else {
    if (is.factor(object) || is.character(object) || !is.numeric(object)) {
      stop("'object' must be an spconform object or a numeric vector of predictions.",
           call. = FALSE)
    }
    pred <- as.numeric(object)
    has_interval <- FALSE
  }
  n <- length(pred)
  y_true <- .spconform_check_y(y_true, n)
  s_test <- extract_spatial_coords(s_test, arg_name = "s_test")
  if (nrow(s_test) != n) {
    stop("nrow(s_test) must equal length(y_true)", call. = FALSE)
  }
  if (n < 5) {
    stop("Need at least 5 spatial locations to compute Moran's I.", call. = FALSE)
  }
  if (any(!is.finite(y_true)) || any(!is.finite(pred))) {
    stop("'y_true' and predictions must be finite for Moran's I; ",
         "remove missing/non-finite evaluation points first.", call. = FALSE)
  }
  if (any(!is.finite(s_test))) {
    stop("'s_test' must contain only finite coordinates for Moran's I.",
         call. = FALSE)
  }
  covered <- NULL
  if (has_interval) {
    if (any(!is.finite(lower)) || any(!is.finite(upper))) {
      stop("Interval bounds must be finite for the miscoverage Moran's I.",
           call. = FALSE)
    }
    covered <- (y_true >= lower) & (y_true <= upper)
  }

  raw_resids <- y_true - pred
  z_res <- raw_resids - mean(raw_resids)
  exp_i <- -1 / (n - 1)

  not_computable <- function(reason) {
    out <- list(moran_i = NA_real_, expected = exp_i, z_score = NA_real_,
                p_value = NA_real_, is_random = NA, computable = FALSE,
                reason = reason, moran_i_miscoverage = NA_real_, n = n)
    class(out) <- "spconform_moran"
    out
  }

  denominator <- sum(z_res^2)
  if (!is.finite(denominator) || denominator <= 0) {
    return(not_computable("residuals are constant, so Moran's I is undefined"))
  }

  # Inverse-distance weights. Duplicate locations get the weight implied
  # by the smallest positive distance (the largest finite weight), not 0.
  d_mat <- as.matrix(stats::dist(s_test))
  diag(d_mat) <- NA_real_
  pos <- d_mat[is.finite(d_mat) & d_mat > 0]
  if (length(pos) == 0L) {
    return(not_computable("all locations are identical, so no spatial weights exist"))
  }
  d_floor <- min(pos)
  W <- 1 / pmax(d_mat, d_floor)
  diag(W) <- 0
  row_sums <- rowSums(W)
  if (any(row_sums <= 0) || any(!is.finite(row_sums))) {
    return(not_computable("spatial weight matrix has an empty or non-finite row"))
  }
  W_norm <- W / row_sums
  s0_w <- sum(W_norm)
  if (!is.finite(s0_w) || s0_w <= 0) {
    return(not_computable("spatial weights sum to zero"))
  }

  numerator <- sum(W_norm * outer(z_res, z_res))
  moran_i <- (n / s0_w) * (numerator / denominator)
  # Full Cliff & Ord (1981) randomization variance
  s1_w <- 0.5 * sum((W_norm + t(W_norm))^2)
  s2_w <- sum((rowSums(W_norm) + colSums(W_norm))^2)
  b2 <- n * sum(z_res^4) / (denominator^2)
  var_i <- (n * ((n^2 - 3 * n + 3) * s1_w - n * s2_w + 3 * s0_w^2) -
    b2 * ((n^2 - n) * s1_w - 2 * n * s2_w + 6 * s0_w^2)) /
    ((n - 1) * (n - 2) * (n - 3) * s0_w^2) - exp_i^2
  if (!is.finite(var_i) || var_i <= 0) {
    return(not_computable("randomization variance is not positive"))
  }
  z_score <- (moran_i - exp_i) / sqrt(var_i)
  p_val <- 2 * (1 - stats::pnorm(abs(z_score)))

  # Moran on binary miscoverage hits (descriptive; no p-value)
  moran_hit <- NA_real_
  if (!is.null(covered)) {
    z_hit <- as.numeric(covered) - mean(covered)
    denom_hit <- sum(z_hit^2)
    if (denom_hit > 0) {
      moran_hit <- (n / s0_w) * (sum(W_norm * outer(z_hit, z_hit)) / denom_hit)
    }
  }

  out <- list(
    moran_i              = moran_i,
    expected             = exp_i,
    z_score              = z_score,
    p_value              = p_val,
    is_random            = (p_val >= 0.05),
    computable           = TRUE,
    reason               = NA_character_,
    moran_i_miscoverage  = moran_hit,
    n                    = n
  )
  class(out) <- "spconform_moran"
  out
}

#' Print Method for spconform_moran Objects
#'
#' Displays Moran's I for residuals with its expectation, z-score and
#' two-sided p-value, or states plainly when the statistic is not
#' computable; non-rejection is not presented as proof of randomness.
#'
#'
#' @param x An object of class \code{"spconform_moran"}.
#' @param ... Further arguments (unused).
#' @export
print.spconform_moran <- function(x, ...) {
  cat("Spatial Autocorrelation Audit (Moran's I on Residuals)\n")
  cat("----------------------------------------------------\n")
  if (!isTRUE(x$computable)) {
    cat(sprintf("Moran's I: not computable (%s).\n",
                if (!is.null(x$reason) && !is.na(x$reason)) x$reason else "undefined"))
    cat("This is absence of a test, not evidence of spatial randomness.\n")
    return(invisible(x))
  }
  cat(sprintf("Observed Moran's I : %+.4f\n", x$moran_i))
  cat(sprintf("Expected Value      : %+.4f\n", x$expected))
  cat(sprintf("Standard Normal Z   : %+.4f\n", x$z_score))
  cat(sprintf("Two-sided p-value   : %.4f %s\n", x$p_value,
              if (isTRUE(x$is_random))
                "(no significant clustering detected, p >= 0.05; not proof of randomness)"
              else "(significant spatial clustering detected, p < 0.05)"))
  if (!is.null(x$n) && x$n < 10) {
    cat("Note: normal-approximation p-value is unreliable with n < 10.\n")
  }
  if (!is.null(x$moran_i_miscoverage) && is.finite(x$moran_i_miscoverage)) {
    cat(sprintf("Moran's I on Hits   : %+.4f (descriptive; no p-value)\n",
                x$moran_i_miscoverage))
  }
  invisible(x)
}

#' Domain Boundary Proximity Diagnostics for Conformal Prediction
#'
#' Evaluates whether prediction intervals degrade near the convex-hull boundary
#' of the spatial prediction domain versus interior locations.
#'
#' @param object An object of class \code{"spconform"}.
#' @param y_true Numeric vector of true observed responses, same length as
#'   \code{object$pred}.
#' @param s_test Numeric matrix of spatial coordinates (\eqn{m \times 2});
#'   the first two columns are used.
#' @param threshold Optional non-negative distance defining "near" the
#'   boundary. Default \code{NULL} uses 10\% of the convex-hull diameter,
#'   so "near" means within that distance of a hull edge, not merely in
#'   the closer half of the points.
#'
#' @details
#' Distance to the boundary is the distance to the nearest convex-hull
#' \emph{edge} (line segment), not to the nearest hull vertex. Coverage,
#' width and Winkler use complete cases only (finite \code{y_true} and
#' bounds) with one shared denominator per group; excluded rows are
#' counted in \code{n_missing}. The Fisher p-value assumes independent
#' evaluation points and is anti-conservative under spatial dependence.
#'
#' @return An S3 object of class \code{"spconform_boundary"} comparing empirical coverage,
#'   interval width, and Winkler scores across edge and interior subdomains,
#'   including \code{dist_to_boundary}, \code{threshold},
#'   \code{hull_diameter}, \code{n_total} and \code{n_missing}.
#'
#' @references
#' Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval Estimation.
#' \emph{Journal of the American Statistical Association}, 67(337), 187--191.
#'
#' @examples
#' set.seed(42)
#' n <- 50
#' s <- matrix(runif(n * 2), n, 2)
#' y <- sin(3 * s[, 1]) + rnorm(n, sd = 0.2)
#' pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
#' fit <- scp_geostatistical(s[1:35, ], y[1:35], s[36:50, ], pfun, alpha = 0.1)
#' b_res <- boundary_diagnostics(fit, y[36:50], s[36:50, ])
#' print(b_res)
#'
#' @importFrom grDevices chull
#' @importFrom stats median
#' @export
boundary_diagnostics <- function(object, y_true, s_test, threshold = NULL) {
  if (!inherits(object, "spconform")) stop("'object' must be of class 'spconform'", call. = FALSE)
  ev <- .spconform_eval_cases(object, y_true)
  s_test <- extract_spatial_coords(s_test, arg_name = "s_test")
  if (ncol(s_test) < 2) stop("'s_test' must have at least 2 coordinate columns.", call. = FALSE)
  if (nrow(s_test) != ev$n_total) {
    stop("nrow(s_test) must equal length(object$pred)", call. = FALSE)
  }
  xy <- s_test[, 1:2, drop = FALSE]
  if (any(!is.finite(xy))) {
    stop("'s_test' must contain only finite coordinates.", call. = FALSE)
  }
  if (!is.null(threshold)) {
    check_scalar(threshold, "threshold", lower = 0)
  }

  hull <- grDevices::chull(xy[, 1], xy[, 2])
  if (length(hull) < 3L) {
    stop("Boundary diagnostics need at least 3 non-collinear locations ",
         "to form a convex hull.", call. = FALSE)
  }
  hull_pts <- xy[hull, , drop = FALSE]
  # Hull diameter: largest distance between hull vertices.
  hull_diameter <- max(as.matrix(stats::dist(hull_pts)))
  if (!is.finite(hull_diameter) || hull_diameter <= 0) {
    stop("Convex hull is degenerate (zero diameter).", call. = FALSE)
  }
  if (is.null(threshold)) threshold <- 0.1 * hull_diameter

  # Distance from each point to the nearest hull EDGE (segment), closing
  # the polygon from the last vertex back to the first.
  n_hull <- nrow(hull_pts)
  dist_to_boundary <- rep(Inf, nrow(xy))
  for (e in seq_len(n_hull)) {
    a <- hull_pts[e, ]
    b <- hull_pts[e %% n_hull + 1L, ]
    ab <- b - a
    len2 <- sum(ab^2)
    t_par <- if (len2 > 0) {
      as.numeric(((xy[, 1] - a[1]) * ab[1] + (xy[, 2] - a[2]) * ab[2]) / len2)
    } else {
      rep(0, nrow(xy))
    }
    t_par <- pmin(1, pmax(0, t_par))
    proj_x <- a[1] + t_par * ab[1]
    proj_y <- a[2] + t_par * ab[2]
    dist_to_boundary <- pmin(dist_to_boundary,
                             sqrt((xy[, 1] - proj_x)^2 + (xy[, 2] - proj_y)^2))
  }

  is_near <- dist_to_boundary <= threshold
  group_stats <- function(mask) {
    use <- mask & ev$ok
    list(
      n            = sum(use),
      n_total      = sum(mask),
      n_missing    = sum(mask & !ev$ok),
      n_covered    = sum(ev$covered[use]),
      coverage     = if (sum(use) > 0) mean(ev$covered[use]) else NA_real_,
      mean_width   = if (sum(use) > 0) mean(ev$widths[use]) else NA_real_,
      mean_winkler = if (sum(use) > 0) mean(ev$wis[use]) else NA_real_
    )
  }
  near <- group_stats(is_near)
  far  <- group_stats(!is_near)
  if (near$n == 0L || far$n == 0L) {
    warning("One boundary group has no evaluated points at this threshold; ",
            "its coverage is NA and no Fisher test is computed.", call. = FALSE)
  }
  tab <- matrix(c(near$n_covered, near$n - near$n_covered,
                  far$n_covered,  far$n - far$n_covered),
                nrow = 2, byrow = TRUE,
                dimnames = list(c("near", "far"), c("covered", "missed")))
  fisher <- if (near$n > 0L && far$n > 0L) {
    tryCatch(stats::fisher.test(tab), error = function(e) NULL)
  } else {
    NULL
  }
  out <- list(
    threshold        = threshold,
    hull_diameter    = hull_diameter,
    dist_to_boundary = dist_to_boundary,
    is_near          = is_near,
    coverage_table   = tab,
    fisher_p_value   = if (is.null(fisher)) NA_real_ else fisher$p.value,
    odds_ratio       = if (is.null(fisher)) NA_real_ else unname(fisher$estimate),
    p_value_note     = .spconform_p_note,
    near_boundary    = near,
    far_boundary     = far,
    n_total          = ev$n_total,
    n                = ev$n,
    n_missing        = ev$n_missing,
    alpha            = ev$alpha
  )
  class(out) <- "spconform_boundary"
  out
}

#' Print Method for spconform_boundary Objects
#'
#' Displays coverage, mean width and Winkler score near the convex-hull
#' boundary versus the interior, with the distance threshold used and
#' the boundary-versus-interior comparison p-value and its caveat.
#'
#'
#' @param x An object of class \code{"spconform_boundary"}.
#' @param ... Further arguments (unused).
#' @export
print.spconform_boundary <- function(x, ...) {
  cat("Domain Boundary Proximity Audit (Convex Hull)\n")
  cat("--------------------------------------------\n")
  cat(sprintf("Near-boundary threshold: %.4f (distance to nearest hull edge)\n",
              x$threshold))
  fmt_group <- function(label, g) {
    if (is.null(g$n) || g$n == 0) {
      cat(sprintf("%s: no evaluated points\n", label))
    } else {
      cat(sprintf("%s: n = %d | Cov = %5.1f%% | Mean Width = %6.3f | WIS = %6.3f\n",
                  label, g$n, g$coverage * 100, g$mean_width, g$mean_winkler))
    }
  }
  fmt_group("Near Boundary (Edge) ", x$near_boundary)
  fmt_group("Far Boundary (Core)  ", x$far_boundary)
  if (!is.null(x$n_missing) && x$n_missing > 0) {
    cat(sprintf("Excluded %d of %d rows with missing/non-finite y_true or bounds.\n",
                x$n_missing, x$n_total))
  }
  if (!is.null(x$fisher_p_value) && is.finite(x$fisher_p_value)) {
    cat(sprintf("Boundary vs interior coverage (Fisher exact): p = %.4g, odds ratio = %.3f\n",
                x$fisher_p_value, x$odds_ratio))
    cat(.spconform_p_note, "\n", sep = "")
  }
  invisible(x)
}

#' Plot Method for spconform_boundary Objects
#'
#' Bar plot of empirical coverage near the convex-hull boundary versus
#' the interior, with a reference line at the nominal coverage level.
#'
#'
#' @param x An object of class \code{"spconform_boundary"}.
#' @param ... Further graphical arguments; \code{ylim}, \code{col},
#'   \code{main} and \code{ylab} override the defaults.
#' @importFrom graphics barplot abline
#' @export
plot.spconform_boundary <- function(x, ...) {
  nominal <- 1 - x$alpha
  dots <- list(...)
  args <- list(height = c(x$near_boundary$coverage, x$far_boundary$coverage),
               names.arg = c("Near Boundary", "Far (Interior)"),
               col = c("coral", "steelblue"), ylab = "Coverage Rate",
               main = "Coverage vs Boundary Proximity",
               ylim = c(0, 1.15))
  for (nm in names(dots)) args[[nm]] <- dots[[nm]]
  do.call(graphics::barplot, args)
  graphics::abline(h = nominal, col = "red", lty = 2, lwd = 1.5)
  invisible(x)
}

#' Conditional Spatial Strata Diagnostics for Conformal Prediction
#'
#' Partitions the spatial domain into coordinate grid strata/quadrants and audits
#' local empirical coverage, interval widths, and Winkler scores.
#'
#' @param object An object of class \code{"spconform"}.
#' @param y_true Numeric vector of true observed responses.
#' @param s_test Numeric matrix of spatial coordinates (\eqn{m \times 2}).
#' @param n_bins Positive integer; number of equal-width spatial bins per
#'   coordinate axis (default 4). Equal-width bins can leave strata with
#'   very few points; strata with fewer than 5 evaluated points trigger a
#'   warning and their coverage (often 0 or 100\%) should not be over-read.
#'
#' @details
#' Coverage, width and Winkler use complete cases only with one shared
#' denominator per stratum (\code{n} evaluated of \code{n_total});
#' missing rows are counted, never treated as misses. Empty bins are
#' dropped and counted in \code{n_empty_bins}. The homogeneity p-value
#' assumes independent evaluation points and is anti-conservative under
#' spatial dependence.
#'
#' @return An S3 object of class \code{"spconform_strata"} containing a data frame
#'   of strata evaluations and summary metrics.
#'
#' @references
#' Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval Estimation.
#' \emph{Journal of the American Statistical Association}, 67(337), 187--191.
#'
#' @examples
#' set.seed(42)
#' n <- 50
#' s <- matrix(runif(n * 2), n, 2)
#' y <- sin(3 * s[, 1]) + rnorm(n, sd = 0.2)
#' pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
#' fit <- scp_geostatistical(s[1:35, ], y[1:35], s[36:50, ], pfun, alpha = 0.1)
#' s_res <- strata_diagnostics(fit, y[36:50], s[36:50, ], n_bins = 2)
#' print(s_res)
#'
#' @export
strata_diagnostics <- function(object, y_true, s_test, n_bins = 4) {
  if (!inherits(object, "spconform")) stop("'object' must be of class 'spconform'", call. = FALSE)
  n_bins <- check_positive_integer(n_bins, "n_bins")
  ev <- .spconform_eval_cases(object, y_true)
  s_test <- extract_spatial_coords(s_test, arg_name = "s_test")
  if (ncol(s_test) < 2) stop("'s_test' must have at least 2 coordinate columns.", call. = FALSE)
  if (nrow(s_test) != ev$n_total) {
    stop("nrow(s_test) must equal length(object$pred)", call. = FALSE)
  }
  xy <- s_test[, 1:2, drop = FALSE]
  if (any(!is.finite(xy))) {
    stop("'s_test' must contain only finite coordinates.", call. = FALSE)
  }

  bin_axis <- function(v) {
    if (length(unique(v)) == 1L) return(rep(1L, length(v)))
    cut(v, breaks = n_bins, include.lowest = TRUE, labels = FALSE)
  }
  x_q <- bin_axis(xy[, 1])
  y_q <- bin_axis(xy[, 2])
  bin_id <- paste0("Q", x_q, "-", y_q)
  n_possible <- length(unique(x_q)) * length(unique(y_q))

  rows <- list()
  for (b in sort(unique(bin_id))) {
    idx <- which(bin_id == b)
    use <- idx[ev$ok[idx]]
    rows[[b]] <- data.frame(
      bin          = b,
      n            = length(use),
      n_total      = length(idx),
      n_missing    = length(idx) - length(use),
      covered      = sum(ev$covered[use]),
      coverage     = if (length(use) > 0) mean(ev$covered[use]) else NA_real_,
      mean_width   = if (length(use) > 0) mean(ev$widths[use]) else NA_real_,
      mean_winkler = if (length(use) > 0) mean(ev$wis[use]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  rownames(df) <- NULL
  n_empty_bins <- n_possible - nrow(df)

  small <- df$bin[df$n < 5]
  if (length(small) > 0) {
    warning(sprintf(
      "Strata with fewer than 5 evaluated points (%s); their coverage is unstable.",
      paste(small, collapse = ", ")), call. = FALSE)
  }

  # Homogeneity test on evaluated rows only. Fisher exact when expected
  # counts are small; a failed Fisher computation (large table) yields NA
  # with an explanatory note rather than a silent NA.
  prop_p <- NA_real_
  homogeneity_note <- NA_character_
  test_df <- df[df$n > 0, , drop = FALSE]
  if (nrow(test_df) >= 2 && any(test_df$covered > 0) &&
      any(test_df$covered < test_df$n)) {
    tab <- cbind(covered = test_df$covered,
                 missed = test_df$n - test_df$covered)
    expected <- outer(rowSums(tab), colSums(tab)) / sum(tab)
    prop_p <- tryCatch(
      if (any(expected < 5)) {
        stats::fisher.test(tab)$p.value
      } else {
        stats::prop.test(test_df$covered, test_df$n)$p.value
      },
      error = function(e) {
        homogeneity_note <<- paste0(
          "Homogeneity test could not be computed (", conditionMessage(e),
          "); p-value is NA.")
        NA_real_
      })
  } else {
    homogeneity_note <- paste0(
      "Homogeneity test not computed: fewer than 2 non-empty strata or ",
      "coverage is 0/100% in every stratum.")
  }
  out <- list(
    strata = df,
    alpha  = ev$alpha,
    n_bins = n_bins,
    n_total = ev$n_total,
    n = ev$n,
    n_missing = ev$n_missing,
    n_empty_bins = n_empty_bins,
    homogeneity_p_value = prop_p,
    homogeneity_note = homogeneity_note,
    p_value_note = .spconform_p_note
  )
  class(out) <- "spconform_strata"
  out
}

#' Print Method for spconform_strata Objects
#'
#' Displays coverage, mean width and Winkler score for each spatial
#' stratum, flagging strata with few evaluated points, with the
#' coverage-homogeneity p-value and its caveat.
#'
#'
#' @param x An object of class \code{"spconform_strata"}.
#' @param ... Further arguments (unused).
#' @export
print.spconform_strata <- function(x, ...) {
  cat("Conditional Spatial Strata Audit\n")
  cat("--------------------------------\n")
  for (i in seq_len(nrow(x$strata))) {
    cov_txt <- if (is.finite(x$strata$coverage[i]))
      sprintf("%5.1f%%", x$strata$coverage[i] * 100) else "   NA"
    cat(sprintf("   - Strata %-7s: Cov = %s | Mean Width = %6.3f | WIS = %6.3f (n = %d%s)\n",
                x$strata$bin[i], cov_txt,
                x$strata$mean_width[i],
                x$strata$mean_winkler[i],
                x$strata$n[i],
                if (!is.null(x$strata$n) && x$strata$n[i] < 5) ", small stratum" else ""))
  }
  if (!is.null(x$n_missing) && x$n_missing > 0) {
    cat(sprintf("Excluded %d of %d rows with missing/non-finite y_true or bounds.\n",
                x$n_missing, x$n_total))
  }
  if (!is.null(x$homogeneity_p_value) && is.finite(x$homogeneity_p_value)) {
    cat(sprintf("Coverage homogeneity across strata: p = %.4g\n",
                x$homogeneity_p_value))
    cat(.spconform_p_note, "\n", sep = "")
  } else if (!is.null(x$homogeneity_note) && !is.na(x$homogeneity_note)) {
    cat(x$homogeneity_note, "\n", sep = "")
  }
  invisible(x)
}

#' Plot Method for spconform_strata Objects
#'
#' Bar plot of empirical coverage by spatial stratum, with a reference
#' line at the nominal coverage level; strata with few evaluated
#' points should be read cautiously.
#'
#'
#' @param x An object of class \code{"spconform_strata"}.
#' @param ... Further graphical arguments; \code{ylim}, \code{col},
#'   \code{main} and \code{ylab} override the defaults.
#' @importFrom graphics barplot abline
#' @export
plot.spconform_strata <- function(x, ...) {
  nominal <- 1 - x$alpha
  dots <- list(...)
  args <- list(height = x$strata$coverage, names.arg = x$strata$bin,
               col = "steelblue", ylab = "Coverage Rate",
               main = "Conditional Coverage by Spatial Strata",
               ylim = c(0, 1.15), las = 2, cex.names = 0.7)
  for (nm in names(dots)) args[[nm]] <- dots[[nm]]
  do.call(graphics::barplot, args)
  graphics::abline(h = nominal, col = "red", lty = 2, lwd = 1.5)
  invisible(x)
}

#' Comprehensive Diagnostic Suite for Spatial Conformal Prediction Objects
#'
#' Produces a comprehensive multi-panel diagnostic report evaluating marginal
#' coverage validity, Winkler Interval Score (WIS) sharpness, conditional coverage
#' across spatial strata, boundary proximity effects, spatial residual autocorrelation
#' (Moran's I), and nonconformity score distributions.
#'
#' @param object An object of class \code{"spconform"}, typically output from
#'   \code{\link{scp_geostatistical}} or \code{\link{scp_areal}}.
#' @param y_true Numeric vector of true observed responses at target prediction locations.
#'   Must have the same length as \code{object$pred}.
#' @param s_test Optional numeric matrix of target prediction coordinates
#'   (\eqn{m \times p}). Required for spatial stratification, boundary effects,
#'   and spatial autocorrelation diagnostics.
#' @param n_bins Integer; number of spatial bins per dimension for conditional coverage (default 4).
#' @param plot Logical; if \code{TRUE} (default), generates a multi-panel diagnostic plot.
#' @param ... Additional graphical parameters passed to \code{plot} for the diagnostic object.
#'
#' @details
#' The diagnostic suite coordinates modular audits across the prediction intervals:
#' \enumerate{
#'   \item \strong{Marginal Validity & Sharpness}: Evaluates empirical coverage
#'     and the Winkler Interval Score (WIS; Winkler 1972), a proper interval score.
#'   \item \strong{Conditional Spatial Stratification}: Calls \code{\link{strata_diagnostics}}
#'     to evaluate local coverage across quadrants.
#'   \item \strong{Convex Hull Boundary Proximity}: Calls \code{\link{boundary_diagnostics}}
#'     to test whether edge-effect extrapolations degrade calibration.
#'   \item \strong{Spatial Autocorrelation (Moran's I)}: Calls \code{\link{spatial_moran}}
#'     to test for residual spatial dependence.
#'   \item \strong{Score Distribution}: Analyzes empirical quantiles and normality/QQ structure.
#' }
#'
#' @return An S3 object of class \code{"spconform_diagnose"} containing:
#' \describe{
#'   \item{marginal}{List with coverage, mean/median/sd width, Winkler score, and
#'     \code{n} evaluated of \code{n_total} rows (\code{n_missing} excluded).
#'     All marginal quantities share the same complete-case denominator.}
#'   \item{conditional}{Object of class \code{"spconform_strata"} with coverage and widths by spatial quadrant, or \code{NULL}.}
#'   \item{boundary}{Object of class \code{"spconform_boundary"} comparing edge vs interior units.}
#'   \item{spatial_autocorr}{Object of class \code{"spconform_moran"} with Moran's I statistics.}
#'   \item{scores}{Summary of true nonconformity scores \eqn{|y - \hat{y}|} at the evaluation points.}
#'   \item{raw_scores}{Numeric vector of true nonconformity scores \eqn{|y - \hat{y}|}
#'     (\code{NA} where \code{y_true} or the prediction is missing/non-finite).}
#'   \item{raw_residuals}{Signed residuals \eqn{y - \hat{y}} (used for the QQ panel).}
#'   \item{half_widths}{Summary of interval half-widths \eqn{\max(upper-pred, pred-lower)},
#'     reported separately: half-widths are not nonconformity scores.}
#'   \item{raw_half_widths}{Numeric vector of interval half-widths.}
#'   \item{alpha}{Miscoverage level of the evaluated object.}
#' }
#'
#' @references
#' Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval Estimation.
#' \emph{Journal of the American Statistical Association}, 67(337), 187--191.
#'
#' Mao, H., Martin, R., and Reich, B. J. (2024). Valid Model-Free Spatial
#' Prediction. \emph{Journal of the American Statistical Association},
#' 119(546), 904--914. \doi{10.1080/01621459.2022.2147531}.
#'
#' Susmann, H. P. (2024). Adaptive Conformal Prediction for Spatial Data.
#' \emph{Computo}, \doi{10.57750/edan-5f53}.
#'
#' @seealso \code{\link{spatial_moran}}, \code{\link{boundary_diagnostics}},
#'   \code{\link{strata_diagnostics}}, \code{\link{scp_geostatistical}}, \code{\link{scp_areal}}
#'
#' @examples
#' set.seed(42)
#' n <- 100
#' s_tr <- matrix(runif(n * 2), n, 2)
#' y_tr <- sin(3 * s_tr[, 1]) + rnorm(n, sd = 0.2)
#' s_te <- matrix(runif(30 * 2), 30, 2)
#' y_te <- sin(3 * s_te[, 1]) + rnorm(30, sd = 0.2)
#'
#' pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
#' out <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1)
#'
#' diag_res <- diagnose(out, y_true = y_te, s_test = s_te, plot = FALSE)
#' print(diag_res)
#'
#' # Programmatic access to modular components
#' as.data.frame(diag_res)
#'
#' @importFrom stats median sd quantile qqnorm qqline pnorm dist
#' @importFrom graphics abline barplot layout par text legend
#' @importFrom grDevices chull
#' @export
diagnose <- function(object, y_true, s_test = NULL, n_bins = 4, plot = TRUE, ...) {
  if (!inherits(object, "spconform")) {
    stop("'object' must be of class 'spconform'", call. = FALSE)
  }
  if (!is.logical(plot) || length(plot) != 1L || is.na(plot)) {
    stop("'plot' must be TRUE or FALSE.", call. = FALSE)
  }
  n_bins <- check_positive_integer(n_bins, "n_bins")
  ev <- .spconform_eval_cases(object, y_true)
  alpha <- ev$alpha
  use <- ev$ok

  ## ---- 1. Marginal coverage & Winkler (one shared denominator) ----
  marginal <- list(
    coverage     = if (ev$n > 0) mean(ev$covered[use]) else NA_real_,
    mean_width   = if (ev$n > 0) mean(ev$widths[use]) else NA_real_,
    median_width = if (ev$n > 0) stats::median(ev$widths[use]) else NA_real_,
    sd_width     = if (ev$n > 1) stats::sd(ev$widths[use]) else NA_real_,
    mean_winkler = if (ev$n > 0) mean(ev$wis[use]) else NA_real_,
    n            = ev$n,
    n_total      = ev$n_total,
    n_missing    = ev$n_missing,
    n_covered    = sum(ev$covered[use])
  )

  ## ---- 2-4. Spatial sub-diagnostics ----
  # s_test may be a matrix, data.frame, sf or sp object; extract once.
  # For areal objects the coordinates are unit centroids: strata and
  # Moran then describe centroid geometry, and the hull-boundary audit
  # is only run for geostatistical objects.
  conditional <- NULL
  boundary <- NULL
  spatial_autocorr <- NULL
  if (!is.null(s_test)) {
    s_mat <- extract_spatial_coords(s_test, arg_name = "s_test")
    if (nrow(s_mat) != ev$n_total) {
      stop("nrow(s_test) must equal length(object$pred)", call. = FALSE)
    }
    if (ncol(s_mat) < 2) {
      warning("'s_test' has fewer than 2 coordinate columns; spatial ",
              "sub-diagnostics skipped.", call. = FALSE)
    } else {
      run_sub <- function(label, expr) {
        tryCatch(expr, error = function(e) {
          warning(sprintf("%s could not be computed (%s); set to NULL.",
                          label, conditionMessage(e)), call. = FALSE)
          NULL
        })
      }
      conditional <- run_sub("Strata diagnostics",
                             strata_diagnostics(object, ev$y_true, s_mat,
                                                n_bins = n_bins))
      if (identical(object$type, "geostatistical")) {
        boundary <- run_sub("Boundary diagnostics",
                            boundary_diagnostics(object, ev$y_true, s_mat))
      }
      if (ev$n_total >= 5) {
        spatial_autocorr <- run_sub("Moran's I",
                                    spatial_moran(object, ev$y_true, s_mat))
      }
    }
  }

  ## ---- 5. True nonconformity scores and interval half-widths ----
  # Scores are |y - pred| at the evaluation points. Half-widths are a
  # different quantity (they reflect local weights/bandwidth, not
  # calibration residuals) and are reported separately, never as scores.
  raw_residuals <- ifelse(use, ev$y_true - ev$pred, NA_real_)
  scores <- abs(raw_residuals)
  half_widths <- pmax(ev$upper - ev$pred, ev$pred - ev$lower)
  half_widths[!is.finite(half_widths)] <- NA_real_

  summarise_vec <- function(v) {
    v <- v[is.finite(v)]
    if (length(v) == 0) {
      return(list(mean = NA_real_, median = NA_real_, sd = NA_real_,
                  q90 = NA_real_, q95 = NA_real_))
    }
    list(mean = mean(v), median = stats::median(v),
         sd = if (length(v) > 1) stats::sd(v) else NA_real_,
         q90 = unname(stats::quantile(v, 0.90)),
         q95 = unname(stats::quantile(v, 0.95)))
  }

  out <- list(
    marginal         = marginal,
    conditional      = conditional,
    boundary         = boundary,
    spatial_autocorr = spatial_autocorr,
    scores           = summarise_vec(scores),
    raw_scores       = scores,
    raw_residuals    = raw_residuals,
    half_widths      = summarise_vec(half_widths),
    raw_half_widths  = half_widths,
    alpha            = alpha
  )
  class(out) <- c("spconform_diagnose", "list")

  if (isTRUE(plot)) {
    plot(out, ...)
  }
  out
}

#' Coerce an spconform_diagnose Object to a Data Frame
#'
#' Extracts conditional spatial strata and diagnostic statistics as a tidy
#' data frame for programmatic inspection.
#'
#' @param x An object of class \code{"spconform_diagnose"}.
#' @param row.names Optional row names.
#' @param optional Logical; passed to \code{as.data.frame}.
#' @param ... Additional arguments (unused).
#'
#' @return A tidy \code{data.frame} of spatial diagnostic strata.
#' @export
as.data.frame.spconform_diagnose <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (!is.null(x$conditional)) {
    df <- x$conditional$strata
  } else {
    df <- data.frame(
      metric = c("coverage", "mean_width", "mean_winkler", "n",
                 "n_total", "n_missing"),
      value  = c(x$marginal$coverage, x$marginal$mean_width,
                 x$marginal$mean_winkler, x$marginal$n,
                 x$marginal$n_total, x$marginal$n_missing),
      stringsAsFactors = FALSE
    )
  }
  if (!is.null(row.names)) {
    if (length(row.names) != nrow(df)) {
      stop("'row.names' must have length equal to the number of rows (",
           nrow(df), ").", call. = FALSE)
    }
    rownames(df) <- row.names
  }
  df
}

#' Plot Diagnostic Audit for an spconform_diagnose Object
#'
#' Generates a multi-panel visual audit of marginal coverage, nonconformity
#' score QQ-distribution, conditional spatial strata coverage, and boundary
#' proximity effects.
#'
#' @param x An object of class \code{"spconform_diagnose"}.
#' @param ... Additional arguments passed to plotting functions.
#'
#' @return Invisibly returns the input object \code{x}.
#' @export
plot.spconform_diagnose <- function(x, ...) {
  nominal <- 1 - x$alpha
  marginal <- x$marginal
  conditional_df <- if (!is.null(x$conditional)) x$conditional$strata else NULL
  boundary <- x$boundary
  residuals_qq <- x$raw_residuals
  if (is.null(residuals_qq)) residuals_qq <- x$raw_scores

  n_panels <- 2
  if (!is.null(conditional_df)) n_panels <- n_panels + 1
  if (!is.null(boundary)) n_panels <- n_panels + 1

  layout_mat <- if (n_panels == 2) {
    matrix(1:2, nrow = 1, ncol = 2)
  } else if (n_panels == 3) {
    matrix(c(1, 2, 3, 3), nrow = 2, ncol = 2, byrow = TRUE)
  } else {
    matrix(1:4, nrow = 2, ncol = 2, byrow = TRUE)
  }

  old_par <- graphics::par(no.readonly = TRUE)
  on.exit({
    graphics::par(old_par)
    graphics::layout(1)
  })

  graphics::layout(layout_mat)
  graphics::par(mar = c(4, 4, 3, 1))

  # Panel 1: Marginal Coverage
  bp <- graphics::barplot(c(marginal$coverage, nominal),
                          names.arg = c("Empirical", "Nominal"),
                          col = c("steelblue", "gray80"),
                          ylab = "Coverage Rate",
                          main = sprintf("Marginal Coverage (n = %d evaluated, WIS = %.2f)",
                                         marginal$n, marginal$mean_winkler),
                          ylim = c(0, 1.15))
  graphics::abline(h = nominal, col = "red", lty = 2, lwd = 1.5)
  graphics::text(bp[1], min(marginal$coverage + 0.06, 1.06),
                 labels = sprintf("%.3f", marginal$coverage), cex = 1.1, font = 2)
  graphics::text(bp[2], nominal + 0.06,
                 labels = sprintf("%.3f", nominal), cex = 1.1, font = 2)

  # Panel 2: QQ plot of SIGNED residuals against the normal. (A normal
  # QQ plot of non-negative scores/half-widths would be meaningless.)
  qq_vals <- residuals_qq[is.finite(residuals_qq)]
  if (length(qq_vals) > 1) {
    stats::qqnorm(qq_vals, main = "QQ-Plot of Signed Residuals (y - pred)",
                  pch = 20, col = "steelblue")
    stats::qqline(qq_vals, col = "red", lty = 2, lwd = 1.5)
  } else {
    graphics::plot.new()
    graphics::title(main = "QQ-Plot of Signed Residuals (not enough data)")
  }

  # Panel 3: Spatial Strata Quadrants
  if (!is.null(conditional_df)) {
    graphics::barplot(conditional_df$coverage, names.arg = conditional_df$bin,
                      col = "steelblue", ylab = "Coverage Rate",
                      main = "Conditional Coverage by Spatial Strata",
                      ylim = c(0, 1.1), las = 2, cex.names = 0.7)
    graphics::abline(h = nominal, col = "red", lty = 2, lwd = 1.5)
  }

  # Panel 4: Boundary Proximity
  if (!is.null(boundary)) {
    graphics::barplot(c(boundary$near_boundary$coverage, boundary$far_boundary$coverage),
                      names.arg = c("Near Boundary", "Far (Interior)"),
                      col = c("coral", "steelblue"), ylab = "Coverage Rate",
                      main = "Coverage vs Boundary Proximity",
                      ylim = c(0, 1.1))
    graphics::abline(h = nominal, col = "red", lty = 2, lwd = 1.5)
  }

  invisible(x)
}

#' Print Diagnostic Audit for an spconform_diagnose Object
#'
#' Displays the full diagnostic audit: marginal coverage and sharpness,
#' Moran's I spatial autocorrelation, conditional coverage across
#' spatial strata, boundary proximity effects and nonconformity score
#' summaries, each with its interpretation caveats.
#'
#'
#' @param x An object of class \code{"spconform_diagnose"}.
#' @param ... Further arguments (unused).
#' @export
print.spconform_diagnose <- function(x, ...) {
  nominal <- 1 - x$alpha
  cat("======================================================================\n")
  cat("  spconform Diagnostic Audit Report\n")
  cat("======================================================================\n\n")

  # 1. Marginal
  cat(">> 1. Marginal Coverage Validity & Sharpness:\n")
  cat(sprintf("   - Target Nominal Level  : %5.1f%%\n", nominal * 100))
  cat(sprintf("   - Empirical Coverage    : %5.1f%% (%d of %d evaluated covered%s)\n",
              x$marginal$coverage * 100, x$marginal$n_covered, x$marginal$n,
              if (!is.null(x$marginal$n_missing) && x$marginal$n_missing > 0)
                sprintf("; %d of %d rows excluded as missing/non-finite",
                        x$marginal$n_missing, x$marginal$n_total) else ""))
  cat(sprintf("   - Interval Width        : Mean = %.3f | Median = %.3f | SD = %.3f\n",
              x$marginal$mean_width, x$marginal$median_width, x$marginal$sd_width))
  cat(sprintf("   - Winkler Score (WIS)   : Mean = %.3f (proper interval score)\n\n",
              x$marginal$mean_winkler))

  # 2. Moran
  if (!is.null(x$spatial_autocorr)) {
    cat(">> 2. Spatial Autocorrelation Audit (Moran's I on Residuals):\n")
    if (!isTRUE(x$spatial_autocorr$computable)) {
      cat(sprintf("   - Moran's I             : not computable (%s)\n",
                  if (!is.null(x$spatial_autocorr$reason) &&
                      !is.na(x$spatial_autocorr$reason))
                    x$spatial_autocorr$reason else "undefined"))
      cat("   - Residual Pattern      : not tested (absence of a test is not a pass)\n\n")
    } else {
      cat(sprintf("   - Moran's I Statistic   : %+.4f (Expected = %+.4f)\n",
                  x$spatial_autocorr$moran_i, x$spatial_autocorr$expected))
      cat(sprintf("   - Standardized Z-Score  : %+.4f (p-value = %.4f)\n",
                  x$spatial_autocorr$z_score, x$spatial_autocorr$p_value))
      if (isTRUE(x$spatial_autocorr$is_random)) {
        cat("   - Residual Pattern      : no significant clustering detected (p >= 0.05; not proof of randomness)\n\n")
      } else {
        cat("   - Residual Pattern      : Warning (significant spatial clustering, p < 0.05)\n\n")
      }
    }
  }

  # 3. Spatial Strata Quadrants
  if (!is.null(x$conditional)) {
    cat(">> 3. Conditional Coverage across Spatial Quadrants:\n")
    cond_df <- x$conditional$strata
    for (i in seq_len(nrow(cond_df))) {
      cov_txt <- if (is.finite(cond_df$coverage[i]))
        sprintf("%5.1f%%", cond_df$coverage[i] * 100) else "   NA"
      cat(sprintf("   - Strata %-7s: Cov = %s | Mean Width = %6.3f | WIS = %6.3f (n = %d%s)\n",
                  cond_df$bin[i], cov_txt,
                  cond_df$mean_width[i],
                  cond_df$mean_winkler[i],
                  cond_df$n[i],
                  if (cond_df$n[i] < 5) ", small stratum" else ""))
    }
    if (!is.null(x$conditional$homogeneity_p_value) &&
        is.finite(x$conditional$homogeneity_p_value)) {
      cat(sprintf("   - Homogeneity p-value   : %.4g\n",
                  x$conditional$homogeneity_p_value))
      cat("   ", .spconform_p_note, "\n", sep = "")
    }
    cat("\n")
  }

  # 4. Boundary Effects
  if (!is.null(x$boundary)) {
    b <- x$boundary
    cat(">> 4. Domain Boundary Effect (Convex Hull):\n")
    fmt_b <- function(label, g) {
      if (is.null(g$n) || g$n == 0) {
        cat(sprintf("   - %s: no evaluated points\n", label))
      } else {
        cat(sprintf("   - %s: Cov = %5.1f%% | Mean Width = %6.3f | WIS = %6.3f (n = %d)\n",
                    label, g$coverage * 100, g$mean_width, g$mean_winkler, g$n))
      }
    }
    fmt_b("Near Boundary (Edge)", b$near_boundary)
    fmt_b("Far Boundary (Core) ", b$far_boundary)
    if (!is.null(b$fisher_p_value) && is.finite(b$fisher_p_value)) {
      cat(sprintf("   - Fisher exact p-value  : %.4g\n", b$fisher_p_value))
      cat("   ", .spconform_p_note, "\n", sep = "")
    }
    cat("\n")
  }

  # 5. True nonconformity scores |y - pred| (not interval half-widths)
  cat(">> 5. Nonconformity Scores |y - pred| at Evaluation Points:\n")
  cat(sprintf("   * Mean = %.4f | Median = %.4f | SD = %.4f | Q90 = %.4f | Q95 = %.4f\n",
              x$scores$mean, x$scores$median, x$scores$sd, x$scores$q90, x$scores$q95))
  if (!is.null(x$half_widths)) {
    cat(sprintf("   * Interval half-widths (separate quantity): Mean = %.4f | Median = %.4f\n",
                x$half_widths$mean, x$half_widths$median))
  }
  cat("======================================================================\n")

  invisible(x)
}

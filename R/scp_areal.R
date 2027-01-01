#' Neighbourhood-Weighted Conformal Prediction for Areal (Lattice) Data
#'
#' Constructs prediction intervals for areal units (e.g. counties, census
#' tracts, grid cells) with a leave-one-unit-out centre and
#' neighbourhood-weighted calibration scores. For target unit \eqn{i}, the
#' calibration score of unit \eqn{j \ne i} comes from a model fitted
#' \emph{excluding both \eqn{i} and \eqn{j}} (double leave-out), so the
#' target response \eqn{y_i} never enters its own calibration quantile.
#' Scores are weighted by graph (hop) distance to \eqn{i} through the
#' adjacency structure. This is a localised, approximate procedure: the
#' graph-distance weights are proximity weights, not likelihood ratios,
#' so no exact weighted-exchangeability guarantee is claimed.
#'
#' Supports simple feature (\code{sf}) polygons, \code{spdep} neighbor
#' graphs (\code{nb}/\code{listw}), or raw adjacency matrices.
#'
#' @param y Numeric vector of observed responses, one per areal unit; a
#'   single character string naming a column of \code{data}; or an
#'   \code{sf}/data-frame object when \code{response} is specified.
#'   Supplying both a numeric \code{y} and \code{response} is an error
#'   (ambiguous input is never silently resolved).
#' @param X Optional numeric design matrix or data frame of covariates
#'   (one row per areal unit, all columns numeric and finite). With
#'   \code{pred_fun = NULL} it is used by an OLS trend plus the
#'   unweighted mean of direct neighbours' residuals. This is
#'   \emph{not} kriging: no covariance model or variogram is fitted.
#' @param adjacency Optional adjacency representation: an \code{sf}
#'   polygon data frame, an \code{spdep} \code{"nb"} neighbor list, a
#'   \code{"listw"} spatial weights object, or a square adjacency matrix.
#'   If \code{NULL}, constructed from \code{data} or from \code{y} when
#'   \code{y} is an \code{sf} object. Row \eqn{i} defines the neighbours
#'   of unit \eqn{i}; a non-symmetric adjacency is used as supplied,
#'   with a warning. Only the presence of an edge is used, not its weight.
#' @param pred_fun Optional prediction function with signature
#'   \code{function(y_train, X_train, idx_train, idx_target, adjacency)}
#'   returning a single finite numeric prediction. It is called
#'   \eqn{n} times for the leave-one-out centres and up to
#'   \eqn{n(n-1)} times for the double-leave-out calibration scores
#'   (the default neighbourhood-mean predictor uses a closed form and
#'   avoids the quadratic number of calls). If \code{NULL} (default),
#'   the neighbourhood mean is used, or OLS trend plus neighbour
#'   residual mean when \code{X} is supplied.
#' @param alpha Miscoverage level; intervals target \eqn{1-\alpha}
#'   coverage. Default 0.1.
#' @param decay Decay rate for neighbourhood weights
#'   \eqn{\exp(-\mathrm{decay} \times \mathrm{hops})}. Very large
#'   values effectively use only the nearest hop and warn.
#' @param data Optional spatial data frame (e.g. \code{sf} polygons)
#'   from which adjacency and/or the response column are taken.
#' @param response Optional single character string naming the response
#'   column in \code{data} (or in \code{y} when \code{y} is a data
#'   frame / \code{sf} object).
#' @param contiguity Contiguity criterion when constructing adjacency
#'   from polygons: \code{"queen"} (default) or \code{"rook"}. Supplying
#'   it when adjacency comes from a matrix/\code{nb}/\code{listw} warns
#'   that it is ignored.
#' @param weighting Only \code{"local"} is supported. \code{"exact"} is
#'   rejected with an error: graph-hop weights are not the likelihood
#'   ratios required for exact weighted exchangeability (breaking
#'   change in 0.2.1; earlier versions accepted it and overstated the
#'   guarantee).
#'
#' @return An object of class \code{"spconform"} (areal variant) with
#'   components \code{pred}, \code{lower}, \code{upper}, \code{qhat}
#'   (per-unit calibration quantile), \code{resid_abs} (leave-one-out
#'   absolute residuals; note the calibration scores actually used are
#'   the double-leave-out scores described above), \code{alpha},
#'   \code{decay}, \code{weighting}, \code{s0} (unit indices),
#'   \code{type} and \code{call}.
#'
#' @export
#' @examples
#' set.seed(1)
#' n <- 15
#' adj <- matrix(0, n, n)
#' for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
#' y <- cumsum(rnorm(n)) + rnorm(n, sd = 0.2)
#' out <- scp_areal(y, adjacency = adj, alpha = 0.2)
#' print(out)
scp_areal <- function(y, X = NULL, adjacency = NULL, pred_fun = NULL,
                      alpha = 0.1, decay = 1,
                      data = NULL, response = NULL,
                      contiguity = c("queen", "rook"),
                      weighting = c("local", "exact")) {
  cl <- match.call()
  contiguity_supplied <- !missing(contiguity)
  contiguity <- match.arg(contiguity)
  weighting <- match.arg(weighting)
  if (weighting == "exact") {
    stop(paste0("'weighting = \"exact\"' is not available for areal data: ",
                "graph-hop weights are proximity weights, not the ",
                "likelihood ratios required for exact weighted ",
                "exchangeability. Use weighting = \"local\"."),
         call. = FALSE)
  }
  if (!is.null(pred_fun) && !is.function(pred_fun)) {
    stop("'pred_fun' must be a function or NULL.", call. = FALSE)
  }
  if (!is.null(response) &&
      (!is.character(response) || length(response) != 1L ||
       is.na(response) || !nzchar(response))) {
    stop("'response' must be a single non-empty column name.", call. = FALSE)
  }

  # --- Resolve y / data / response with explicit precedence -----------
  y_is_frame <- inherits(y, "sf") || is.data.frame(y)
  if (y_is_frame) {
    if (!is.null(data)) {
      stop(paste0("Ambiguous input: 'y' is a data frame / sf object and ",
                  "'data' was also supplied. Supply only one of them."),
           call. = FALSE)
    }
    if (is.null(response)) {
      stop(paste0("When passing a spatial data frame as 'y', specify ",
                  "'response' (the response column name)."), call. = FALSE)
    }
    data <- y
    y <- NULL
  }
  if (!is.null(data)) {
    if (!is.data.frame(data) && !inherits(data, "sf")) {
      stop("'data' must be a data frame or sf object.", call. = FALSE)
    }
    if (!is.null(response)) {
      if (!is.null(y) && !(is.character(y) && length(y) == 1L &&
                           identical(y, response))) {
        stop(paste0("Ambiguous input: both 'y' and 'response' were ",
                    "supplied and disagree. Supply the response either ",
                    "as 'y' or via 'data' + 'response', not both."),
             call. = FALSE)
      }
      if (!response %in% names(data)) {
        stop(sprintf("Response column '%s' not found in 'data'.", response),
             call. = FALSE)
      }
      y <- data[[response]]
    } else if (is.character(y) && length(y) == 1L) {
      if (!y %in% names(data)) {
        stop(sprintf("Response column '%s' not found in 'data'.", y),
             call. = FALSE)
      }
      y <- data[[y]]
    }
    if (is.null(adjacency)) {
      adjacency <- sp_adjacency(data, contiguity = contiguity)
    }
  } else if (!is.null(response)) {
    stop("'response' requires 'data' (or an sf / data-frame 'y').",
         call. = FALSE)
  }
  if (is.null(y) || is.character(y)) {
    stop(paste0("'y' must be a numeric response vector, or a column name ",
                "together with 'data'."), call. = FALSE)
  }

  # --- Resolve adjacency ----------------------------------------------
  if (is.null(adjacency)) {
    stop(paste0("Please supply 'adjacency' (sf polygons, spdep 'nb'/'listw', ",
                "or a matrix), or polygon 'data'."), call. = FALSE)
  }
  adjacency_from_polygons <- inherits(adjacency, "sf")
  if (contiguity_supplied && !adjacency_from_polygons && is.null(data)) {
    warning(paste0("'contiguity' is ignored: adjacency was supplied ",
                   "directly, not constructed from polygons."),
            call. = FALSE)
  }
  adjacency <- sp_adjacency(adjacency, contiguity = contiguity)
  if (!is.matrix(adjacency) || !is.numeric(adjacency)) {
    stop("'adjacency' must resolve to a numeric matrix.", call. = FALSE)
  }
  if (anyNA(adjacency) || any(!is.finite(adjacency))) {
    stop("'adjacency' must not contain missing or non-finite values.",
         call. = FALSE)
  }

  # --- Validate y, sizes, scalars --------------------------------------
  if (is.factor(y) || !is.numeric(y) || !is.null(dim(y))) {
    stop("'y' must be a numeric vector (factors are not converted to codes).",
         call. = FALSE)
  }
  y <- as.numeric(y)
  n <- length(y)
  if (anyNA(y) || any(!is.finite(y))) {
    stop("'y' must not contain missing or non-finite values.", call. = FALSE)
  }
  if (n < 3L) {
    stop(sprintf(paste0("Need at least 3 areal units for double ",
                        "leave-out calibration (got n = %d)."), n),
         call. = FALSE)
  }
  if (nrow(adjacency) != n || ncol(adjacency) != n) {
    stop("'adjacency' must be an n x n matrix matching length(y).",
         call. = FALSE)
  }
  check_scalar(alpha, "alpha", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  check_scalar(decay, "decay", lower = 0, open_lower = TRUE)
  if (decay > 50) {
    warning(sprintf(paste0("'decay' = %g is very large: neighbourhood ",
                           "weights concentrate essentially only on the ",
                           "nearest hop."), decay), call. = FALSE)
  }
  if (n - 1L < 10L) {
    warning(sprintf(paste0("Calibration set is very small (n - 1 = %d ",
                           "scores per unit); interval widths may be ",
                           "unstable."), n - 1L), call. = FALSE)
  }
  diag(adjacency) <- 0
  adj_bin <- (adjacency != 0) * 1
  if (!isTRUE(all.equal(adj_bin, t(adj_bin), check.attributes = FALSE))) {
    warning(paste0("'adjacency' is not symmetric; row i is taken as the ",
                   "neighbour set of unit i, as supplied."), call. = FALSE)
  }

  if (!is.null(X)) {
    if (is.data.frame(X)) {
      if (!all(vapply(X, function(v) is.numeric(v) && !is.factor(v),
                      logical(1)))) {
        stop("'X' data frame must contain only numeric columns.",
             call. = FALSE)
      }
      X <- as.matrix(X)
    }
    if (!is.matrix(X) || !is.numeric(X) || ncol(X) < 1L) {
      stop("'X' must be a numeric matrix or data frame with at least one column.",
           call. = FALSE)
    }
    if (nrow(X) != n) {
      stop("'X' must have the same number of rows as length(y).",
           call. = FALSE)
    }
    if (anyNA(X) || any(!is.finite(X))) {
      stop("'X' must not contain missing or non-finite values.",
           call. = FALSE)
    }
  }

  # --- Predictor --------------------------------------------------------
  default_no_x <- is.null(pred_fun) && is.null(X)
  if (is.null(pred_fun) && !is.null(X)) {
    X_full <- X
    # OLS trend (centred/scaled covariates) + unweighted mean of direct
    # neighbours' residuals. Not kriging: no covariance model is fitted.
    # The target row of X is read from the closure: covariates of the
    # target unit are known inputs, unlike its response.
    pred_fun <- function(y_train, X_train, idx_train, idx_target, adjacency) {
      center <- colMeans(X_train)
      scale_v <- apply(X_train, 2, stats::sd)
      scale_v[!is.finite(scale_v) | scale_v <= 0] <- 1
      Z <- sweep(sweep(X_train, 2, center, "-"), 2, scale_v, "/")
      X_design <- cbind(1, Z)
      fit <- stats::lm.fit(X_design, y_train)
      cf <- fit$coefficients
      cf[is.na(cf)] <- 0
      z_tgt <- (X_full[idx_target, ] - center) / scale_v
      base_pred <- sum(c(1, z_tgt) * cf)
      nbrs <- intersect(which(adjacency[idx_target, ] != 0), idx_train)
      if (length(nbrs) == 0L) return(base_pred)
      rel_idx <- match(nbrs, idx_train)
      resids <- y_train[rel_idx] -
        as.numeric(X_design[rel_idx, , drop = FALSE] %*% cf)
      base_pred + mean(resids)
    }
  }
  if (default_no_x) {
    pred_fun <- function(y_train, X_train, idx_train, idx_target, adjacency) {
      nbrs <- intersect(which(adjacency[idx_target, ] != 0), idx_train)
      if (length(nbrs) == 0L) return(mean(y_train))
      mean(y_train[match(nbrs, idx_train)])
    }
  }

  call_pred <- function(idx_train, idx_target) {
    X_train <- if (!is.null(X)) X[idx_train, , drop = FALSE] else NULL
    validate_prediction(
      pred_fun(y[idx_train], X_train, idx_train, idx_target, adjacency),
      1L, "pred_fun")
  }

  # Leave-one-out centres: model for unit i excludes y[i].
  loo_pred <- numeric(n)
  for (i in seq_len(n)) {
    loo_pred[i] <- call_pred(setdiff(seq_len(n), i), i)
  }

  # Double-leave-out calibration scores: score_ij is the absolute error
  # at unit j of a model excluding both i (target) and j. Hence y[i]
  # cannot leak into unit i's calibration quantile.
  score_mat <- matrix(NA_real_, n, n)  # score_mat[i, j], i != j
  if (default_no_x) {
    # Closed form for the neighbourhood mean.
    nbr_sum <- as.numeric(adj_bin %*% y)
    nbr_cnt <- rowSums(adj_bin)
    total <- sum(y)
    for (j in seq_len(n)) {
      for (i in setdiff(seq_len(n), j)) {
        cnt <- nbr_cnt[j] - adj_bin[j, i]
        pred_ij <- if (cnt > 0) {
          (nbr_sum[j] - adj_bin[j, i] * y[i]) / cnt
        } else {
          (total - y[i] - y[j]) / (n - 2L)
        }
        score_mat[i, j] <- abs(y[j] - pred_ij)
      }
    }
  } else {
    if (n > 200L) {
      warning(sprintf(paste0("Double leave-out calibration refits ",
                             "'pred_fun' up to n(n-1) = %d times; with ",
                             "n = %d this may be slow."),
                      n * (n - 1L), n), call. = FALSE)
    }
    for (i in seq_len(n)) {
      for (j in setdiff(seq_len(n), i)) {
        idx_train <- setdiff(seq_len(n), c(i, j))
        score_mat[i, j] <- abs(y[j] - call_pred(idx_train, j))
      }
    }
  }

  lower <- upper <- qhat <- numeric(n)
  isolated <- integer(0)
  for (i in seq_len(n)) {
    others <- setdiff(seq_len(n), i)
    w_i <- areal_neighbor_weights(i, adjacency, decay = decay)[others]
    if (sum(w_i) <= 0) {
      # Isolated unit (or weights underflowed): unweighted fallback,
      # reported once below rather than per unit.
      isolated <- c(isolated, i)
      w_i <- rep(1, length(others))
    }
    qhat[i] <- conformal_quantile(score_mat[i, others], w_i,
                                  alpha = alpha, weighting = "local")
    lower[i] <- loo_pred[i] - qhat[i]
    upper[i] <- loo_pred[i] + qhat[i]
  }
  if (length(isolated) > 0L) {
    warning(sprintf(paste0("Unit(s) %s have no reachable neighbours ",
                           "(zero neighbourhood weights); unweighted ",
                           "calibration was used for them."),
                    paste(isolated, collapse = ", ")), call. = FALSE)
  }

  structure(
    list(
      pred = loo_pred,
      lower = lower,
      upper = upper,
      qhat = qhat,
      resid_abs = abs(y - loo_pred),
      alpha = alpha,
      decay = decay,
      weighting = weighting,
      s0 = seq_len(n),
      type = "areal",
      call = cl
    ),
    class = "spconform"
  )
}

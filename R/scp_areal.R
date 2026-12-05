#' Neighbourhood-Weighted Conformal Prediction for Areal (Lattice) Data
#'
#' Constructs distribution-free prediction intervals for areal units (e.g.
#' counties, census tracts, grid cells) using a leave-one-unit-out
#' conformal procedure in which nonconformity scores are weighted by graph
#' (neighbourhood) distance to the held-out unit, via its adjacency
#' structure. Supports simple feature (\code{sf}) polygons, \code{spdep}
#' neighbor graphs (\code{nb}/\code{listw}), or raw adjacency matrices directly
#' without requiring manual matrix construction or manual predictor functions.
#'
#' @param y Numeric vector of observed responses, one per areal unit, a
#'   character string giving the column name in \code{data}, or an \code{sf}
#'   spatial polygon data frame (when \code{response} is specified).
#' @param X Optional numeric design matrix or data frame of covariates (one row per areal
#'   unit); automatically integrated via spatial regression-residual smoothing if \code{pred_fun = NULL}.
#' @param adjacency Optional adjacency representation: an \code{sf} polygon data frame,
#'   an \code{spdep} \code{"nb"} neighbor list, a \code{"listw"} spatial weights
#'   object, or a square adjacency matrix. If \code{NULL}, constructed automatically
#'   from \code{data} or \code{y} (when \code{y} is an \code{sf} object).
#' @param pred_fun Optional prediction function with signature \code{function(y_train, X_train,
#'   idx_train, idx_target, adjacency)}. If \code{NULL} (default), uses an automated
#'   spatial predictor: neighborhood mean when \code{X} is \code{NULL}, or spatial
#'   regression-residual kriging when covariates \code{X} are supplied.
#' @param alpha Miscoverage level; intervals target \eqn{1-\alpha} coverage.
#'   Default 0.1.
#' @param decay Decay rate for neighbourhood weights; see
#'   \code{\link{areal_neighbor_weights}}.
#' @param data Optional spatial data frame (e.g. \code{sf} polygon object) from which
#'   adjacency and response values can be extracted automatically.
#' @param response Optional character string giving the response column name in
#'   \code{data} or \code{y}.
#' @param contiguity Contiguity criterion when constructing adjacency from polygons:
#'   \code{"queen"} (default) or \code{"rook"}.
#'
#' @return An object of class \code{"spconform"} (areal variant) with the
#'   same structure as \code{\link{scp_geostatistical}}, using unit indices
#'   in place of coordinates.
#'
#' @export
#' @examples
#' set.seed(1)
#' n <- 15
#' adj <- matrix(0, n, n)
#' for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
#' y <- cumsum(rnorm(n)) + rnorm(n, sd = 0.2)
#'
#' # Standard matrix adjacency with automated neighborhood prediction:
#' out <- scp_areal(y, adjacency = adj, alpha = 0.2)
#' print(out)
#'
#' # Directly from an spdep neighbor list:
#' nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb")
#' out_nb <- scp_areal(c(1.2, 2.3, 1.8), adjacency = nb_mock)
#' print(out_nb)
scp_areal <- function(y, X = NULL, adjacency = NULL, pred_fun = NULL,
                      alpha = 0.1, decay = 1,
                      data = NULL, response = NULL,
                      contiguity = c("queen", "rook")) {
  cl <- match.call()
  contiguity <- match.arg(contiguity)

  # 1. Flexible input handling: if first argument 'y' is an sf object or data.frame
  if (inherits(y, "sf") || (is.data.frame(y) && is.null(data) && !is.null(response))) {
    data <- y
    if (is.null(response)) {
      stop("When passing a spatial data frame as the first argument, please specify 'response' (column name).", call. = FALSE)
    }
    if (!response %in% names(data)) {
      stop(sprintf("Response column '%s' not found in spatial data.", response), call. = FALSE)
    }
    y <- data[[response]]
  }

  # 2. Resolve 'data' and 'response' arguments
  if (!is.null(data)) {
    if (!is.null(response)) {
      if (!response %in% names(data)) {
        stop(sprintf("Response variable '%s' not found in 'data'.", response), call. = FALSE)
      }
      y <- data[[response]]
    } else if (is.character(y) && length(y) == 1 && (is.data.frame(data) || inherits(data, "sf"))) {
      if (!y %in% names(data)) {
        stop(sprintf("Response variable '%s' not found in 'data'.", y), call. = FALSE)
      }
      y <- data[[y]]
    }
    if (is.null(adjacency)) {
      adjacency <- sp_adjacency(data, contiguity = contiguity)
    }
  }

  # 3. Resolve 'adjacency' (sf, spdep nb/listw, or matrix)
  if (is.null(adjacency)) {
    stop("Please supply 'adjacency' (as an sf polygon object, spdep 'nb' list, 'listw' weights, or matrix), or provide polygon 'data'.", call. = FALSE)
  }
  adjacency <- sp_adjacency(adjacency, contiguity = contiguity)

  y <- as.numeric(y)
  if (anyNA(y)) stop("'y' must not contain missing values.")
  n <- length(y)

  if (nrow(adjacency) != n || ncol(adjacency) != n) {
    stop("'adjacency' must be an n x n matrix matching length(y).")
  }
  if (alpha <= 0 || alpha >= 1) stop("'alpha' must be in (0, 1).")
  if (anyNA(adjacency)) stop("'adjacency' must not contain missing values.")

  if (!is.null(X)) {
    X <- as.matrix(X)
    if (nrow(X) != n) {
      stop("'X' must have same number of rows as length(y).")
    }
    if (anyNA(X)) stop("'X' must not contain missing values.")
  }

  diag(adjacency) <- 0

  # Automated smart default predictor
  if (is.null(pred_fun)) {
    if (is.null(X)) {
      # Pure spatial neighborhood mean
      pred_fun <- function(y_train, X_train, idx_train, idx_target, adjacency) {
        adj_bin <- (adjacency != 0) * 1
        nbrs <- which(adj_bin[idx_target, ] != 0)
        nbrs <- intersect(nbrs, idx_train)
        if (length(nbrs) == 0) {
          return(mean(y_train))
        }
        rel_idx <- match(nbrs, idx_train)
        mean(y_train[rel_idx])
      }
    } else {
      # Spatial Regression-Kriging: OLS trend + neighborhood residual smoothing
      pred_fun <- function(y_train, X_train, idx_train, idx_target, adjacency) {
        X_design <- cbind(1, X_train)
        fit <- stats::lm.fit(X_design, y_train)
        cf <- fit$coefficients
        cf[is.na(cf)] <- 0
        x_tgt <- c(1, X[idx_target, ])
        base_pred <- sum(x_tgt * cf)

        adj_bin <- (adjacency != 0) * 1
        nbrs <- which(adj_bin[idx_target, ] != 0)
        nbrs <- intersect(nbrs, idx_train)
        if (length(nbrs) > 0) {
          rel_idx <- match(nbrs, idx_train)
          resids <- y_train[rel_idx] - (X_design[rel_idx, , drop = FALSE] %*% cf)
          return(base_pred + mean(resids))
        } else {
          return(base_pred)
        }
      }
    }
  }

  loo_pred <- numeric(n)
  for (i in seq_len(n)) {
    idx_train <- setdiff(seq_len(n), i)
    X_train <- if (!is.null(X)) X[idx_train, , drop = FALSE] else NULL
    loo_pred[i] <- pred_fun(y[idx_train], X_train, idx_train, i, adjacency)
  }
  resid_abs <- abs(y - loo_pred)

  pred <- loo_pred
  lower <- upper <- numeric(n)

  for (i in seq_len(n)) {
    w <- areal_neighbor_weights(i, adjacency, decay = decay)
    others <- setdiff(seq_len(n), i)

    r_i <- resid_abs[others]
    if (anyNA(r_i)) {
      warning(sprintf("Nonconformity scores contain NA for unit %d; using unweighted quantile.", i))
      w_i <- rep(1, length(others))
    } else {
      w_i <- w[others] + 1e-12
      if (sum(w_i) < 1e-10 || max(w_i) < 1e-12) {
        warning(sprintf("Unit %d has negligible neighbourhood weights; falling back to unweighted quantile.", i))
        w_i <- rep(1, length(others))
      }
    }

    ord <- order(r_i)
    r_sorted <- r_i[ord]
    w_sorted <- w_i[ord]
    cw <- cumsum(w_sorted) / sum(w_sorted)

    q_level <- min(1, (1 - alpha) * (length(r_sorted) + 1) / length(r_sorted))
    q_idx <- which(cw >= q_level)[1]
    if (is.na(q_idx)) {
      q_idx <- length(r_sorted)
    }
    qhat <- r_sorted[q_idx]

    lower[i] <- pred[i] - qhat
    upper[i] <- pred[i] + qhat
  }

  structure(
    list(
      pred = pred,
      lower = lower,
      upper = upper,
      alpha = alpha,
      s0 = seq_len(n),
      type = "areal",
      call = cl
    ),
    class = "spconform"
  )
}

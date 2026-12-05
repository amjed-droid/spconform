#' Built-in Spatial Point Predictors
#'
#' Constructs standardized, model-agnostic point prediction functions for
#' geostatistical data using classical spatial methods including polynomial
#' trend surfaces, Inverse Distance Weighting (IDW), thin-plate splines (GAM),
#' or baseline mean models.
#'
#' @param method Character string specifying the spatial predictor:
#'   \describe{
#'     \item{\code{"trend"}}{(Default) 2nd-degree spatial polynomial trend surface model
#'       (\eqn{y \sim s_1 + s_2 + s_1^2 + s_2^2 + s_1 s_2}) using \code{\link[stats]{lm.fit}}.
#'       Completely dependency-free, smooth, and robust to rank deficiency.}
#'     \item{\code{"idw"}}{Inverse Distance Weighting (IDW) interpolation
#'       (\eqn{\sum w_i y_i / \sum w_i} where \eqn{w_i = d_i^{-p}}).
#'       Nonparametric, local, and exact at observed points.}
#'     \item{\code{"gam"}}{Spatial Thin Plate Regression Splines via
#'       \code{mgcv::gam(y ~ s(s1, s2, bs = "tp"))} if \code{mgcv} is available;
#'       falls back gracefully to \code{"trend"} otherwise.}
#'     \item{\code{"mean"}}{Intercept-only null baseline model predicting the global training mean.}
#'   }
#' @param p Numeric power parameter for Inverse Distance Weighting (default 2).
#' @param degree Integer polynomial degree for trend surfaces (default 2).
#' @param ... Additional arguments passed to underlying model fits.
#'
#' @return A function with signature \code{function(s_train, y_train, s_new)}
#'   that returns a numeric vector of point predictions at \code{s_new}.
#'
#' @export
#' @examples
#' set.seed(42)
#' s_tr <- matrix(runif(40), ncol = 2)
#' y_tr <- sin(s_tr[, 1]) + rnorm(20, sd = 0.1)
#' s_te <- matrix(runif(10), ncol = 2)
#'
#' # 1. Default Trend Surface Predictor
#' p_trend <- sp_predictor("trend")
#' y_hat_trend <- p_trend(s_tr, y_tr, s_te)
#'
#' # 2. Inverse Distance Weighting Predictor
#' p_idw <- sp_predictor("idw", p = 2)
#' y_hat_idw <- p_idw(s_tr, y_tr, s_te)
sp_predictor <- function(method = c("trend", "idw", "gam", "mean"), p = 2, degree = 2, ...) {
  method <- match.arg(method)

  if (method == "trend") {
    return(function(s_train, y_train, s_new) {
      s_tr <- as.matrix(s_train)
      s_te <- as.matrix(s_new)
      n_tr <- nrow(s_tr)
      m_te <- nrow(s_te)

      # Build polynomial design matrix for s_train
      if (ncol(s_tr) >= 2 && degree >= 2 && n_tr >= 6) {
        X_tr <- cbind(1, s_tr[, 1], s_tr[, 2],
                      s_tr[, 1]^2, s_tr[, 2]^2, s_tr[, 1] * s_tr[, 2])
        X_te <- cbind(1, s_te[, 1], s_te[, 2],
                      s_te[, 1]^2, s_te[, 2]^2, s_te[, 1] * s_te[, 2])
      } else if (ncol(s_tr) >= 2 && (degree == 1 || n_tr < 6)) {
        X_tr <- cbind(1, s_tr[, 1], s_tr[, 2])
        X_te <- cbind(1, s_te[, 1], s_te[, 2])
      } else {
        # 1D coordinates or fallback
        X_tr <- cbind(1, s_tr[, 1], s_tr[, 1]^2)
        X_te <- cbind(1, s_te[, 1], s_te[, 1]^2)
      }

      fit <- stats::lm.fit(X_tr, as.numeric(y_train))
      cf <- fit$coefficients
      cf[is.na(cf)] <- 0
      as.numeric(X_te %*% cf)
    })
  }

  if (method == "idw") {
    return(function(s_train, y_train, s_new) {
      s_tr <- as.matrix(s_train)
      s_te <- as.matrix(s_new)
      y_tr <- as.numeric(y_train)
      m <- nrow(s_te)
      preds <- numeric(m)

      for (j in seq_len(m)) {
        d <- sqrt(rowSums(sweep(s_tr, 2, s_te[j, ], "-")^2))
        zero_idx <- which(d < 1e-12)
        if (length(zero_idx) > 0) {
          preds[j] <- mean(y_tr[zero_idx])
        } else {
          w <- 1 / (d^p)
          preds[j] <- sum(w * y_tr) / sum(w)
        }
      }
      preds
    })
  }

  if (method == "gam") {
    return(function(s_train, y_train, s_new) {
      s_tr <- as.matrix(s_train)
      s_te <- as.matrix(s_new)
      if (requireNamespace("mgcv", quietly = TRUE) && ncol(s_tr) >= 2) {
        df_tr <- data.frame(y = as.numeric(y_train), s1 = s_tr[, 1], s2 = s_tr[, 2])
        df_te <- data.frame(s1 = s_te[, 1], s2 = s_te[, 2])
        n_u <- nrow(unique(df_tr[, c("s1", "s2")]))
        fit <- tryCatch({
          k_val <- max(3, min(25, n_u - 1))
          mgcv::gam(y ~ s(s1, s2, bs = "tp", k = k_val), data = df_tr)
        }, error = function(e) NULL)

        if (!is.null(fit)) {
          return(as.numeric(mgcv::predict.gam(fit, newdata = df_te)))
        }
      }
      # Fall back to trend surface if mgcv not available or fails
      p_trend <- sp_predictor("trend", degree = degree)
      p_trend(s_train, y_train, s_new)
    })
  }

  if (method == "mean") {
    return(function(s_train, y_train, s_new) {
      rep(mean(y_train), nrow(as.matrix(s_new)))
    })
  }

  stop("Unknown method for 'sp_predictor'.", call. = FALSE)
}

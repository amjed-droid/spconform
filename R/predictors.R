#' Built-in Spatial Point Predictors
#'
#' Constructs point prediction functions for geostatistical data using
#' classical spatial methods: polynomial trend surfaces, Inverse Distance
#' Weighting (IDW), thin-plate splines (GAM), or a baseline mean.
#'
#' All predictors use coordinates only; none of them uses covariates.
#' Coordinates are validated on every call: training and new coordinates
#' must be numeric, finite, and have the same number of columns, and the
#' response must be a finite numeric vector matching the training rows.
#'
#' @param method Character string specifying the spatial predictor:
#'   \describe{
#'     \item{\code{"trend"}}{(Default) Polynomial trend surface over
#'       \emph{all} coordinate columns (not only the first two), fitted
#'       with \code{\link[stats]{lm.fit}} on internally centred and
#'       scaled coordinates so that large coordinate units (e.g. UTM
#'       metres) do not destabilise the fit. If there are too few
#'       training points for the requested degree, the degree is reduced
#'       with a warning. Rank-deficient columns get coefficient zero;
#'       this is a convention, not a guarantee of sensible extrapolation.}
#'     \item{\code{"idw"}}{Inverse Distance Weighting interpolation
#'       (\eqn{\sum w_i y_i / \sum w_i} where \eqn{w_i = d_i^{-p}}),
#'       computed with weights rescaled by the smallest distance so that
#'       very near or very far query points do not overflow or underflow
#'       to \code{NaN}. Exact (training mean) at coincident points.}
#'     \item{\code{"gam"}}{Thin-plate regression spline via
#'       \code{mgcv::gam} over all coordinate columns. If \code{mgcv}
#'       is unavailable or the GAM fit/prediction fails, a message is
#'       issued and the trend predictor is used instead; the fallback is
#'       never silent.}
#'     \item{\code{"mean"}}{Intercept-only baseline predicting the
#'       training mean.}
#'   }
#' @param p Positive finite power parameter for IDW (default 2). Supplying
#'   it for other methods warns that it is ignored.
#' @param degree Polynomial degree for \code{"trend"} (and for the GAM
#'   fallback): must be 1 or 2. Supplying it for \code{"idw"} or
#'   \code{"mean"} warns that it is ignored.
#' @param ... Additional arguments passed to \code{mgcv::gam} when
#'   \code{method = "gam"} (for example \code{k} or \code{family}).
#'   For other methods, supplying \code{...} is an error rather than
#'   being silently ignored.
#'
#' @return A function with signature \code{function(s_train, y_train, s_new)}
#'   that returns a numeric vector of point predictions at \code{s_new}.
#'   A plain numeric vector \code{s_new} whose length equals the number
#'   of coordinate columns is treated as a single query point.
#'
#' @export
#' @examples
#' set.seed(42)
#' s_tr <- matrix(runif(40), ncol = 2)
#' y_tr <- sin(s_tr[, 1]) + rnorm(20, sd = 0.1)
#' s_te <- matrix(runif(10), ncol = 2)
#'
#' p_trend <- sp_predictor("trend")
#' y_hat_trend <- p_trend(s_tr, y_tr, s_te)
#'
#' p_idw <- sp_predictor("idw", p = 2)
#' y_hat_idw <- p_idw(s_tr, y_tr, s_te)
sp_predictor <- function(method = c("trend", "idw", "gam", "mean"),
                         p = 2, degree = 2, ...) {
  method <- match.arg(method)
  dots <- list(...)

  if (method != "gam" && length(dots) > 0L) {
    stop(sprintf(paste0("'...' arguments (%s) are only supported for ",
                        "method = \"gam\"; they would otherwise be ",
                        "silently ignored."),
                 paste(names(dots), collapse = ", ")), call. = FALSE)
  }
  if (method == "idw") {
    check_scalar(p, "p", lower = 0, open_lower = TRUE)
  } else if (!missing(p)) {
    warning(sprintf("'p' is ignored for method = \"%s\".", method),
            call. = FALSE)
  }
  if (method %in% c("trend", "gam")) {
    if (!is.numeric(degree) || length(degree) != 1L || is.na(degree) ||
        !(degree %in% c(1, 2))) {
      stop("'degree' must be 1 or 2.", call. = FALSE)
    }
    degree <- as.integer(degree)
  } else if (!missing(degree)) {
    warning(sprintf("'degree' is ignored for method = \"%s\".", method),
            call. = FALSE)
  }

  if (method == "trend") {
    warned <- new.env(parent = emptyenv())
    warned$degree <- FALSE
    warned$constant <- FALSE
    return(function(s_train, y_train, s_new) {
      inp <- .check_predictor_inputs(s_train, y_train, s_new)
      s_tr <- inp$s_train; s_te <- inp$s_new; y_tr <- inp$y_train
      d <- ncol(s_tr)

      # Centre/scale from training coordinates only.
      center <- colMeans(s_tr)
      scale_v <- apply(s_tr, 2, stats::sd)
      constant <- !is.finite(scale_v) | scale_v <= 0
      if (any(constant)) {
        if (!warned$constant) {
          warning(paste0("Constant coordinate column(s) in 's_train' ",
                         "carry no trend information and are dropped ",
                         "from the trend surface."), call. = FALSE)
          warned$constant <- TRUE
        }
        scale_v[constant] <- 1
      }
      z_tr <- sweep(sweep(s_tr, 2, center, "-"), 2, scale_v, "/")
      z_te <- sweep(sweep(s_te, 2, center, "-"), 2, scale_v, "/")
      if (any(constant)) {
        z_tr[, constant] <- 0
        z_te[, constant] <- 0
      }

      design <- function(z, deg) {
        cols <- list(rep(1, nrow(z)))
        for (j in seq_len(d)) cols[[length(cols) + 1L]] <- z[, j]
        if (deg >= 2L) {
          for (j in seq_len(d)) cols[[length(cols) + 1L]] <- z[, j]^2
          if (d >= 2L) {
            for (j in seq_len(d - 1L)) {
              for (k in (j + 1L):d) {
                cols[[length(cols) + 1L]] <- z[, j] * z[, k]
              }
            }
          }
        }
        do.call(cbind, cols)
      }

      deg <- degree
      n_par <- function(dg) if (dg == 1L) 1L + d else 1L + 2L * d + d * (d - 1L) / 2L
      while (deg > 1L && nrow(z_tr) < n_par(deg)) deg <- deg - 1L
      if (deg < degree && !warned$degree) {
        warning(sprintf(paste0("Too few training points (%d) for a ",
                               "degree-%d trend in %d dimension(s); ",
                               "using degree %d."),
                        nrow(z_tr), degree, d, deg), call. = FALSE)
        warned$degree <- TRUE
      }
      X_tr <- design(z_tr, deg)
      X_te <- design(z_te, deg)
      fit <- stats::lm.fit(X_tr, y_tr)
      cf <- fit$coefficients
      cf[is.na(cf)] <- 0
      as.numeric(X_te %*% cf)
    })
  }

  if (method == "idw") {
    return(function(s_train, y_train, s_new) {
      inp <- .check_predictor_inputs(s_train, y_train, s_new)
      s_tr <- inp$s_train; s_te <- inp$s_new; y_tr <- inp$y_train
      # Relative coincidence tolerance, in coordinate units.
      rng <- apply(s_tr, 2, function(v) diff(range(v)))
      coord_scale <- sqrt(sum(rng^2))
      tol <- 1e-12 * max(coord_scale, .Machine$double.eps)
      preds <- numeric(nrow(s_te))
      for (j in seq_len(nrow(s_te))) {
        d <- sqrt(rowSums(sweep(s_tr, 2, s_te[j, ], "-")^2))
        d_min <- min(d)
        if (d_min <= tol) {
          preds[j] <- mean(y_tr[d <= tol])
        } else {
          # Rescale by d_min: weights in (0, 1], no overflow/underflow.
          w <- (d_min / d)^p
          preds[j] <- sum(w * y_tr) / sum(w)
        }
      }
      preds
    })
  }

  if (method == "gam") {
    state <- new.env(parent = emptyenv())
    state$messaged <- FALSE
    fallback <- function(s_train, y_train, s_new, reason) {
      if (!state$messaged) {
        message(sprintf(paste0("sp_predictor(\"gam\"): %s; falling back ",
                               "to the trend predictor."), reason))
        state$messaged <- TRUE
      }
      sp_predictor("trend", degree = degree)(s_train, y_train, s_new)
    }
    return(function(s_train, y_train, s_new) {
      inp <- .check_predictor_inputs(s_train, y_train, s_new)
      s_tr <- inp$s_train; s_te <- inp$s_new; y_tr <- inp$y_train
      if (!requireNamespace("mgcv", quietly = TRUE)) {
        return(fallback(s_train, y_train, s_new,
                        "package 'mgcv' is not available"))
      }
      d <- ncol(s_tr)
      cn <- paste0("s", seq_len(d))
      df_tr <- data.frame(y = y_tr, s_tr, check.names = FALSE)
      names(df_tr) <- c("y", cn)
      df_te <- data.frame(s_te, check.names = FALSE)
      names(df_te) <- cn
      n_u <- nrow(unique(s_tr))
      if (n_u < 4L) {
        return(fallback(s_train, y_train, s_new,
                        sprintf("only %d distinct training locations", n_u)))
      }
      gam_args <- dots
      if (is.null(gam_args$k)) {
        gam_args$k <- max(3L, min(25L, n_u - 1L))
      } else if (!is.numeric(gam_args$k) || length(gam_args$k) != 1L ||
                 is.na(gam_args$k) || gam_args$k != floor(gam_args$k) ||
                 gam_args$k < 3) {
        stop("'k' passed via '...' to sp_predictor(\"gam\") must be an integer >= 3.",
             call. = FALSE)
      }
      if (!is.null(gam_args$formula) || !is.null(gam_args$data)) {
        stop("'formula' and 'data' cannot be supplied via '...' to sp_predictor(\"gam\").",
             call. = FALSE)
      }
      fml <- stats::as.formula(sprintf(
        "y ~ s(%s, bs = \"tp\", k = %d)",
        paste(cn, collapse = ", "), as.integer(gam_args$k)))
      gam_args$k <- NULL
      fit <- tryCatch(
        do.call(mgcv::gam, c(list(formula = fml, data = df_tr), gam_args)),
        error = function(e) e)
      if (inherits(fit, "error")) {
        return(fallback(s_train, y_train, s_new,
                        sprintf("GAM fit failed (%s)", conditionMessage(fit))))
      }
      pred <- tryCatch(
        as.numeric(mgcv::predict.gam(fit, newdata = df_te)),
        error = function(e) e)
      if (inherits(pred, "error") || length(pred) != nrow(s_te) ||
          any(!is.finite(pred))) {
        return(fallback(s_train, y_train, s_new,
                        "GAM prediction failed or was non-finite"))
      }
      pred
    })
  }

  # method == "mean"
  function(s_train, y_train, s_new) {
    inp <- .check_predictor_inputs(s_train, y_train, s_new)
    rep(mean(inp$y_train), nrow(inp$s_new))
  }
}

# Shared input validation for built-in predictors (internal).
.check_predictor_inputs <- function(s_train, y_train, s_new) {
  as_coord_matrix <- function(x, arg) {
    if (is.data.frame(x)) {
      if (!all(vapply(x, function(v) is.numeric(v) && !is.factor(v),
                      logical(1)))) {
        stop(sprintf("'%s' data frame must contain only numeric columns.", arg),
             call. = FALSE)
      }
      x <- as.matrix(x)
    }
    if (is.null(dim(x))) x <- matrix(x, ncol = 1L)
    if (!is.matrix(x) || !is.numeric(x)) {
      stop(sprintf("'%s' must be a numeric matrix of coordinates.", arg),
           call. = FALSE)
    }
    if (nrow(x) < 1L || ncol(x) < 1L) {
      stop(sprintf("'%s' must have at least one row and one column.", arg),
           call. = FALSE)
    }
    if (anyNA(x) || any(!is.finite(x))) {
      stop(sprintf("'%s' must not contain missing or non-finite values.", arg),
           call. = FALSE)
    }
    x
  }
  s_tr <- as_coord_matrix(s_train, "s_train")
  # A plain vector of length ncol(s_train) is a single query point.
  if (is.null(dim(s_new)) && is.numeric(s_new) &&
      length(s_new) == ncol(s_tr) && ncol(s_tr) > 1L) {
    s_new <- matrix(s_new, nrow = 1L)
  }
  s_te <- as_coord_matrix(s_new, "s_new")
  if (ncol(s_te) != ncol(s_tr)) {
    stop(sprintf("'s_new' must have the same number of coordinate columns as 's_train' (%d, got %d).",
                 ncol(s_tr), ncol(s_te)), call. = FALSE)
  }
  if (is.factor(y_train) || !is.numeric(y_train) || !is.null(dim(y_train))) {
    stop("'y_train' must be a numeric vector.", call. = FALSE)
  }
  y_tr <- as.numeric(y_train)
  if (length(y_tr) != nrow(s_tr)) {
    stop(sprintf("'y_train' must match nrow(s_train) (%d, got %d).",
                 nrow(s_tr), length(y_tr)), call. = FALSE)
  }
  if (anyNA(y_tr) || any(!is.finite(y_tr))) {
    stop("'y_train' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  list(s_train = s_tr, y_train = y_tr, s_new = s_te)
}

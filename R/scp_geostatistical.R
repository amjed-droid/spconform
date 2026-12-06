#' Fit a Spatial Conformal Prediction Model
#'
#' Fits a spatial prediction model on a training partition, computes nonconformity
#' scores on a spatial calibration partition, evaluates directional geometric anisotropy,
#' and precomputes spatial kernel bandwidths without immediately generating predictions.
#' Prediction intervals at arbitrary query locations can subsequently be evaluated on-demand
#' using \code{\link{predict.spconform_fit}} at any desired miscoverage level \code{alpha}.
#'
#' @param s_train Spatial coordinates of training observations: an \eqn{n \times 2}
#'   numeric matrix, a \code{data.frame} with coordinate columns, an \code{sf}
#'   point data frame, or an \code{sp} \code{SpatialPoints} object.
#' @param y_train Numeric vector of training responses, same length as
#'   \code{s_train}, or character string giving the response column name in \code{s_train}.
#' @param pred_fun Optional prediction function with signature \code{function(s_train, y_train, s_new)}
#'   or a character string specifying a built-in predictor (see \code{method}).
#'   If \code{NULL} (default), uses the built-in spatial method specified by \code{method}.
#' @param method Character string specifying the built-in spatial predictor when \code{pred_fun}
#'   is \code{NULL}: \code{"trend"} (default; 2nd-degree spatial polynomial surface),
#'   \code{"idw"} (Inverse Distance Weighting), \code{"gam"} (Thin Plate Splines), or
#'   \code{"mean"} (global mean). See \code{\link{sp_predictor}}.
#' @param coords Optional character vector of length 2 giving coordinate column
#'   names when \code{s_train} is a \code{data.frame} (e.g. \code{c("x", "y")}).
#' @param alpha Miscoverage level; prediction intervals target
#'   \eqn{1 - \alpha} coverage. Default 0.1 (90 percent intervals).
#' @param split Proportion of the training data used for model fitting; the
#'   remainder is used as the calibration set for conformal scores. Default 0.5.
#' @param bandwidth Optional spatial kernel bandwidth passed to
#'   \code{\link{spatial_kernel_weights}}; if \code{NULL}, chosen automatically.
#' @param auto_anisotropy Logical; if \code{TRUE}, tests for directional geometric
#'   anisotropy and applies affine coordinate rotation and scaling (default \code{FALSE}).
#' @param t_train,temporal_bandwidth Optional time indices (and temporal
#'   bandwidth) for spatio-temporal weighting; see \code{\link{spatial_kernel_weights}}.
#' @param k_neighbors Optional integer; number of nearest calibration neighbours
#'   to retain for localized calibration. Defaults to \code{NULL} (all units).
#' @param seed Optional integer seed for the train/calibration split, for reproducibility.
#'
#' @return An object of class \code{"spconform_fit"} (inheriting from \code{"spconform"}),
#'   ready to be queried by \code{\link{predict.spconform_fit}}.
#' @export
scp_fit <- function(s_train, y_train,
                    pred_fun = NULL,
                    method = c("trend", "idw", "gam", "mean"),
                    coords = NULL,
                    alpha = 0.1, split = 0.5,
                    bandwidth = NULL,
                    auto_anisotropy = FALSE,
                    t_train = NULL,
                    temporal_bandwidth = NULL,
                    k_neighbors = NULL,
                    seed = NULL) {
  cl <- match.call()
  method <- match.arg(method)

  # Resolve pred_fun: built-in vs user-defined
  if (is.null(pred_fun)) {
    pred_fun <- sp_predictor(method = method)
    pred_label <- method
  } else if (is.character(pred_fun) && length(pred_fun) == 1) {
    pred_label <- pred_fun
    pred_fun <- sp_predictor(method = pred_fun)
  } else {
    pred_label <- "user-defined function"
  }
  if (!is.function(pred_fun)) {
    stop("'pred_fun' must be a function, NULL, or a recognized method name.", call. = FALSE)
  }

  # Handle response column name passed as string from data.frame / sf
  if (is.character(y_train) && length(y_train) == 1 && (is.data.frame(s_train) || inherits(s_train, "sf"))) {
    if (!y_train %in% names(s_train)) {
      stop(sprintf("Response variable '%s' not found in training data.", y_train), call. = FALSE)
    }
    y_name <- y_train
    y_train <- s_train[[y_name]]
  }

  s_train_mat <- extract_spatial_coords(s_train, coords = coords, arg_name = "s_train")
  n <- nrow(s_train_mat)
  y_train <- as.numeric(y_train)

  if (anyNA(y_train)) stop("'y_train' must not contain missing values.", call. = FALSE)
  if (anyNA(s_train_mat)) stop("'s_train' must not contain missing values.", call. = FALSE)
  if (length(y_train) != n) stop("'y_train' must match nrow(s_train).", call. = FALSE)
  if (alpha <= 0 || alpha >= 1) stop("'alpha' must be in (0, 1).", call. = FALSE)
  if (split <= 0 || split >= 1) stop("'split' must be in (0, 1).", call. = FALSE)
  if (!is.null(k_neighbors) && (k_neighbors < 1)) {
    stop("'k_neighbors' must be a positive integer.", call. = FALSE)
  }
  if (!is.null(t_train) && length(t_train) != n) {
    stop("'t_train' must match nrow(s_train).", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  n_fit <- floor(split * n)
  fit_idx <- sample(seq_len(n), n_fit)
  cal_idx <- setdiff(seq_len(n), fit_idx)
  if (length(cal_idx) < 5) {
    stop("Too few calibration points; increase n or decrease 'split'.", call. = FALSE)
  }

  s_fit <- s_train_mat[fit_idx, , drop = FALSE]
  y_fit <- y_train[fit_idx]
  s_cal <- s_train_mat[cal_idx, , drop = FALSE]
  y_cal <- y_train[cal_idx]
  t_cal <- if (!is.null(t_train)) t_train[cal_idx] else NULL

  cal_pred <- pred_fun(s_fit, y_fit, s_cal)
  resid_abs <- abs(y_cal - cal_pred)

  # Optional Auto-Anisotropic Metric Alignment
  aniso_info <- NULL
  if (isTRUE(auto_anisotropy) && ncol(s_train_mat) == 2) {
    aniso_info <- estimate_anisotropic_transform(s_cal, resid_abs)
    if (isTRUE(aniso_info$is_anisotropic)) {
      T_mat <- aniso_info$transform_matrix
      s_cal_weights <- s_cal %*% T_mat
    } else {
      s_cal_weights <- s_cal
    }
  } else {
    s_cal_weights <- s_cal
  }

  # Precompute default spatial bandwidth
  if (is.null(bandwidth)) {
    ref_coords <- s_cal_weights
    if (nrow(ref_coords) > 1000) {
      sub_idx <- sample(seq_len(nrow(ref_coords)), 1000)
      pd <- stats::dist(ref_coords[sub_idx, , drop = FALSE])
    } else {
      pd <- stats::dist(ref_coords)
    }
    bandwidth <- stats::median(pd)
    if (!is.finite(bandwidth) || bandwidth <= 0) bandwidth <- 1
  }

  structure(
    list(
      s_fit = s_fit,
      y_fit = y_fit,
      s_cal = s_cal,
      y_cal = y_cal,
      t_cal = t_cal,
      s_train_mat = s_train_mat,
      s_cal_weights = s_cal_weights,
      resid_abs = resid_abs,
      cal_pred = cal_pred,
      pred_fun = pred_fun,
      method = pred_label,
      bandwidth = bandwidth,
      temporal_bandwidth = temporal_bandwidth,
      k_neighbors = k_neighbors,
      alpha = alpha,
      anisotropy = aniso_info,
      n_total = n,
      type = "geostatistical",
      call = cl
    ),
    class = c("spconform_fit", "spconform")
  )
}

#' Locally Weighted Split Conformal Prediction for Geostatistical (Point-Referenced) Data
#'
#' Constructs distribution-free prediction intervals at new spatial (or
#' spatio-temporal) locations by combining split conformal prediction with
#' spatial-distance kernel weights. Provides built-in spatial point predictors
#' (spatial polynomial trend surfaces, IDW, GAM) so users are never forced to
#' manually write predictive model wrappers. Natively supports simple feature
#' (\code{sf}) points, \code{sp} SpatialPoints, data frames with coordinates, or raw matrices.
#' If \code{s0 = NULL}, returns a fitted \code{\link{scp_fit}} model that can be queried
#' on demand with \code{\link{predict.spconform_fit}}.
#'
#' @inheritParams scp_fit
#' @param s0 Optional spatial coordinates at which prediction intervals are desired: an
#'   \eqn{m \times 2} numeric matrix, \code{data.frame}, \code{sf} point object,
#'   or \code{sp} object. If \code{NULL}, returns a fitted model of class \code{"spconform_fit"}.
#' @param t0 Optional time indices at target locations \code{s0}.
#'
#' @return An object of class \code{"spconform"} (or \code{"spconform_fit"} if \code{s0 = NULL}).
#' @export
#' @param parallel Logical; if \code{TRUE}, parallelizes spatial kernel weight computation
#'   and interval evaluation across multiple CPU cores. Default is \code{FALSE}.
#' @param n_cores Optional integer; number of worker CPU cores to use when \code{parallel = TRUE}.
#'   Defaults to \code{max(1, parallel::detectCores() - 1)}.
#' @param batch_size Integer; batch size for block distance computation (default 2000).
#' @export
scp_geostatistical <- function(s_train, y_train, s0 = NULL,
                               pred_fun = NULL,
                               method = c("trend", "idw", "gam", "mean"),
                               coords = NULL,
                               alpha = 0.1, split = 0.5,
                               bandwidth = NULL,
                               auto_anisotropy = FALSE,
                               t_train = NULL, t0 = NULL,
                               temporal_bandwidth = NULL,
                               k_neighbors = NULL,
                               parallel = FALSE,
                               n_cores = NULL,
                               batch_size = 2000,
                               seed = NULL) {
  cl <- match.call()
  method <- match.arg(method)

  if (!is.null(s0)) {
    s0_mat <- extract_spatial_coords(s0, coords = coords, arg_name = "s0")
    if (anyNA(s0_mat)) stop("'s0' must not contain missing values.", call. = FALSE)
    if (!is.null(t0) && nrow(s0_mat) != length(t0)) {
      stop("'t0' must have length equal to nrow(s0).", call. = FALSE)
    }
  }

  fit <- scp_fit(
    s_train = s_train, y_train = y_train,
    pred_fun = pred_fun, method = method, coords = coords,
    alpha = alpha, split = split, bandwidth = bandwidth,
    auto_anisotropy = auto_anisotropy, t_train = t_train,
    temporal_bandwidth = temporal_bandwidth, k_neighbors = k_neighbors,
    seed = seed
  )

  if (is.null(s0)) {
    fit$call <- cl
    return(fit)
  }

  pred_out <- stats::predict(
    object = fit, newdata = s0_mat, alpha = alpha,
    coords = coords, k_neighbors = k_neighbors,
    t_new = t0, parallel = parallel, n_cores = n_cores,
    batch_size = batch_size, interval = "prediction"
  )
  pred_out$call <- cl
  pred_out
}

#' Estimate Spatial Anisotropy Transformation Matrix
#'
#' Evaluates directional semivariance across azimuth orientations and constructs
#' an affine transformation matrix to rotate and scale coordinates, eliminating
#' spatial geometric anisotropy.
#'
#' @param coords Numeric matrix of 2D spatial coordinates (\eqn{n \times 2}).
#' @param residuals Numeric vector of prediction residuals or nonconformity scores.
#' @param p_threshold Significance threshold for declaring anisotropy (default 0.05).
#' @param ratio_threshold Minimum geometric anisotropy ratio to trigger transformation (default 1.25).
#'
#' @return A list with components:
#' \describe{
#'   \item{is_anisotropic}{Logical; \code{TRUE} if significant anisotropy is detected.}
#'   \item{ratio}{Geometric anisotropy ratio (\eqn{\lambda \ge 1}).}
#'   \item{principal_angle}{Principal continuity direction in degrees (0, 45, 90, 135).}
#'   \item{transform_matrix}{2x2 affine transformation matrix.}
#'   \item{p_value}{P-value from directional ANOVA.}
#' }
#' @keywords internal
estimate_anisotropic_transform <- function(coords, residuals, p_threshold = 0.05, ratio_threshold = 1.25) {
  coords <- as.matrix(coords)
  residuals <- as.numeric(residuals)
  n <- nrow(coords)

  if (ncol(coords) != 2 || n < 15) {
    return(list(
      is_anisotropic = FALSE,
      ratio = 1.0,
      principal_angle = 0,
      transform_matrix = diag(2),
      p_value = 1.0
    ))
  }

  aniso_res <- if (exists("spatial_anisotropy", mode = "function")) {
    tryCatch(
      get("spatial_anisotropy")(object = residuals, coords = coords, target = "residuals"),
      error = function(e) NULL
    )
  } else {
    NULL
  }

  if (is.null(aniso_res)) {
    return(list(
      is_anisotropic = FALSE,
      ratio = 1.0,
      principal_angle = 0,
      transform_matrix = diag(2),
      p_value = 1.0
    ))
  }

  ratio <- aniso_res$anisotropy_ratio
  p_val <- aniso_res$p_value
  princ_angle <- aniso_res$principal_angle

  is_aniso <- (p_val < p_threshold) || (ratio >= ratio_threshold)

  if (isTRUE(is_aniso)) {
    theta_rad <- princ_angle * pi / 180
    R_mat <- matrix(c(cos(theta_rad), sin(theta_rad),
                      -sin(theta_rad), cos(theta_rad)), 2, 2)
    S_mat <- diag(c(1, ratio))
    T_mat <- R_mat %*% S_mat
  } else {
    T_mat <- diag(2)
  }

  list(
    is_anisotropic = is_aniso,
    ratio = ratio,
    principal_angle = princ_angle,
    transform_matrix = T_mat,
    p_value = p_val
  )
}

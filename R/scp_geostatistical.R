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
#' @param coords Optional character vector of at least 2 distinct
#'   coordinate column names when \code{s_train} is a \code{data.frame}
#'   (e.g. \code{c("x", "y")}). Required when the data frame has no
#'   recognised coordinate column names; all columns are never used
#'   silently (that could include the response).
#' @param alpha Miscoverage level; prediction intervals target
#'   \eqn{1 - \alpha} coverage. Default 0.1 (90 percent intervals).
#' @param split Proportion of the training data used for model fitting; the
#'   remainder is used as the calibration set for conformal scores. Default 0.5.
#' @param bandwidth Optional spatial kernel bandwidth passed to
#'   \code{\link{spatial_kernel_weights}}; if \code{NULL}, chosen automatically.
#' @param auto_anisotropy Logical; if \code{TRUE}, screens for
#'   directional geometric anisotropy and applies affine coordinate
#'   rotation and scaling (default \code{FALSE}). The transform is
#'   estimated from the fitting partition only (in-sample residuals
#'   there), never from calibration scores, so the calibration set is
#'   not used to choose its own metric. It is a heuristic screen: the
#'   directional p-value treats dependent pairs as independent and is
#'   optimistic. Combining it with \code{weighting = "exact"} downgrades
#'   to local weighting with a warning, because a data-chosen metric
#'   does not satisfy weighted exchangeability.
#' @param t_train,temporal_bandwidth Optional time indices (and temporal
#'   bandwidth) for spatio-temporal weighting; see \code{\link{spatial_kernel_weights}}.
#' @param k_neighbors Optional integer; number of nearest calibration neighbours
#'   to retain for localized calibration. Defaults to \code{NULL} (all units).
#' @param seed Optional integer seed for the train/calibration split, for reproducibility.
#' @param weighting Either \code{"local"} (default) or \code{"exact"}; see
#'   \code{\link{conformal_quantile}}.
#' @param calibration Calibration strategy: \code{"split"} (default),
#'   \code{"cv+"} (K-fold CV+, recommended for small samples and short
#'   sliding windows), or \code{"jackknife+"} (leave-one-out CV+).
#'   CV+/jackknife+ use every observation for both fitting and
#'   calibration, avoiding the instability of a tiny calibration set.
#'   CV+ folds are deterministic spatial blocks (recursive median
#'   splits of the coordinates, plus standardised time when
#'   \code{t_train} is supplied), not random folds, so neighbouring
#'   points are not split across fitting and calibration; this reduces
#'   the optimistic residuals random folds give under spatial
#'   dependence, at the cost of harder (more extrapolative) folds.
#'   Jackknife+ remains leave-one-out and therefore still leaks
#'   spatial neighbours into fitting; treat its intervals as
#'   optimistic under strong spatial dependence. The locally weighted
#'   CV+/jackknife+ combination is heuristic and does not inherit the
#'   distribution-free guarantee of plain CV+.
#' @param nfolds Number of folds for \code{calibration = "cv+"}
#'   (default 5). Ignored (not even validated) for split and
#'   jackknife+. Values above \code{n} are capped at \code{n} with a
#'   warning.
#' @param scale_coords Logical; if \code{TRUE}, standardise each
#'   coordinate column using the means/standard deviations of the
#'   fitting partition only for split calibration (all supplied
#'   training coordinates for CV+/jackknife+, where every observation
#'   is in some training fold; query locations are never used) before
#'   computing distances and weights. This is an unsupervised
#'   (coordinates-only) use of the calibration locations. Recommended when
#'   coordinates mix units or scales (e.g. kilometres horizontally
#'   and metres vertically, or space with time/elevation). Default
#'   \code{FALSE} for backward compatibility. When \code{TRUE},
#'   \code{bandwidth} is interpreted in standardised units.
#' @param coord_weights Optional positive numeric vector, one weight
#'   per coordinate column, multiplying the (possibly standardised)
#'   coordinates before distance computation. Larger values make that
#'   dimension matter more in the local weights.
#'
#' @details
#' Coverage is sensitive to \code{bandwidth} under spatial
#' heteroskedasticity: a bandwidth that is too small leaves too
#' little effective calibration mass near each target, while a very
#' large bandwidth approaches global (unweighted) calibration and
#' loses local adaptivity. The automatic default (median pairwise
#' calibration distance) is deliberately wide. Use
#' \code{\link{select_bandwidth}} for spatial-block selection, and
#' check local behaviour with \code{\link{diagnose}}.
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
                    seed = NULL,
                    weighting = c("local", "exact"),
                    calibration = c("split", "cv+", "jackknife+"),
                    nfolds = 5,
                    scale_coords = FALSE,
                    coord_weights = NULL) {
  cl <- match.call()
  method <- match.arg(method)
  weighting <- match.arg(weighting)
  calibration <- match.arg(calibration)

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
  if (is.factor(y_train) || is.character(y_train) || is.logical(y_train) ||
      !is.numeric(y_train)) {
    stop(paste0("'y_train' must be a numeric vector (factors would be ",
                "silently converted to level codes)."), call. = FALSE)
  }
  y_train <- as.numeric(y_train)

  if (any(!is.finite(y_train))) {
    stop("'y_train' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (any(!is.finite(s_train_mat))) {
    stop("'s_train' must not contain missing or non-finite values.",
         call. = FALSE)
  }
  if (length(y_train) != n) stop("'y_train' must match nrow(s_train).", call. = FALSE)
  if (n < 4L) {
    stop("Need at least 4 training observations.", call. = FALSE)
  }
  if (!is.logical(auto_anisotropy) || length(auto_anisotropy) != 1L ||
      is.na(auto_anisotropy)) {
    stop("'auto_anisotropy' must be TRUE or FALSE.", call. = FALSE)
  }
  check_scalar(alpha, "alpha", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  check_scalar(split, "split", lower = 0, upper = 1,
               open_lower = TRUE, open_upper = TRUE)
  if (!is.null(bandwidth)) {
    check_scalar(bandwidth, "bandwidth", lower = 0, open_lower = TRUE)
  }
  if (!is.null(temporal_bandwidth)) {
    check_scalar(temporal_bandwidth, "temporal_bandwidth",
                 lower = 0, open_lower = TRUE)
  }
  if (!is.null(k_neighbors)) {
    k_neighbors <- check_positive_integer(k_neighbors, "k_neighbors")
  }
  if (calibration == "cv+") {
    nfolds <- check_positive_integer(nfolds, "nfolds")
    if (nfolds < 2L) stop("'nfolds' must be at least 2.", call. = FALSE)
    if (nfolds > n) {
      warning(sprintf(
        "'nfolds' = %d exceeds n = %d; capping at n (leave-one-out folds).",
        nfolds, n), call. = FALSE)
      nfolds <- n
    }
  }
  if (!is.logical(scale_coords) || length(scale_coords) != 1L ||
      is.na(scale_coords)) {
    stop("'scale_coords' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(coord_weights)) {
    if (!is.numeric(coord_weights) ||
        length(coord_weights) != ncol(s_train_mat) ||
        anyNA(coord_weights) || any(!is.finite(coord_weights)) ||
        any(coord_weights <= 0)) {
      stop(paste0("'coord_weights' must be a positive finite numeric ",
                  "vector with one entry per coordinate column."),
           call. = FALSE)
    }
  }
  if (!is.null(seed)) {
    check_scalar(seed, "seed")
    if (seed != floor(seed) || abs(seed) > .Machine$integer.max) {
      stop(sprintf("'seed' must be an integer with absolute value at most %d.",
                   .Machine$integer.max), call. = FALSE)
    }
    seed <- as.integer(seed)
  }
  if (!is.null(t_train)) {
    if (!is.numeric(t_train) || any(!is.finite(t_train))) {
      stop("'t_train' must be a numeric vector of finite values.",
           call. = FALSE)
    }
    if (length(t_train) != n) {
      stop("'t_train' must match nrow(s_train).", call. = FALSE)
    }
  } else if (!is.null(temporal_bandwidth)) {
    warning(paste0("'temporal_bandwidth' supplied without 't_train'; ",
                   "it will be ignored."), call. = FALSE)
    temporal_bandwidth <- NULL
  }
  if (calibration != "split" && weighting == "exact") {
    warning(paste0("'weighting = \"exact\"' is only available for split ",
                   "calibration; using local weighting with ",
                   calibration, "."), call. = FALSE)
    weighting <- "local"
  }
  if (isTRUE(auto_anisotropy) && weighting == "exact") {
    warning(paste0("'auto_anisotropy' chooses the metric from the data, ",
                   "which does not satisfy weighted exchangeability; ",
                   "using local weighting instead of \"exact\"."),
            call. = FALSE)
    weighting <- "local"
  }

  # Preserve the user's RNG state when a seed is supplied.
  if (!is.null(seed)) {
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
  }

  # For split calibration, decide the fitting partition first so that
  # coordinate scaling parameters come from the fitting part only
  # (no calibration coordinates, no query locations). For CV+ /
  # jackknife+ every observation is in some training fold, so scaling
  # uses all supplied training coordinates (unsupervised, no response).
  split_fit_idx <- NULL
  if (calibration == "split") {
    n_fit0 <- floor(split * n)
    if (n_fit0 >= 2L && n - n_fit0 >= 2L) {
      split_fit_idx <- sample(seq_len(n), n_fit0)
    }
  }
  scale_rows <- if (!is.null(split_fit_idx)) {
    s_train_mat[split_fit_idx, , drop = FALSE]
  } else {
    s_train_mat
  }
  coord_center <- if (scale_coords) colMeans(scale_rows) else rep(0, ncol(s_train_mat))
  coord_scale <- if (scale_coords) {
    apply(scale_rows, 2, stats::sd)
  } else {
    rep(1, ncol(s_train_mat))
  }
  coord_scale[!is.finite(coord_scale) | coord_scale <= 0] <- 1
  if (is.null(coord_weights)) coord_weights <- rep(1, ncol(s_train_mat))
  transform_coords <- function(s) {
    sweep(sweep(as.matrix(s), 2, coord_center, "-"), 2,
          coord_scale / coord_weights, "/")
  }

  fold_id <- NULL
  fold_train_idx <- NULL
  fit_idx <- NULL
  if (calibration == "split") {
    n_fit <- floor(split * n)
    if (n_fit < 2L) {
      stop(paste0("Too few fitting points (n_fit = ", n_fit, "); increase ",
                  "n or 'split', or use calibration = \"cv+\"."),
           call. = FALSE)
    }
    fit_idx <- if (!is.null(split_fit_idx)) split_fit_idx else sample(seq_len(n), n_fit)
    cal_idx <- setdiff(seq_len(n), fit_idx)
    if (length(cal_idx) < 2) {
      stop(paste0("Too few calibration points; increase n, decrease ",
                  "'split', or use calibration = \"cv+\"."), call. = FALSE)
    }
    if (length(cal_idx) < 10) {
      warning(sprintf(
        paste0("Calibration set is very small (n_cal = %d); interval ",
               "widths may be unstable. Consider calibration = \"cv+\" ",
               "or \"jackknife+\" for small samples / short windows."),
        length(cal_idx)), call. = FALSE)
    }
    s_fit <- s_train_mat[fit_idx, , drop = FALSE]
    y_fit <- y_train[fit_idx]
    s_cal <- s_train_mat[cal_idx, , drop = FALSE]
    y_cal <- y_train[cal_idx]
    t_cal <- if (!is.null(t_train)) t_train[cal_idx] else NULL
  } else {
    k_folds <- if (calibration == "jackknife+") n else min(nfolds, n)
    if (k_folds < 2L) stop("Need at least 2 observations for CV+.", call. = FALSE)
    if (calibration == "jackknife+" && n > 200) {
      warning(paste0("jackknife+ refits the predictor n times; with ",
                     "n = ", n, " this may be slow. Consider ",
                     "calibration = \"cv+\"."), call. = FALSE)
    }
    fold_id <- if (calibration == "jackknife+") {
      seq_len(n)
    } else {
      # Deterministic spatial-block folds (recursive median splits),
      # not random folds: neighbours stay in the same block, and the
      # result does not depend on RNG state or on 'seed'.
      block_coords <- transform_coords(s_train_mat)
      if (!is.null(t_train)) {
        t_sd <- stats::sd(t_train)
        block_coords <- cbind(block_coords,
                              (t_train - mean(t_train)) /
                                if (is.finite(t_sd) && t_sd > 0) t_sd else 1)
      }
      spatial_block_folds(block_coords, k_folds)
    }
    fold_train_idx <- lapply(seq_len(k_folds), function(k) which(fold_id != k))
    s_fit <- s_train_mat
    y_fit <- y_train
    s_cal <- s_train_mat
    y_cal <- y_train
    t_cal <- t_train
    nfolds <- k_folds
  }

  # Default temporal bandwidth: median gap between distinct times.
  if (!is.null(t_train) && is.null(temporal_bandwidth)) {
    ut <- sort(unique(t_train))
    temporal_bandwidth <- if (length(ut) > 1) stats::median(diff(ut)) else 1
    if (!is.finite(temporal_bandwidth) || temporal_bandwidth <= 0) {
      temporal_bandwidth <- 1
    }
  }

  if (calibration == "split") {
    cal_pred <- validate_prediction(
      pred_fun(s_fit, y_fit, s_cal), nrow(s_cal), "pred_fun")
  } else {
    cal_pred <- numeric(n)
    for (k in seq_len(nfolds)) {
      tr <- fold_train_idx[[k]]
      te <- which(fold_id == k)
      cal_pred[te] <- validate_prediction(
        pred_fun(s_train_mat[tr, , drop = FALSE], y_train[tr],
                 s_train_mat[te, , drop = FALSE]),
        length(te), "pred_fun")
    }
  }
  resid_abs <- abs(y_cal - cal_pred)

  # Optional auto-anisotropic metric alignment (on scaled coords).
  # The transform is estimated from the FITTING partition only, using
  # in-sample residuals there, never from calibration scores: choosing
  # the metric on the calibration set and then calibrating on it
  # breaks the exchangeability the intervals rely on. For
  # CV+/jackknife+ there is no single fitting partition, so the first
  # fold's training set is used and the result stays a heuristic.
  s_cal_scaled <- transform_coords(s_cal)
  aniso_info <- NULL
  if (isTRUE(auto_anisotropy) && ncol(s_train_mat) == 2) {
    est_idx <- if (calibration == "split") {
      fit_idx
    } else {
      fold_train_idx[[1]]
    }
    est_pred <- validate_prediction(
      pred_fun(s_train_mat[est_idx, , drop = FALSE], y_train[est_idx],
               s_train_mat[est_idx, , drop = FALSE]),
      length(est_idx), "pred_fun")
    aniso_info <- estimate_anisotropic_transform(
      transform_coords(s_train_mat[est_idx, , drop = FALSE]),
      abs(y_train[est_idx] - est_pred))
    aniso_info$estimated_on <- if (calibration == "split") {
      "fitting partition"
    } else {
      "first fold training set"
    }
    if (isTRUE(aniso_info$is_anisotropic)) {
      T_mat <- aniso_info$transform_matrix
      s_cal_weights <- s_cal_scaled %*% T_mat
    } else {
      s_cal_weights <- s_cal_scaled
    }
  } else {
    if (isTRUE(auto_anisotropy) && ncol(s_train_mat) != 2) {
      warning(paste0("'auto_anisotropy' is only implemented for 2 ",
                     "coordinate columns; ignoring it."), call. = FALSE)
    }
    s_cal_weights <- s_cal_scaled
  }
  if (!is.null(k_neighbors) && k_neighbors > length(resid_abs)) {
    warning(sprintf(
      "'k_neighbors' = %d exceeds the calibration size %d; all calibration points will be used.",
      k_neighbors, length(resid_abs)), call. = FALSE)
  }

  # Precompute default spatial bandwidth
  if (is.null(bandwidth)) {
    ref_coords <- s_cal_weights
    if (nrow(ref_coords) > 1000) {
      sub_idx <- unique(round(seq(1, nrow(ref_coords), length.out = 1000)))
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
      weighting = weighting,
      calibration = calibration,
      nfolds = if (calibration == "split") NULL else nfolds,
      fold_id = fold_id,
      fold_train_idx = fold_train_idx,
      scale_coords = scale_coords,
      coord_center = coord_center,
      coord_scale = coord_scale,
      coord_weights = coord_weights,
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
                               seed = NULL,
                               weighting = c("local", "exact"),
                               calibration = c("split", "cv+", "jackknife+"),
                               nfolds = 5,
                               scale_coords = FALSE,
                               coord_weights = NULL) {
  cl <- match.call()
  method <- match.arg(method)
  weighting <- match.arg(weighting)
  calibration <- match.arg(calibration)

  if (!is.logical(parallel) || length(parallel) != 1L || is.na(parallel)) {
    stop("'parallel' must be TRUE or FALSE.", call. = FALSE)
  }
  batch_size <- check_positive_integer(batch_size, "batch_size")
  if (!is.null(n_cores)) {
    n_cores <- check_positive_integer(n_cores, "n_cores")
  }
  if (!is.null(t0) && is.null(t_train)) {
    warning(paste0("'t0' supplied without 't_train'; temporal weighting ",
                   "cannot be applied and 't0' will be ignored."),
            call. = FALSE)
    t0 <- NULL
  }
  if (!is.null(t_train) && !is.null(s0) && is.null(t0)) {
    warning(paste0("'t_train' supplied but 't0' is NULL; predictions ",
                   "will use spatial weights only."), call. = FALSE)
  }
  if (!is.null(s0)) {
    s0_mat <- extract_spatial_coords(s0, coords = coords, arg_name = "s0")
    if (any(!is.finite(s0_mat))) {
      stop("'s0' must not contain missing or non-finite values.",
           call. = FALSE)
    }
    if (!is.null(t0)) {
      if (!is.numeric(t0) || any(!is.finite(t0))) {
        stop("'t0' must be a numeric vector of finite values.",
             call. = FALSE)
      }
      if (nrow(s0_mat) != length(t0)) {
        stop("'t0' must have length equal to nrow(s0).", call. = FALSE)
      }
    }
  }

  fit <- scp_fit(
    s_train = s_train, y_train = y_train,
    pred_fun = pred_fun, method = method, coords = coords,
    alpha = alpha, split = split, bandwidth = bandwidth,
    auto_anisotropy = auto_anisotropy, t_train = t_train,
    temporal_bandwidth = temporal_bandwidth, k_neighbors = k_neighbors,
    seed = seed, weighting = weighting,
    calibration = calibration, nfolds = nfolds,
    scale_coords = scale_coords, coord_weights = coord_weights
  )

  if (is.null(s0)) {
    fit$call <- cl
    return(fit)
  }

  pred_out <- stats::predict(
    object = fit, newdata = s0_mat, alpha = alpha,
    coords = coords, k_neighbors = k_neighbors,
    t_new = t0, parallel = parallel, n_cores = n_cores,
    # Pass the weighting actually stored by scp_fit (it may have been
    # downgraded from "exact" to "local" for CV+/jackknife+ or
    # auto_anisotropy), never the originally requested value.
    batch_size = batch_size, weighting = fit$weighting,
    interval = "prediction"
  )
  pred_out$call <- cl
  pred_out
}

#' Estimate Spatial Anisotropy Transformation Matrix
#'
#' Evaluates directional semivariance across azimuth orientations and constructs
#' an affine transformation matrix to rotate and scale coordinates, reducing
#' spatial geometric anisotropy. Heuristic screen only: semivariance is
#' computed on absolute residuals in coarse 45-degree direction bins and
#' the p-value treats dependent pairs as independent, so it is
#' optimistic. At most 200 points (deterministic evenly spaced
#' subsample) are used, capping the pair count before any pair vectors
#' are built.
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
  if (!is.numeric(coords) || !is.numeric(residuals)) {
    return(list(is_anisotropic = FALSE, ratio = 1.0, principal_angle = 0,
                transform_matrix = diag(2), p_value = 1.0,
                directional_semivariance = NULL, source = "internal"))
  }
  coords <- as.matrix(coords)
  residuals <- as.numeric(residuals)
  n <- nrow(coords)

  empty_result <- list(
    is_anisotropic = FALSE,
    ratio = 1.0,
    principal_angle = 0,
    transform_matrix = diag(2),
    p_value = 1.0,
    directional_semivariance = NULL,
    source = "internal"
  )
  if (ncol(coords) != 2 || n < 15 || length(residuals) != n ||
      any(!is.finite(coords)) || any(!is.finite(residuals))) {
    return(empty_result)
  }

  # Cap the POINT count before building any pair vectors: 200 points
  # give at most 19900 pairs. Building n^2 index vectors first and
  # capping afterwards (the previous code) could exhaust memory for
  # large n before the cap was ever applied. Deterministic subsample,
  # no RNG use.
  if (n > 200L) {
    sub <- unique(round(seq(1, n, length.out = 200)))
    coords <- coords[sub, , drop = FALSE]
    residuals <- residuals[sub]
    n <- nrow(coords)
  }
  idx_i <- rep(seq_len(n), times = n)
  idx_j <- rep(seq_len(n), each = n)
  keep <- idx_i < idx_j
  idx_i <- idx_i[keep]; idx_j <- idx_j[keep]
  dx <- coords[idx_j, 1] - coords[idx_i, 1]
  dy <- coords[idx_j, 2] - coords[idx_i, 2]
  dist_ij <- sqrt(dx^2 + dy^2)
  sq_diff <- (residuals[idx_j] - residuals[idx_i])^2

  # Compare directions at comparable lags: short-to-medium pairs only.
  lag_cut <- stats::median(dist_ij[dist_ij > 0])
  if (!is.finite(lag_cut) || lag_cut <= 0) return(empty_result)
  use <- dist_ij > 0 & dist_ij <= lag_cut
  if (sum(use) < 40) use <- dist_ij > 0
  dx <- dx[use]; dy <- dy[use]; sq_diff <- sq_diff[use]

  # Direction bins centred at 0, 45, 90, 135 degrees (mod 180).
  angle_deg <- (atan2(dy, dx) * 180 / pi) %% 180
  centres <- c(0, 45, 90, 135)
  bin <- apply(abs(outer(angle_deg, centres, "-")), 1, function(d) {
    d <- pmin(d, 180 - d)
    which.min(d)
  })

  gamma <- tapply(sq_diff, bin, function(v) 0.5 * mean(v))
  counts <- tapply(sq_diff, bin, length)
  if (length(gamma) < 4 || any(counts < 10) || any(!is.finite(gamma)) ||
      min(gamma) <= 0) {
    return(empty_result)
  }
  gamma <- as.numeric(gamma[order(as.integer(names(gamma)))])

  ratio <- sqrt(max(gamma) / min(gamma))
  principal_angle <- centres[which.min(gamma)]

  # Approximate directional test. Pairs are dependent, so treat the
  # p-value as a screening device alongside the ratio threshold.
  p_val <- tryCatch(
    stats::oneway.test(sq_diff ~ factor(bin), var.equal = FALSE)$p.value,
    error = function(e) 1.0
  )
  if (!is.finite(p_val)) p_val <- 1.0

  is_aniso <- isTRUE(ratio >= ratio_threshold && p_val < p_threshold)
  if (is_aniso) {
    theta <- principal_angle * pi / 180
    # Row-vector transform: scale the principal (long-continuity)
    # coordinate down by 'ratio' so distances along it count less.
    T_mat <- matrix(c(cos(theta) / ratio, sin(theta) / ratio,
                      -sin(theta), cos(theta)), nrow = 2, ncol = 2)
  } else {
    T_mat <- diag(2)
  }

  list(
    is_anisotropic = is_aniso,
    ratio = ratio,
    principal_angle = principal_angle,
    transform_matrix = T_mat,
    p_value = p_val,
    directional_semivariance = stats::setNames(gamma, paste0(centres, "deg")),
    source = "internal"
  )
}

#' Deterministic Spatial-Block Fold Assignment (internal)
#'
#' Assigns observations to \code{k} spatially contiguous blocks by
#' recursively splitting the currently largest block at the median of
#' its widest coordinate dimension. Deterministic (no RNG), so CV+
#' folds do not depend on seed or RNG state, and neighbouring points
#' tend to share a fold instead of leaking across fitting/calibration.
#'
#' @param coords Numeric coordinate matrix (already scaled as desired).
#' @param k Number of blocks, between 2 and \code{nrow(coords)}.
#' @return Integer fold id per row, in \code{1..k}.
#' @keywords internal
spatial_block_folds <- function(coords, k) {
  coords <- as.matrix(coords)
  n <- nrow(coords)
  k <- as.integer(k)
  if (k <= 1L) return(rep(1L, n))
  if (k >= n) return(seq_len(n))
  blocks <- list(seq_len(n))
  while (length(blocks) < k) {
    sizes <- lengths(blocks)
    # Split the largest block that can still be split.
    cand <- order(sizes, decreasing = TRUE)
    split_done <- FALSE
    for (b in cand) {
      idx <- blocks[[b]]
      if (length(idx) < 2L) next
      sub <- coords[idx, , drop = FALSE]
      ranges <- apply(sub, 2, function(v) max(v) - min(v))
      dim_split <- which.max(ranges)
      ord <- idx[order(coords[idx, dim_split], idx)]
      half <- floor(length(ord) / 2)
      if (half < 1L || half >= length(ord)) next
      blocks[[b]] <- ord[seq_len(half)]
      blocks[[length(blocks) + 1L]] <- ord[(half + 1L):length(ord)]
      split_done <- TRUE
      break
    }
    if (!split_done) break
  }
  fold_id <- integer(n)
  for (b in seq_along(blocks)) fold_id[blocks[[b]]] <- b
  fold_id
}

test_that("spatial_kernel_weights returns valid weights", {
  set.seed(1)
  s <- matrix(runif(20), ncol = 2)
  s0 <- c(0.5, 0.5)
  w <- spatial_kernel_weights(s0, s)
  expect_length(w, nrow(s))
  expect_true(all(w >= 0 & w <= 1))
})

test_that("scp_geostatistical achieves roughly nominal coverage", {
  set.seed(42)
  n <- 400
  s <- matrix(runif(2 * n), ncol = 2)
  f <- function(s) sin(4 * s[, 1]) + cos(3 * s[, 2])
  y <- f(s) + rnorm(n, sd = 0.3)

  idx <- sample(n, 300)
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[-idx, ]; y_test <- y[-idx]

  pred_fun <- function(s_train, y_train, s_new) {
    fit <- lm(y_train ~ s_train[, 1] + s_train[, 2] +
                I(s_train[, 1]^2) + I(s_train[, 2]^2))
    cbind(1, s_new[, 1], s_new[, 2], s_new[, 1]^2, s_new[, 2]^2) %*% coef(fit)
  }

  out <- scp_geostatistical(s_train, y_train, s_test, pred_fun,
                             alpha = 0.1, seed = 7)

  expect_s3_class(out, "spconform")
  expect_equal(length(out$pred), nrow(s_test))
  expect_true(all(out$upper >= out$lower))

  cov <- coverage_report(out, y_test)
  # allow generous tolerance given small-sample / kernel approx
  expect_gt(cov$coverage, 0.70)
})

test_that("areal_neighbor_weights gives zero self-weight and decays with hops", {
  n <- 5
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  w <- areal_neighbor_weights(1, adj)
  expect_equal(w[1], 0)
  expect_true(w[2] > w[3])
  expect_true(w[3] > w[4])
})

test_that("scp_areal returns valid intervals with default predictor", {
  set.seed(2)
  n <- 30
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  y <- cumsum(rnorm(n)) + rnorm(n, sd = 0.2)

  out <- scp_areal(y, adjacency = adj, alpha = 0.2)
  expect_s3_class(out, "spconform")
  expect_equal(out$type, "areal")
  expect_true(all(out$upper >= out$lower))

  cov <- coverage_report(out, y)
  expect_gt(cov$coverage, 0.5)
})

test_that("input validation errors fire correctly", {
  expect_error(scp_geostatistical(matrix(1:4, 2), 1:3, matrix(1:2, 1), function(...) 1))
  expect_error(scp_areal(1:5, adjacency = matrix(0, 4, 4)))
})

test_that("S3 methods for spconform work correctly", {
  set.seed(123)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te <- matrix(runif(20), ncol = 2)
  y_te <- rnorm(10)

  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))
  out <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, seed = 1)

  # print & summary
  expect_output(print(out))
  expect_output(summary(out))

  # as.data.frame
  df <- as.data.frame(out)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), nrow(s_te))
  expect_true(all(c("pred", "lower", "upper", "width") %in% names(df)))

  # predict
  p_none <- predict(out, interval = "none")
  expect_equal(p_none, out$pred)
  p_mat <- predict(out, interval = "prediction")
  expect_true(is.matrix(p_mat))
  expect_equal(colnames(p_mat), c("fit", "lwr", "upr"))
  expect_equal(p_mat[, "fit"], out$pred)

  # residuals
  res_raw <- residuals(out, y_te, type = "response")
  expect_equal(res_raw, y_te - out$pred)
  res_abs <- residuals(out, y_te, type = "abs")
  expect_equal(res_abs, abs(y_te - out$pred))
  expect_error(residuals(out))

  # plot
  pdf(NULL)
  expect_silent(plot(out, y_true = y_te))
  dev.off()
})

test_that("diagnose suite returns classed object and supports plot/print", {
  set.seed(123)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te <- matrix(runif(20), ncol = 2)
  y_te <- rnorm(10)

  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))
  out <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, seed = 1)

  diag_res <- diagnose(out, y_te, s_te, plot = FALSE)
  expect_s3_class(diag_res, "spconform_diagnose")
  expect_true(!is.null(diag_res$marginal))
  expect_true(!is.null(diag_res$conditional))
  expect_true(!is.null(diag_res$boundary))
  expect_true(!is.null(diag_res$scores))

  # print method
  expect_output(print(diag_res))

  # plot method
  pdf(NULL)
  expect_silent(plot(diag_res))
  dev.off()
})



test_that("v0.1.2: single vector query point s0 works without error", {
  set.seed(42)
  s_tr <- matrix(runif(20), ncol = 2)
  y_tr <- rnorm(10)
  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))

  # Single point query as a numeric vector (was a fatal dimension bug in v0.1.1)
  s0_vec <- c(0.45, 0.65)
  expect_warning(
    out_single <- scp_geostatistical(s_tr, y_tr, s0_vec, pfun, alpha = 0.1, seed = 1),
    "very small"
)
  expect_s3_class(out_single, "spconform")
  expect_equal(length(out_single$pred), 1)
  expect_true(out_single$upper >= out_single$lower)
})

test_that("v0.1.2: coverage_report computes Winkler Score and checks length mismatch", {
  set.seed(123)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te <- matrix(runif(20), ncol = 2)
  y_te <- rnorm(10)
  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))
  out <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, seed = 1)

  rep_res <- coverage_report(out, y_te)
  expect_true("winkler_score" %in% names(rep_res))
  expect_true(is.numeric(rep_res$winkler_score))
  expect_false(is.na(rep_res$winkler_score))

  # Length mismatch error
  expect_error(coverage_report(out, y_te[1:5]), "length")

  # Missing values handling
  y_te_na <- y_te
  y_te_na[1] <- NA
  rep_na_true <- coverage_report(out, y_te_na, na.rm = TRUE)
  expect_true(is.numeric(rep_na_true$coverage))
  expect_false(is.na(rep_na_true$coverage))

  rep_na_false <- coverage_report(out, y_te_na, na.rm = FALSE)
  expect_true(is.na(rep_na_false$coverage))
  expect_true(is.na(rep_na_false$winkler_score))
})

test_that("v0.1.2: k_neighbors parameter accelerates and functions correctly", {
  set.seed(99)
  n <- 50
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- rnorm(n)
  s_te <- matrix(runif(10), ncol = 2)
  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))

  out_knn <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, k_neighbors = 15, seed = 42)
  expect_s3_class(out_knn, "spconform")
  expect_equal(length(out_knn$pred), 5)
  expect_true(all(out_knn$upper >= out_knn$lower))
})

test_that("v0.1.2: defensive input validation detects NAs and bad arguments", {
  s_good <- matrix(1:4, 2, 2)
  y_good <- c(1, 2)
  pfun <- function(...) c(1, 1)

  # NAs in coordinates or response
  s_na <- s_good; s_na[1, 1] <- NA
  y_na <- y_good; y_na[1] <- NA
  expect_error(scp_geostatistical(s_na, y_good, s_good, pfun), "missing")
  expect_error(scp_geostatistical(s_good, y_na, s_good, pfun), "missing")
  expect_error(scp_geostatistical(s_good, y_good, s_na, pfun), "missing")

  # NAs in areal data
  adj <- matrix(c(0, 1, 1, 0), 2, 2)
  expect_error(scp_areal(c(1, NA), adjacency = adj), "missing")
  adj_na <- adj; adj_na[1, 2] <- NA
  expect_error(scp_areal(c(1, 2), adjacency = adj_na), "missing")
  adj3 <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), 3, 3)
  expect_error(scp_areal(c(1, 2, 3), X = matrix(c(1, NA, 3), 3, 1),
                         adjacency = adj3), "missing")
})

test_that("v0.1.2: modular diagnostic functions work independently and programmatically", {
  set.seed(123)
  n <- 60
  s_tr <- matrix(runif(n * 2), n, 2)
  y_tr <- sin(3 * s_tr[, 1]) + rnorm(n, sd = 0.2)
  s_te <- matrix(runif(30 * 2), 30, 2)
  y_te <- sin(3 * s_te[, 1]) + rnorm(30, sd = 0.2)

  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))
  fit <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, seed = 1)

  # 1. spatial_moran
  m_res <- spatial_moran(fit, y_te, s_te)
  expect_s3_class(m_res, "spconform_moran")
  expect_true(is.numeric(m_res$moran_i))
  expect_true(is.numeric(m_res$p_value))
  expect_true(m_res$p_value >= 0 && m_res$p_value <= 1)

  # 2. boundary_diagnostics
  b_res <- boundary_diagnostics(fit, y_te, s_te)
  expect_s3_class(b_res, "spconform_boundary")
  expect_true(b_res$near_boundary$n > 0)
  expect_true(b_res$far_boundary$n > 0)
  expect_equal(b_res$near_boundary$n + b_res$far_boundary$n, 30)

  # 3. strata_diagnostics
  s_res <- strata_diagnostics(fit, y_te, s_te, n_bins = 2)
  expect_s3_class(s_res, "spconform_strata")
  expect_true(is.data.frame(s_res$strata))
  expect_true(nrow(s_res$strata) > 0)

  # 4. diagnose integration and as.data.frame
  d_res <- diagnose(fit, y_te, s_te, n_bins = 2, plot = FALSE)
  expect_s3_class(d_res, "spconform_diagnose")
  expect_s3_class(d_res$spatial_autocorr, "spconform_moran")
  expect_s3_class(d_res$boundary, "spconform_boundary")
  expect_s3_class(d_res$conditional, "spconform_strata")

  df_diag <- as.data.frame(d_res)
  expect_true(is.data.frame(df_diag))
  expect_true("coverage" %in% names(df_diag))
})


# -------------------------------------------------------------
# v0.1.3: Intensive Tests for Built-in Predictors (sp_predictor)
# -------------------------------------------------------------

test_that("v0.1.3: sp_predictor constructors work for trend, idw, gam, and mean", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(20, sd = 0.05)
  s_te <- matrix(runif(10), ncol = 2)
  
  # 1. Trend
  p_trend <- sp_predictor("trend")
  y_hat_tr <- p_trend(s_tr, y_tr, s_te)
  expect_length(y_hat_tr, 5)
  expect_true(all(is.finite(y_hat_tr)))
  
  # 2. IDW
  p_idw <- sp_predictor("idw", p = 2)
  y_hat_idw <- p_idw(s_tr, y_tr, s_te)
  expect_length(y_hat_idw, 5)
  expect_true(all(is.finite(y_hat_idw)))
  # Exact match on training point
  expect_equal(p_idw(s_tr, y_tr, s_tr[1:3, ]), y_tr[1:3], tolerance = 1e-6)
  
  # 3. Mean
  p_mean <- sp_predictor("mean")
  y_hat_mean <- p_mean(s_tr, y_tr, s_te)
  expect_equal(y_hat_mean, rep(mean(y_tr), 5))
  
  # 4. GAM (graceful fallback if mgcv absent)
  p_gam <- sp_predictor("gam")
  y_hat_gam <- p_gam(s_tr, y_tr, s_te)
  expect_length(y_hat_gam, 5)
  expect_true(all(is.finite(y_hat_gam)))
})

test_that("v0.1.3: scp_geostatistical works out-of-the-box without pred_fun", {
  set.seed(123)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + 2 * s[, 2] + rnorm(n, sd = 0.2)
  
  idx <- sample(n, 35)
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[-idx, ]; y_test <- y[-idx]
  
  # Zero pred_fun specified: defaults to spatial trend surface automatically!
  out_default <- scp_geostatistical(s_train, y_train, s_test, alpha = 0.1, seed = 7)
  expect_s3_class(out_default, "spconform")
  expect_equal(length(out_default$pred), nrow(s_test))
  expect_true(all(out_default$upper >= out_default$lower))
  
  rep_default <- coverage_report(out_default, y_test)
  expect_gt(rep_default$coverage, 0.70)
})

test_that("v0.1.3: scp_geostatistical works with method = 'idw' and method = 'mean'", {
  set.seed(123)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- rnorm(n)
  
  idx <- 1:30
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[31:40, ]; y_test <- y[31:40]
  
  # IDW by method name
  out_idw <- scp_geostatistical(s_train, y_train, s_test, method = "idw", alpha = 0.1, seed = 1)
  expect_equal(length(out_idw$pred), 10)
  expect_true(all(out_idw$upper >= out_idw$lower))
  
  # Mean by string pred_fun
  out_mean <- scp_geostatistical(s_train, y_train, s_test, pred_fun = "mean", alpha = 0.1, seed = 1)
  expect_equal(length(out_mean$pred), 10)
  expect_true(all(out_mean$upper >= out_mean$lower))
})

test_that("v0.1.3: scp_areal with covariates X auto-fits spatial regression-residual smoother", {
  set.seed(42)
  n <- 20
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  
  X <- matrix(rnorm(n * 2), ncol = 2)
  y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(n, sd = 0.1)
  
  # pred_fun is NULL, but X is supplied -> auto regression-kriging predictor
  out_x <- scp_areal(y = y, X = X, adjacency = adj, alpha = 0.1)
  expect_s3_class(out_x, "spconform")
  expect_equal(length(out_x$pred), n)
  expect_true(all(out_x$upper >= out_x$lower))
  
  cov_x <- coverage_report(out_x, y)
  expect_gt(cov_x$coverage, 0.75)
})

test_that("v0.1.3: sp_predictor handles rank-deficient or 1D coordinates robustly", {
  # 1D coordinates
  s_1d_tr <- matrix(1:10, ncol = 1)
  y_1d_tr <- (1:10)^2
  s_1d_te <- matrix(c(2.5, 4.5), ncol = 1)
  
  p_1d <- sp_predictor("trend")
  pred_1d <- p_1d(s_1d_tr, y_1d_tr, s_1d_te)
  expect_length(pred_1d, 2)
  expect_true(all(is.finite(pred_1d)))
  
  # Small sample n < 6 (automatic degree reduction to linear)
  s_small_tr <- matrix(runif(8), ncol = 2) # n = 4
  y_small_tr <- rnorm(4)
  s_small_te <- matrix(runif(4), ncol = 2)
  
  p_small <- sp_predictor("trend")
  pred_small <- p_small(s_small_tr, y_small_tr, s_small_te)
  expect_length(pred_small, 2)
  expect_true(all(is.finite(pred_small)))
})


# v0.1.3: Tests for Native Spatial Objects & Adjacency
# -------------------------------------------------------------

test_that("v0.1.3: extract_spatial_coords handles matrices, vectors, and data frames with coords", {
  # matrix
  m <- matrix(1:6, ncol = 2)
  expect_equal(extract_spatial_coords(m), m)
  
  # vector
  v <- c(2.5, 4.8)
  expect_equal(extract_spatial_coords(v), matrix(v, nrow = 1))
  
  # data.frame with explicit coords
  df <- data.frame(easting = c(10, 20), northing = c(30, 40), val = c(1, 2))
  coords_df <- extract_spatial_coords(df, coords = c("easting", "northing"))
  expect_equal(unname(coords_df), matrix(c(10, 20, 30, 40), ncol = 2))
  
  # data.frame with auto-detected lon/lat
  df_auto <- data.frame(lon = c(44.3, 44.4), lat = c(33.3, 33.4), score = c(5, 6))
  coords_auto <- extract_spatial_coords(df_auto)
  expect_equal(ncol(coords_auto), 2)
  expect_equal(unname(coords_auto), matrix(c(44.3, 44.4, 33.3, 33.4), ncol = 2))
})

test_that("v0.1.3: sp_adjacency parses spdep nb lists and matrices accurately without spdep", {
  # mock spdep nb list (3 units: 1-2, 2-3)
  nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb", region.id = c("A", "B", "C"))
  adj <- sp_adjacency(nb_mock)
  
  expect_true(is.matrix(adj))
  expect_equal(dim(adj), c(3, 3))
  expect_equal(unname(diag(adj)), c(0, 0, 0))
  expect_equal(adj[1, 2], 1)
  expect_equal(adj[2, 1], 1)
  expect_equal(adj[2, 3], 1)
  expect_equal(adj[1, 3], 0)
  expect_equal(rownames(adj), c("A", "B", "C"))
})

test_that("v0.1.3: scp_areal works seamlessly with spdep nb object and named response in data", {
  nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb")
  y <- c(10.5, 12.0, 11.2)
  out <- scp_areal(y, adjacency = nb_mock, alpha = 0.2)
  
  expect_s3_class(out, "spconform")
  expect_equal(out$type, "areal")
  expect_equal(length(out$pred), 3)
  expect_true(all(out$upper >= out$lower))
  
  # Passing data as data.frame with response column name
  df_areal <- data.frame(rate = y)
  out_df <- scp_areal(y = "rate", data = df_areal, adjacency = nb_mock, alpha = 0.2)
  expect_equal(out_df$pred, out$pred)
})

test_that("v0.1.3: scp_geostatistical works with data.frame and column name response", {
  set.seed(42)
  df_train <- data.frame(x = runif(30), y = runif(30), temp = rnorm(30, mean = 25, sd = 2))
  df_test <- data.frame(x = runif(10), y = runif(10))
  
  pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
  
  out <- scp_geostatistical(s_train = df_train, y_train = "temp", s0 = df_test,
                            pred_fun = pfun, coords = c("x", "y"), alpha = 0.1, seed = 1)
  
  expect_s3_class(out, "spconform")
  expect_equal(length(out$pred), 10)
  expect_true(all(out$upper >= out$lower))
})

test_that("v0.1.3: diagnose accepts data.frame for s_test", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te_df <- data.frame(x = runif(10), y = runif(10))
  y_te <- rnorm(10)
  
  pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
  fit <- scp_geostatistical(s_tr, y_tr, s_te_df, pfun, alpha = 0.1, seed = 1)
  
  # Pass data frame to diagnose s_test
  diag_res <- diagnose(fit, y_true = y_te, s_test = s_te_df, plot = FALSE)
  expect_s3_class(diag_res, "spconform_diagnose")
  expect_true(is.numeric(diag_res$marginal$coverage))
})


# -------------------------------------------------------------
# v0.1.3: Intensive Tests for Built-in Predictors (sp_predictor)
# -------------------------------------------------------------

test_that("v0.1.3: sp_predictor constructors work for trend, idw, gam, and mean", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(20, sd = 0.05)
  s_te <- matrix(runif(10), ncol = 2)
  
  # 1. Trend
  p_trend <- sp_predictor("trend")
  y_hat_tr <- p_trend(s_tr, y_tr, s_te)
  expect_length(y_hat_tr, 5)
  expect_true(all(is.finite(y_hat_tr)))
  
  # 2. IDW
  p_idw <- sp_predictor("idw", p = 2)
  y_hat_idw <- p_idw(s_tr, y_tr, s_te)
  expect_length(y_hat_idw, 5)
  expect_true(all(is.finite(y_hat_idw)))
  # Exact match on training point
  expect_equal(p_idw(s_tr, y_tr, s_tr[1:3, ]), y_tr[1:3], tolerance = 1e-6)
  
  # 3. Mean
  p_mean <- sp_predictor("mean")
  y_hat_mean <- p_mean(s_tr, y_tr, s_te)
  expect_equal(y_hat_mean, rep(mean(y_tr), 5))
  
  # 4. GAM (graceful fallback if mgcv absent)
  p_gam <- sp_predictor("gam")
  y_hat_gam <- p_gam(s_tr, y_tr, s_te)
  expect_length(y_hat_gam, 5)
  expect_true(all(is.finite(y_hat_gam)))
})

test_that("v0.1.3: scp_geostatistical works out-of-the-box without pred_fun", {
  set.seed(123)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + 2 * s[, 2] + rnorm(n, sd = 0.2)
  
  idx <- sample(n, 35)
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[-idx, ]; y_test <- y[-idx]
  
  # Zero pred_fun specified: defaults to spatial trend surface automatically!
  out_default <- scp_geostatistical(s_train, y_train, s_test, alpha = 0.1, seed = 7)
  expect_s3_class(out_default, "spconform")
  expect_equal(length(out_default$pred), nrow(s_test))
  expect_true(all(out_default$upper >= out_default$lower))
  
  rep_default <- coverage_report(out_default, y_test)
  expect_gt(rep_default$coverage, 0.70)
})

test_that("v0.1.3: scp_geostatistical works with method = 'idw' and method = 'mean'", {
  set.seed(123)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- rnorm(n)
  
  idx <- 1:30
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[31:40, ]; y_test <- y[31:40]
  
  # IDW by method name
  out_idw <- scp_geostatistical(s_train, y_train, s_test, method = "idw", alpha = 0.1, seed = 1)
  expect_equal(length(out_idw$pred), 10)
  expect_true(all(out_idw$upper >= out_idw$lower))
  
  # Mean by string pred_fun
  out_mean <- scp_geostatistical(s_train, y_train, s_test, pred_fun = "mean", alpha = 0.1, seed = 1)
  expect_equal(length(out_mean$pred), 10)
  expect_true(all(out_mean$upper >= out_mean$lower))
})

test_that("v0.1.3: scp_areal with covariates X auto-fits spatial regression-residual smoother", {
  set.seed(42)
  n <- 20
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  
  X <- matrix(rnorm(n * 2), ncol = 2)
  y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(n, sd = 0.1)
  
  # pred_fun is NULL, but X is supplied -> auto regression-kriging predictor
  out_x <- scp_areal(y = y, X = X, adjacency = adj, alpha = 0.1)
  expect_s3_class(out_x, "spconform")
  expect_equal(length(out_x$pred), n)
  expect_true(all(out_x$upper >= out_x$lower))
  
  cov_x <- coverage_report(out_x, y)
  expect_gt(cov_x$coverage, 0.75)
})

test_that("v0.1.3: sp_predictor handles rank-deficient or 1D coordinates robustly", {
  # 1D coordinates
  s_1d_tr <- matrix(1:10, ncol = 1)
  y_1d_tr <- (1:10)^2
  s_1d_te <- matrix(c(2.5, 4.5), ncol = 1)
  
  p_1d <- sp_predictor("trend")
  pred_1d <- p_1d(s_1d_tr, y_1d_tr, s_1d_te)
  expect_length(pred_1d, 2)
  expect_true(all(is.finite(pred_1d)))
  
  # Small sample n < 6 (automatic degree reduction to linear)
  s_small_tr <- matrix(runif(8), ncol = 2) # n = 4
  y_small_tr <- rnorm(4)
  s_small_te <- matrix(runif(4), ncol = 2)
  
  p_small <- sp_predictor("trend")
  pred_small <- p_small(s_small_tr, y_small_tr, s_small_te)
  expect_length(pred_small, 2)
  expect_true(all(is.finite(pred_small)))
})

# -------------------------------------------------------------
# v0.1.3: S3 Model Fitting & Decoupled Predict Workflow (scp_fit)
# -------------------------------------------------------------

test_that("v0.1.3: scp_fit returns valid spconform_fit object", {
  set.seed(42)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + rnorm(n, sd = 0.2)
  
  fit <- scp_fit(s, y, method = "trend", alpha = 0.1, seed = 123)
  expect_s3_class(fit, "spconform_fit")
  expect_s3_class(fit, "spconform")
  expect_true(is.matrix(fit$s_fit))
  expect_true(is.matrix(fit$s_cal))
  expect_equal(length(fit$resid_abs), nrow(fit$s_cal))
  expect_true(is.numeric(fit$bandwidth))
  expect_gt(fit$bandwidth, 0)
  expect_equal(fit$alpha, 0.1)
  
  # Print and summary methods
  out_p <- capture.output(print(fit))
  expect_true(any(grepl("<spconform_fit>", out_p)))
  
  out_s <- capture.output(summary(fit))
  expect_true(any(grepl("Spatial Conformal Model Fit Summary", out_s)))
})

test_that("v0.1.3: predict.spconform_fit generates prediction intervals and adapts to varying alpha", {
  set.seed(42)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 2 * s[, 1] - s[, 2] + rnorm(n, sd = 0.2)
  
  fit <- scp_fit(s, y, method = "trend", alpha = 0.1, seed = 99)
  
  s_query <- matrix(c(0.2, 0.5, 0.8, 0.3), ncol = 2, byrow = TRUE)
  
  # 1. Prediction with default alpha (0.10 -> 90% intervals)
  pred90 <- predict(fit, newdata = s_query)
  expect_s3_class(pred90, "spconform_prediction")
  expect_s3_class(pred90, "spconform")
  expect_length(pred90$pred, 2)
  expect_length(pred90$lower, 2)
  expect_length(pred90$upper, 2)
  expect_true(all(pred90$upper >= pred90$lower))
  expect_equal(pred90$alpha, 0.1)
  
  # 2. Prediction with tighter confidence alpha = 0.05 (95% intervals)
  pred95 <- predict(fit, newdata = s_query, alpha = 0.05)
  expect_equal(pred95$alpha, 0.05)
  # 95% intervals must be at least as wide as 90% intervals
  expect_true(all((pred95$upper - pred95$lower) >= (pred90$upper - pred90$lower) - 1e-9))
  
  # 3. Prediction with looser confidence alpha = 0.20 (80% intervals)
  pred80 <- predict(fit, newdata = s_query, alpha = 0.20)
  expect_true(all((pred90$upper - pred90$lower) >= (pred80$upper - pred80$lower) - 1e-9))
  
  # 4. Point predictions only (interval = "none")
  pt_preds <- predict(fit, newdata = s_query, interval = "none")
  expect_true(is.numeric(pt_preds))
  expect_length(pt_preds, 2)
  expect_equal(pt_preds, pred90$pred)
  
  # Print method for prediction
  out_pred_p <- capture.output(print(pred90))
  expect_true(any(grepl("<spconform_prediction>", out_pred_p)))
})

test_that("v0.1.3: scp_geostatistical with s0=NULL returns spconform_fit and enables predict", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te <- matrix(runif(10), ncol = 2)
  
  # Call with s0 = NULL
  fit_null <- scp_geostatistical(s_tr, y_tr, s0 = NULL, seed = 1)
  expect_s3_class(fit_null, "spconform_fit")
  
  # Predict subsequently
  preds <- predict(fit_null, newdata = s_te)
  expect_s3_class(preds, "spconform")
  expect_length(preds$pred, 5)
  expect_true(all(preds$upper >= preds$lower))
  
  # One-shot equivalent call returns identical predictions
  out_oneshot <- scp_geostatistical(s_tr, y_tr, s0 = s_te, seed = 1)
  expect_equal(out_oneshot$pred, preds$pred)
  expect_equal(out_oneshot$lower, preds$lower)
  expect_equal(out_oneshot$upper, preds$upper)
})

test_that("v0.1.3: predict works seamlessly on sf point objects and data frames", {
  set.seed(42)
  s_tr <- data.frame(lon = runif(30), lat = runif(30), ozone = rnorm(30, 50, 5))
  s_te <- data.frame(lon = runif(6), lat = runif(6))
  
  fit <- scp_fit(s_tr, y_train = "ozone", coords = c("lon", "lat"), seed = 1)
  
  preds_df <- predict(fit, newdata = s_te, coords = c("lon", "lat"))
  expect_s3_class(preds_df, "spconform")
  expect_length(preds_df$pred, 6)
  
  if (requireNamespace("sf", quietly = TRUE)) {
    sf_te <- sf::st_as_sf(s_te, coords = c("lon", "lat"))
    preds_sf <- predict(fit, newdata = sf_te)
    expect_equal(preds_sf$pred, preds_df$pred)
    expect_equal(preds_sf$lower, preds_df$lower)
  }
})

# -------------------------------------------------------------
# v0.1.3: Vectorized Block Distances & Parallel Processing Tests
# -------------------------------------------------------------

test_that("v0.1.3: batch_size chunking produces identical results to full batch", {
  set.seed(42)
  n <- 50
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(n, sd = 0.1)
  
  fit <- scp_fit(s_tr, y_tr, method = "trend", seed = 1)
  
  m <- 120
  s_te <- matrix(runif(2 * m), ncol = 2)
  
  # Default large batch size
  res_default <- predict(fit, newdata = s_te, batch_size = 2000)
  # Small batch size triggering multiple chunks (e.g. 25 points/chunk)
  res_chunked <- predict(fit, newdata = s_te, batch_size = 25)
  
  expect_equal(res_default$pred, res_chunked$pred)
  expect_equal(res_default$lower, res_chunked$lower, tolerance = 1e-12)
  expect_equal(res_default$upper, res_chunked$upper, tolerance = 1e-12)
})

test_that("v0.1.3: parallel execution matches sequential execution exactly", {
  set.seed(42)
  n <- 40
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- sin(s_tr[, 1] * 3) + rnorm(n, sd = 0.1)
  
  fit <- scp_fit(s_tr, y_tr, method = "trend", seed = 123)
  
  m <- 60
  s_te <- matrix(runif(2 * m), ncol = 2)
  
  # Sequential
  res_seq <- predict(fit, newdata = s_te, parallel = FALSE)
  
  # Parallel across 2 worker processes
  res_par <- predict(fit, newdata = s_te, parallel = TRUE, n_cores = 2, batch_size = 20)
  
  expect_equal(res_seq$pred, res_par$pred)
  expect_equal(res_seq$lower, res_par$lower, tolerance = 1e-12)
  expect_equal(res_seq$upper, res_par$upper, tolerance = 1e-12)
  expect_equal(res_seq$width, res_par$width, tolerance = 1e-12)
})

test_that("v0.1.3: scp_geostatistical accepts parallel = TRUE and n_cores seamlessly", {
  set.seed(42)
  n <- 40
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- rnorm(n)
  s_te <- matrix(runif(120), ncol = 2)
  
  out_par <- scp_geostatistical(s_tr, y_tr, s0 = s_te, parallel = TRUE, n_cores = 2, seed = 7)
  expect_s3_class(out_par, "spconform")
  expect_length(out_par$pred, 60)
  expect_true(all(out_par$upper >= out_par$lower))
})

test_that("v0.1.3: parallel execution works with k_neighbors subsetting", {
  set.seed(42)
  n <- 50
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- rnorm(n)
  s_te <- matrix(runif(100), ncol = 2)
  
  fit_k <- scp_fit(s_tr, y_tr, k_neighbors = 10, seed = 42)
  
  res_k_seq <- predict(fit_k, newdata = s_te, parallel = FALSE)
  res_k_par <- predict(fit_k, newdata = s_te, parallel = TRUE, n_cores = 2, batch_size = 15)
  
  expect_equal(res_k_seq$lower, res_k_par$lower, tolerance = 1e-12)
  expect_equal(res_k_seq$upper, res_k_par$upper, tolerance = 1e-12)
})

test_that("v0.1.3: spatial_moran matches spdep::moran.test randomisation variance", {
  skip_if_not_installed("spdep")
  set.seed(123)
  n <- 40
  s_test <- matrix(runif(2 * n), ncol = 2)
  raw_resids <- rnorm(n)

  # spatial_moran computes residuals as y_true - object
  res <- spatial_moran(rep(0, n), y_true = raw_resids, s_test = s_test)

  d <- as.matrix(stats::dist(s_test))
  W <- ifelse(d > 0, 1 / pmax(d, 1e-10), 0)
  diag(W) <- 0
  rs <- rowSums(W)
  rs[rs == 0] <- 1
  W_norm <- W / rs

  lw <- suppressWarnings(spdep::mat2listw(W_norm, style = "M"))
  ref <- spdep::moran.test(raw_resids, lw, randomisation = TRUE, alternative = "two.sided")

  expect_equal(res$moran_i, unname(ref$estimate["Moran I statistic"]), tolerance = 1e-10)
  expect_equal(res$z_score, unname(ref$statistic), tolerance = 1e-10)
  expect_equal(res$p_value, unname(ref$p.value), tolerance = 1e-10)
})

test_that("v0.2.0: spatial_moran detects clear spatial autocorrelation", {
  set.seed(42)
  n <- 60
  s_test <- matrix(runif(2 * n), ncol = 2)
  # Smooth spatial pattern with strong positive autocorrelation
  spat_resids <- sin(4 * s_test[, 1]) + cos(4 * s_test[, 2]) + rnorm(n, sd = 0.05)

  res <- spatial_moran(rep(0, n), y_true = spat_resids, s_test = s_test)
  expect_gt(res$moran_i, 0.2)
  expect_gt(res$z_score, 2)
  expect_lt(res$p_value, 0.05)
})

test_that("v0.1.2: modular diagnostic functions work independently and programmatically", {
  set.seed(123)
  n <- 60
  s_tr <- matrix(runif(n * 2), n, 2)
  y_tr <- sin(3 * s_tr[, 1]) + rnorm(n, sd = 0.2)
  s_te <- matrix(runif(30 * 2), 30, 2)
  y_te <- sin(3 * s_te[, 1]) + rnorm(30, sd = 0.2)

  pfun <- function(s_train, y_train, s_new) rep(mean(y_train), nrow(s_new))
  fit <- scp_geostatistical(s_tr, y_tr, s_te, pfun, alpha = 0.1, seed = 1)

  # 1. spatial_moran
  m_res <- spatial_moran(fit, y_te, s_te)
  expect_s3_class(m_res, "spconform_moran")
  expect_true(is.numeric(m_res$moran_i))
  expect_true(is.numeric(m_res$p_value))
  expect_true(m_res$p_value >= 0 && m_res$p_value <= 1)

  # 2. boundary_diagnostics
  b_res <- boundary_diagnostics(fit, y_te, s_te)
  expect_s3_class(b_res, "spconform_boundary")
  expect_true(b_res$near_boundary$n > 0)
  expect_true(b_res$far_boundary$n > 0)
  expect_equal(b_res$near_boundary$n + b_res$far_boundary$n, 30)

  # 3. strata_diagnostics
  s_res <- strata_diagnostics(fit, y_te, s_te, n_bins = 2)
  expect_s3_class(s_res, "spconform_strata")
  expect_true(is.data.frame(s_res$strata))
  expect_true(nrow(s_res$strata) > 0)

  # 4. diagnose integration and as.data.frame
  d_res <- diagnose(fit, y_te, s_te, n_bins = 2, plot = FALSE)
  expect_s3_class(d_res, "spconform_diagnose")
  expect_s3_class(d_res$spatial_autocorr, "spconform_moran")
  expect_s3_class(d_res$boundary, "spconform_boundary")
  expect_s3_class(d_res$conditional, "spconform_strata")

  df_diag <- as.data.frame(d_res)
  expect_true(is.data.frame(df_diag))
  expect_true("coverage" %in% names(df_diag))
})


# -------------------------------------------------------------
# v0.1.3: Intensive Tests for Built-in Predictors (sp_predictor)
# -------------------------------------------------------------

test_that("v0.1.3: sp_predictor constructors work for trend, idw, gam, and mean", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(20, sd = 0.05)
  s_te <- matrix(runif(10), ncol = 2)
  
  # 1. Trend
  p_trend <- sp_predictor("trend")
  y_hat_tr <- p_trend(s_tr, y_tr, s_te)
  expect_length(y_hat_tr, 5)
  expect_true(all(is.finite(y_hat_tr)))
  
  # 2. IDW
  p_idw <- sp_predictor("idw", p = 2)
  y_hat_idw <- p_idw(s_tr, y_tr, s_te)
  expect_length(y_hat_idw, 5)
  expect_true(all(is.finite(y_hat_idw)))
  # Exact match on training point
  expect_equal(p_idw(s_tr, y_tr, s_tr[1:3, ]), y_tr[1:3], tolerance = 1e-6)
  
  # 3. Mean
  p_mean <- sp_predictor("mean")
  y_hat_mean <- p_mean(s_tr, y_tr, s_te)
  expect_equal(y_hat_mean, rep(mean(y_tr), 5))
  
  # 4. GAM (graceful fallback if mgcv absent)
  p_gam <- sp_predictor("gam")
  y_hat_gam <- p_gam(s_tr, y_tr, s_te)
  expect_length(y_hat_gam, 5)
  expect_true(all(is.finite(y_hat_gam)))
})

test_that("v0.1.3: scp_geostatistical works out-of-the-box without pred_fun", {
  set.seed(123)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + 2 * s[, 2] + rnorm(n, sd = 0.2)
  
  idx <- sample(n, 35)
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[-idx, ]; y_test <- y[-idx]
  
  # Zero pred_fun specified: defaults to spatial trend surface automatically!
  out_default <- scp_geostatistical(s_train, y_train, s_test, alpha = 0.1, seed = 7)
  expect_s3_class(out_default, "spconform")
  expect_equal(length(out_default$pred), nrow(s_test))
  expect_true(all(out_default$upper >= out_default$lower))
  
  rep_default <- coverage_report(out_default, y_test)
  expect_gt(rep_default$coverage, 0.70)
})

test_that("v0.1.3: scp_geostatistical works with method = 'idw' and method = 'mean'", {
  set.seed(123)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- rnorm(n)
  
  idx <- 1:30
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[31:40, ]; y_test <- y[31:40]
  
  # IDW by method name
  out_idw <- scp_geostatistical(s_train, y_train, s_test, method = "idw", alpha = 0.1, seed = 1)
  expect_equal(length(out_idw$pred), 10)
  expect_true(all(out_idw$upper >= out_idw$lower))
  
  # Mean by string pred_fun
  out_mean <- scp_geostatistical(s_train, y_train, s_test, pred_fun = "mean", alpha = 0.1, seed = 1)
  expect_equal(length(out_mean$pred), 10)
  expect_true(all(out_mean$upper >= out_mean$lower))
})

test_that("v0.1.3: scp_areal with covariates X auto-fits spatial regression-residual smoother", {
  set.seed(42)
  n <- 20
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  
  X <- matrix(rnorm(n * 2), ncol = 2)
  y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(n, sd = 0.1)
  
  # pred_fun is NULL, but X is supplied -> auto regression-kriging predictor
  out_x <- scp_areal(y = y, X = X, adjacency = adj, alpha = 0.1)
  expect_s3_class(out_x, "spconform")
  expect_equal(length(out_x$pred), n)
  expect_true(all(out_x$upper >= out_x$lower))
  
  cov_x <- coverage_report(out_x, y)
  expect_gt(cov_x$coverage, 0.75)
})

test_that("v0.1.3: sp_predictor handles rank-deficient or 1D coordinates robustly", {
  # 1D coordinates
  s_1d_tr <- matrix(1:10, ncol = 1)
  y_1d_tr <- (1:10)^2
  s_1d_te <- matrix(c(2.5, 4.5), ncol = 1)
  
  p_1d <- sp_predictor("trend")
  pred_1d <- p_1d(s_1d_tr, y_1d_tr, s_1d_te)
  expect_length(pred_1d, 2)
  expect_true(all(is.finite(pred_1d)))
  
  # Small sample n < 6 (automatic degree reduction to linear)
  s_small_tr <- matrix(runif(8), ncol = 2) # n = 4
  y_small_tr <- rnorm(4)
  s_small_te <- matrix(runif(4), ncol = 2)
  
  p_small <- sp_predictor("trend")
  pred_small <- p_small(s_small_tr, y_small_tr, s_small_te)
  expect_length(pred_small, 2)
  expect_true(all(is.finite(pred_small)))
})


# v0.1.3: Tests for Native Spatial Objects & Adjacency
# -------------------------------------------------------------

test_that("v0.1.3: extract_spatial_coords handles matrices, vectors, and data frames with coords", {
  # matrix
  m <- matrix(1:6, ncol = 2)
  expect_equal(extract_spatial_coords(m), m)
  
  # vector
  v <- c(2.5, 4.8)
  expect_equal(extract_spatial_coords(v), matrix(v, nrow = 1))
  
  # data.frame with explicit coords
  df <- data.frame(easting = c(10, 20), northing = c(30, 40), val = c(1, 2))
  coords_df <- extract_spatial_coords(df, coords = c("easting", "northing"))
  expect_equal(unname(coords_df), matrix(c(10, 20, 30, 40), ncol = 2))
  
  # data.frame with auto-detected lon/lat
  df_auto <- data.frame(lon = c(44.3, 44.4), lat = c(33.3, 33.4), score = c(5, 6))
  coords_auto <- extract_spatial_coords(df_auto)
  expect_equal(ncol(coords_auto), 2)
  expect_equal(unname(coords_auto), matrix(c(44.3, 44.4, 33.3, 33.4), ncol = 2))
})

test_that("v0.1.3: sp_adjacency parses spdep nb lists and matrices accurately without spdep", {
  # mock spdep nb list (3 units: 1-2, 2-3)
  nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb", region.id = c("A", "B", "C"))
  adj <- sp_adjacency(nb_mock)
  
  expect_true(is.matrix(adj))
  expect_equal(dim(adj), c(3, 3))
  expect_equal(unname(diag(adj)), c(0, 0, 0))
  expect_equal(adj[1, 2], 1)
  expect_equal(adj[2, 1], 1)
  expect_equal(adj[2, 3], 1)
  expect_equal(adj[1, 3], 0)
  expect_equal(rownames(adj), c("A", "B", "C"))
})

test_that("v0.1.3: scp_areal works seamlessly with spdep nb object and named response in data", {
  nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb")
  y <- c(10.5, 12.0, 11.2)
  out <- scp_areal(y, adjacency = nb_mock, alpha = 0.2)
  
  expect_s3_class(out, "spconform")
  expect_equal(out$type, "areal")
  expect_equal(length(out$pred), 3)
  expect_true(all(out$upper >= out$lower))
  
  # Passing data as data.frame with response column name
  df_areal <- data.frame(rate = y)
  out_df <- scp_areal(y = "rate", data = df_areal, adjacency = nb_mock, alpha = 0.2)
  expect_equal(out_df$pred, out$pred)
})

test_that("v0.1.3: scp_geostatistical works with data.frame and column name response", {
  set.seed(42)
  df_train <- data.frame(x = runif(30), y = runif(30), temp = rnorm(30, mean = 25, sd = 2))
  df_test <- data.frame(x = runif(10), y = runif(10))
  
  pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
  
  out <- scp_geostatistical(s_train = df_train, y_train = "temp", s0 = df_test,
                            pred_fun = pfun, coords = c("x", "y"), alpha = 0.1, seed = 1)
  
  expect_s3_class(out, "spconform")
  expect_equal(length(out$pred), 10)
  expect_true(all(out$upper >= out$lower))
})

test_that("v0.1.3: diagnose accepts data.frame for s_test", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te_df <- data.frame(x = runif(10), y = runif(10))
  y_te <- rnorm(10)
  
  pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
  fit <- scp_geostatistical(s_tr, y_tr, s_te_df, pfun, alpha = 0.1, seed = 1)
  
  # Pass data frame to diagnose s_test
  diag_res <- diagnose(fit, y_true = y_te, s_test = s_te_df, plot = FALSE)
  expect_s3_class(diag_res, "spconform_diagnose")
  expect_true(is.numeric(diag_res$marginal$coverage))
})


# -------------------------------------------------------------
# v0.1.3: Intensive Tests for Built-in Predictors (sp_predictor)
# -------------------------------------------------------------

test_that("v0.1.3: sp_predictor constructors work for trend, idw, gam, and mean", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(20, sd = 0.05)
  s_te <- matrix(runif(10), ncol = 2)
  
  # 1. Trend
  p_trend <- sp_predictor("trend")
  y_hat_tr <- p_trend(s_tr, y_tr, s_te)
  expect_length(y_hat_tr, 5)
  expect_true(all(is.finite(y_hat_tr)))
  
  # 2. IDW
  p_idw <- sp_predictor("idw", p = 2)
  y_hat_idw <- p_idw(s_tr, y_tr, s_te)
  expect_length(y_hat_idw, 5)
  expect_true(all(is.finite(y_hat_idw)))
  # Exact match on training point
  expect_equal(p_idw(s_tr, y_tr, s_tr[1:3, ]), y_tr[1:3], tolerance = 1e-6)
  
  # 3. Mean
  p_mean <- sp_predictor("mean")
  y_hat_mean <- p_mean(s_tr, y_tr, s_te)
  expect_equal(y_hat_mean, rep(mean(y_tr), 5))
  
  # 4. GAM (graceful fallback if mgcv absent)
  p_gam <- sp_predictor("gam")
  y_hat_gam <- p_gam(s_tr, y_tr, s_te)
  expect_length(y_hat_gam, 5)
  expect_true(all(is.finite(y_hat_gam)))
})

test_that("v0.1.3: scp_geostatistical works out-of-the-box without pred_fun", {
  set.seed(123)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + 2 * s[, 2] + rnorm(n, sd = 0.2)
  
  idx <- sample(n, 35)
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[-idx, ]; y_test <- y[-idx]
  
  # Zero pred_fun specified: defaults to spatial trend surface automatically!
  out_default <- scp_geostatistical(s_train, y_train, s_test, alpha = 0.1, seed = 7)
  expect_s3_class(out_default, "spconform")
  expect_equal(length(out_default$pred), nrow(s_test))
  expect_true(all(out_default$upper >= out_default$lower))
  
  rep_default <- coverage_report(out_default, y_test)
  expect_gt(rep_default$coverage, 0.70)
})

test_that("v0.1.3: scp_geostatistical works with method = 'idw' and method = 'mean'", {
  set.seed(123)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- rnorm(n)
  
  idx <- 1:30
  s_train <- s[idx, ]; y_train <- y[idx]
  s_test <- s[31:40, ]; y_test <- y[31:40]
  
  # IDW by method name
  out_idw <- scp_geostatistical(s_train, y_train, s_test, method = "idw", alpha = 0.1, seed = 1)
  expect_equal(length(out_idw$pred), 10)
  expect_true(all(out_idw$upper >= out_idw$lower))
  
  # Mean by string pred_fun
  out_mean <- scp_geostatistical(s_train, y_train, s_test, pred_fun = "mean", alpha = 0.1, seed = 1)
  expect_equal(length(out_mean$pred), 10)
  expect_true(all(out_mean$upper >= out_mean$lower))
})

test_that("v0.1.3: scp_areal with covariates X auto-fits spatial regression-residual smoother", {
  set.seed(42)
  n <- 20
  adj <- matrix(0, n, n)
  for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  
  X <- matrix(rnorm(n * 2), ncol = 2)
  y <- 2 * X[, 1] - 1.5 * X[, 2] + rnorm(n, sd = 0.1)
  
  # pred_fun is NULL, but X is supplied -> auto regression-kriging predictor
  out_x <- scp_areal(y = y, X = X, adjacency = adj, alpha = 0.1)
  expect_s3_class(out_x, "spconform")
  expect_equal(length(out_x$pred), n)
  expect_true(all(out_x$upper >= out_x$lower))
  
  cov_x <- coverage_report(out_x, y)
  expect_gt(cov_x$coverage, 0.75)
})

test_that("v0.1.3: sp_predictor handles rank-deficient or 1D coordinates robustly", {
  # 1D coordinates
  s_1d_tr <- matrix(1:10, ncol = 1)
  y_1d_tr <- (1:10)^2
  s_1d_te <- matrix(c(2.5, 4.5), ncol = 1)
  
  p_1d <- sp_predictor("trend")
  pred_1d <- p_1d(s_1d_tr, y_1d_tr, s_1d_te)
  expect_length(pred_1d, 2)
  expect_true(all(is.finite(pred_1d)))
  
  # Small sample n < 6 (automatic degree reduction to linear)
  s_small_tr <- matrix(runif(8), ncol = 2) # n = 4
  y_small_tr <- rnorm(4)
  s_small_te <- matrix(runif(4), ncol = 2)
  
  p_small <- sp_predictor("trend")
  pred_small <- p_small(s_small_tr, y_small_tr, s_small_te)
  expect_length(pred_small, 2)
  expect_true(all(is.finite(pred_small)))
})

# -------------------------------------------------------------
# v0.1.3: S3 Model Fitting & Decoupled Predict Workflow (scp_fit)
# -------------------------------------------------------------

test_that("v0.1.3: scp_fit returns valid spconform_fit object", {
  set.seed(42)
  n <- 40
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 3 * s[, 1] + rnorm(n, sd = 0.2)
  
  fit <- scp_fit(s, y, method = "trend", alpha = 0.1, seed = 123)
  expect_s3_class(fit, "spconform_fit")
  expect_s3_class(fit, "spconform")
  expect_true(is.matrix(fit$s_fit))
  expect_true(is.matrix(fit$s_cal))
  expect_equal(length(fit$resid_abs), nrow(fit$s_cal))
  expect_true(is.numeric(fit$bandwidth))
  expect_gt(fit$bandwidth, 0)
  expect_equal(fit$alpha, 0.1)
  
  # Print and summary methods
  out_p <- capture.output(print(fit))
  expect_true(any(grepl("<spconform_fit>", out_p)))
  
  out_s <- capture.output(summary(fit))
  expect_true(any(grepl("Spatial Conformal Model Fit Summary", out_s)))
})

test_that("v0.1.3: predict.spconform_fit generates prediction intervals and adapts to varying alpha", {
  set.seed(42)
  n <- 50
  s <- matrix(runif(2 * n), ncol = 2)
  y <- 2 * s[, 1] - s[, 2] + rnorm(n, sd = 0.2)
  
  fit <- scp_fit(s, y, method = "trend", alpha = 0.1, seed = 99)
  
  s_query <- matrix(c(0.2, 0.5, 0.8, 0.3), ncol = 2, byrow = TRUE)
  
  # 1. Prediction with default alpha (0.10 -> 90% intervals)
  pred90 <- predict(fit, newdata = s_query)
  expect_s3_class(pred90, "spconform_prediction")
  expect_s3_class(pred90, "spconform")
  expect_length(pred90$pred, 2)
  expect_length(pred90$lower, 2)
  expect_length(pred90$upper, 2)
  expect_true(all(pred90$upper >= pred90$lower))
  expect_equal(pred90$alpha, 0.1)
  
  # 2. Prediction with tighter confidence alpha = 0.05 (95% intervals)
  pred95 <- predict(fit, newdata = s_query, alpha = 0.05)
  expect_equal(pred95$alpha, 0.05)
  # 95% intervals must be at least as wide as 90% intervals
  expect_true(all((pred95$upper - pred95$lower) >= (pred90$upper - pred90$lower) - 1e-9))
  
  # 3. Prediction with looser confidence alpha = 0.20 (80% intervals)
  pred80 <- predict(fit, newdata = s_query, alpha = 0.20)
  expect_true(all((pred90$upper - pred90$lower) >= (pred80$upper - pred80$lower) - 1e-9))
  
  # 4. Point predictions only (interval = "none")
  pt_preds <- predict(fit, newdata = s_query, interval = "none")
  expect_true(is.numeric(pt_preds))
  expect_length(pt_preds, 2)
  expect_equal(pt_preds, pred90$pred)
  
  # Print method for prediction
  out_pred_p <- capture.output(print(pred90))
  expect_true(any(grepl("<spconform_prediction>", out_pred_p)))
})

test_that("v0.1.3: scp_geostatistical with s0=NULL returns spconform_fit and enables predict", {
  set.seed(42)
  s_tr <- matrix(runif(40), ncol = 2)
  y_tr <- rnorm(20)
  s_te <- matrix(runif(10), ncol = 2)
  
  # Call with s0 = NULL
  fit_null <- scp_geostatistical(s_tr, y_tr, s0 = NULL, seed = 1)
  expect_s3_class(fit_null, "spconform_fit")
  
  # Predict subsequently
  preds <- predict(fit_null, newdata = s_te)
  expect_s3_class(preds, "spconform")
  expect_length(preds$pred, 5)
  expect_true(all(preds$upper >= preds$lower))
  
  # One-shot equivalent call returns identical predictions
  out_oneshot <- scp_geostatistical(s_tr, y_tr, s0 = s_te, seed = 1)
  expect_equal(out_oneshot$pred, preds$pred)
  expect_equal(out_oneshot$lower, preds$lower)
  expect_equal(out_oneshot$upper, preds$upper)
})

test_that("v0.1.3: predict works seamlessly on sf point objects and data frames", {
  set.seed(42)
  s_tr <- data.frame(lon = runif(30), lat = runif(30), ozone = rnorm(30, 50, 5))
  s_te <- data.frame(lon = runif(6), lat = runif(6))
  
  fit <- scp_fit(s_tr, y_train = "ozone", coords = c("lon", "lat"), seed = 1)
  
  preds_df <- predict(fit, newdata = s_te, coords = c("lon", "lat"))
  expect_s3_class(preds_df, "spconform")
  expect_length(preds_df$pred, 6)
  
  if (requireNamespace("sf", quietly = TRUE)) {
    sf_te <- sf::st_as_sf(s_te, coords = c("lon", "lat"))
    preds_sf <- predict(fit, newdata = sf_te)
    expect_equal(preds_sf$pred, preds_df$pred)
    expect_equal(preds_sf$lower, preds_df$lower)
  }
})

# -------------------------------------------------------------
# v0.1.3: Vectorized Block Distances & Parallel Processing Tests
# -------------------------------------------------------------

test_that("v0.1.3: batch_size chunking produces identical results to full batch", {
  set.seed(42)
  n <- 50
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- 2 * s_tr[, 1] + 3 * s_tr[, 2] + rnorm(n, sd = 0.1)
  
  fit <- scp_fit(s_tr, y_tr, method = "trend", seed = 1)
  
  m <- 120
  s_te <- matrix(runif(2 * m), ncol = 2)
  
  # Default large batch size
  res_default <- predict(fit, newdata = s_te, batch_size = 2000)
  # Small batch size triggering multiple chunks (e.g. 25 points/chunk)
  res_chunked <- predict(fit, newdata = s_te, batch_size = 25)
  
  expect_equal(res_default$pred, res_chunked$pred)
  expect_equal(res_default$lower, res_chunked$lower, tolerance = 1e-12)
  expect_equal(res_default$upper, res_chunked$upper, tolerance = 1e-12)
})

test_that("v0.1.3: parallel execution matches sequential execution exactly", {
  set.seed(42)
  n <- 40
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- sin(s_tr[, 1] * 3) + rnorm(n, sd = 0.1)
  
  fit <- scp_fit(s_tr, y_tr, method = "trend", seed = 123)
  
  m <- 60
  s_te <- matrix(runif(2 * m), ncol = 2)
  
  # Sequential
  res_seq <- predict(fit, newdata = s_te, parallel = FALSE)
  
  # Parallel across 2 worker processes
  res_par <- predict(fit, newdata = s_te, parallel = TRUE, n_cores = 2, batch_size = 20)
  
  expect_equal(res_seq$pred, res_par$pred)
  expect_equal(res_seq$lower, res_par$lower, tolerance = 1e-12)
  expect_equal(res_seq$upper, res_par$upper, tolerance = 1e-12)
  expect_equal(res_seq$width, res_par$width, tolerance = 1e-12)
})

test_that("v0.1.3: scp_geostatistical accepts parallel = TRUE and n_cores seamlessly", {
  set.seed(42)
  n <- 40
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- rnorm(n)
  s_te <- matrix(runif(120), ncol = 2)
  
  out_par <- scp_geostatistical(s_tr, y_tr, s0 = s_te, parallel = TRUE, n_cores = 2, seed = 7)
  expect_s3_class(out_par, "spconform")
  expect_length(out_par$pred, 60)
  expect_true(all(out_par$upper >= out_par$lower))
})

test_that("v0.1.3: parallel execution works with k_neighbors subsetting", {
  set.seed(42)
  n <- 50
  s_tr <- matrix(runif(2 * n), ncol = 2)
  y_tr <- rnorm(n)
  s_te <- matrix(runif(100), ncol = 2)
  
  fit_k <- scp_fit(s_tr, y_tr, k_neighbors = 10, seed = 42)
  
  res_k_seq <- predict(fit_k, newdata = s_te, parallel = FALSE)
  res_k_par <- predict(fit_k, newdata = s_te, parallel = TRUE, n_cores = 2, batch_size = 15)
  
  expect_equal(res_k_seq$lower, res_k_par$lower, tolerance = 1e-12)
  expect_equal(res_k_seq$upper, res_k_par$upper, tolerance = 1e-12)
})

test_that("v0.1.3: spatial_moran matches spdep::moran.test randomisation variance", {
  skip_if_not_installed("spdep")
  set.seed(123)
  n <- 40
  s_test <- matrix(runif(2 * n), ncol = 2)
  raw_resids <- rnorm(n)

  # spatial_moran computes residuals as y_true - object
  res <- spatial_moran(rep(0, n), y_true = raw_resids, s_test = s_test)

  d <- as.matrix(stats::dist(s_test))
  W <- ifelse(d > 0, 1 / pmax(d, 1e-10), 0)
  diag(W) <- 0
  rs <- rowSums(W)
  rs[rs == 0] <- 1
  W_norm <- W / rs

  lw <- suppressWarnings(spdep::mat2listw(W_norm, style = "M"))
  ref <- spdep::moran.test(raw_resids, lw, randomisation = TRUE, alternative = "two.sided")

  expect_equal(res$moran_i, unname(ref$estimate["Moran I statistic"]), tolerance = 1e-10)
  expect_equal(res$z_score, unname(ref$statistic), tolerance = 1e-10)
  expect_equal(res$p_value, unname(ref$p.value), tolerance = 1e-10)
})

test_that("v0.2.0: spatial_moran detects clear spatial autocorrelation", {
  set.seed(42)
  n <- 60
  s_test <- matrix(runif(2 * n), ncol = 2)
  # Smooth spatial pattern with strong positive autocorrelation
  spat_resids <- sin(4 * s_test[, 1]) + cos(4 * s_test[, 2]) + rnorm(n, sd = 0.05)

  res <- spatial_moran(rep(0, n), y_true = spat_resids, s_test = s_test)
  expect_gt(res$moran_i, 0.2)
  expect_gt(res$z_score, 2)
  expect_lt(res$p_value, 0.05)
})

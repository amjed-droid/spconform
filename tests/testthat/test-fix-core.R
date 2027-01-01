# Regression tests for the 0.2.1 core review fixes
# (scp_geostatistical.R / utils.R / spatial_utils.R).

test_that("non-finite and factor inputs are rejected in scp_fit", {
  set.seed(1)
  s <- cbind(runif(40), runif(40)); y <- rnorm(40)
  y_inf <- y; y_inf[1] <- Inf
  expect_error(scp_fit(s, y_inf, seed = 1), "non-finite")
  s_inf <- s; s_inf[1, 1] <- Inf
  expect_error(scp_fit(s_inf, y, seed = 1), "non-finite")
  expect_error(scp_fit(s, factor(round(y)), seed = 1), "numeric")
  expect_error(scp_fit(s, y, t_train = rep(NA_real_, 40), seed = 1),
               "t_train")
  expect_error(scp_fit(s, y, t_train = rep("a", 40), seed = 1), "t_train")
  expect_error(scp_fit(s, y, auto_anisotropy = "yes", seed = 1),
               "auto_anisotropy")
  expect_error(scp_fit(s, y, seed = 1e20), "seed")
  expect_error(scp_geostatistical(s, y, s0 = cbind(Inf, 0.5), seed = 1),
               "non-finite")
})

test_that("nfolds is ignored for split but validated and capped for cv+", {
  set.seed(1)
  s <- cbind(runif(30), runif(30)); y <- rnorm(30)
  expect_s3_class(scp_fit(s, y, nfolds = 1, seed = 1), "spconform_fit")
  expect_error(scp_fit(s, y, calibration = "cv+", nfolds = 1, seed = 1),
               "nfolds")
  expect_warning(scp_fit(s, y, calibration = "cv+", nfolds = 100, seed = 1),
                 "capping")
})

test_that("split requires a minimum fitting partition", {
  s <- cbind(runif(6), runif(6)); y <- rnorm(6)
  expect_error(scp_fit(s, y, split = 0.1, seed = 1), "fitting")
})

test_that("CV+ folds are deterministic spatial blocks", {
  set.seed(2)
  # Two well-separated clusters: block folds must not mix them randomly;
  # with k = 2 each fold should be (almost) one cluster.
  s <- rbind(cbind(rnorm(25, 0, 0.05), rnorm(25, 0, 0.05)),
             cbind(rnorm(25, 10, 0.05), rnorm(25, 10, 0.05)))
  y <- rnorm(50)
  fit1 <- scp_fit(s, y, calibration = "cv+", nfolds = 2, seed = 1)
  fit2 <- scp_fit(s, y, calibration = "cv+", nfolds = 2, seed = 999)
  expect_identical(fit1$fold_id, fit2$fold_id)
  tab <- table(fit1$fold_id, rep(1:2, each = 25))
  expect_true(all(rowSums(tab > 0) == 1))
  # spatial_block_folds itself: balanced, complete, deterministic
  f <- spatial_block_folds(s, 5)
  expect_equal(sort(unique(f)), 1:5)
  expect_equal(length(f), 50)
  expect_identical(f, spatial_block_folds(s, 5))
})

test_that("auto_anisotropy is estimated on fitting data and downgrades exact", {
  set.seed(3)
  s <- cbind(runif(120), runif(120)); y <- sin(5 * s[, 1]) + rnorm(120, sd = 0.2)
  expect_warning(
    fit <- scp_fit(s, y, auto_anisotropy = TRUE, weighting = "exact",
                   seed = 1),
    "weighted exchangeability")
  expect_equal(fit$weighting, "local")
  expect_equal(fit$anisotropy$estimated_on, "fitting partition")
})

test_that("conformal_quantile warns on capped level and zero weights", {
  expect_warning(conformal_quantile(1:10, rep(1, 10), alpha = 0.01),
                 "not attainable")
  expect_warning(conformal_quantile(1:10, rep(0, 10), alpha = 0.1),
                 "global rather than local")
  expect_error(conformal_quantile(c(1, Inf), c(1, 1)), "non-finite")
  expect_error(conformal_quantile(1:3, c(1, Inf, 1)), "non-finite")
  expect_error(conformal_quantile(1:3, rep(1, 3), test_weight = Inf,
                                  weighting = "exact"), "test_weight")
  expect_error(conformal_quantile(1:3, rep(1, 3), alpha = "a"), "alpha")
  # exact mode still returns Inf when mass is insufficient
  expect_true(is.infinite(
    conformal_quantile(1:10, rep(1e-9, 10), alpha = 0.1,
                       weighting = "exact")))
})

test_that("weighted_quantile_general validates inputs", {
  expect_error(weighted_quantile_general(1:3, rep(1, 3), prob = 1.5),
               "prob")
  expect_error(weighted_quantile_general(1:3, c(1, -1, 1), prob = 0.5),
               "weights")
  expect_warning(weighted_quantile_general(1:3, rep(0, 3), prob = 0.5),
                 "uniform")
})

test_that("check_positive_integer enforces integer bounds", {
  expect_error(check_positive_integer(1e10, "k"), "positive integer")
  expect_equal(check_positive_integer(3, "k"), 3L)
})

test_that("spatial_kernel_weights validates and bounds default bandwidth", {
  set.seed(4)
  s <- cbind(runif(50), runif(50))
  expect_error(spatial_kernel_weights(c(Inf, 0), s), "finite")
  expect_error(spatial_kernel_weights(c(0, 0), s, t0 = c(1, 2),
                                      t = rep(1, 50)), "t0")
  expect_error(spatial_kernel_weights(c(0, 0), s, t0 = 1,
                                      t = rep(NA_real_, 50)), "finite")
  big <- cbind(runif(3000), runif(3000))
  w <- spatial_kernel_weights(c(0.5, 0.5), big)
  expect_equal(length(w), 3000)
  expect_true(all(is.finite(w)))
})

test_that("areal_neighbor_weights symmetrises and rejects bad adjacency", {
  adj <- matrix(c(0, 1, 0,
                  0, 0, 1,
                  0, 0, 0), nrow = 3, byrow = TRUE)
  expect_warning(w <- areal_neighbor_weights(3, adj), "symmetric")
  expect_true(w[2] > 0 && w[1] > 0 && w[1] < w[2])
  adj_na <- adj; adj_na[1, 2] <- NA
  expect_error(areal_neighbor_weights(1, adj_na), "missing")
  adj_neg <- adj; adj_neg[1, 2] <- -1
  expect_error(areal_neighbor_weights(1, adj_neg), "negative")
  expect_error(areal_neighbor_weights(1.5, adj), "positive integer")
  # weighted entries are binarised: same result as 0/1 version
  adj_w <- adj * 7
  expect_warning(w2 <- areal_neighbor_weights(3, adj_w), "symmetric")
  expect_equal(w, w2)
})

test_that("extract_spatial_coords never uses all data.frame columns", {
  df <- data.frame(east_m = 1:3, north_m = 4:6, y = 7:9)
  expect_error(extract_spatial_coords(df), "coords")
  expect_equal(unname(extract_spatial_coords(
    df, coords = c("east_m", "north_m"))),
    matrix(c(1:3, 4:6), ncol = 2))
  expect_error(extract_spatial_coords(df, coords = "east_m"), "coords")
  expect_error(extract_spatial_coords(df, coords = c("east_m", "east_m")),
               "distinct")
  df_chr <- data.frame(x = c("a", "b"), y = 1:2)
  expect_error(extract_spatial_coords(df_chr), "numeric")
  expect_error(extract_spatial_coords(matrix(letters[1:4], ncol = 2)),
               "numeric")
})

test_that("sp_adjacency symmetrises, rejects NA, validates nb indices", {
  m <- matrix(c(0, 1, 0,
                0, 0, 1,
                0, 0, 0), nrow = 3, byrow = TRUE)
  expect_warning(adj <- sp_adjacency(m), "symmetric")
  expect_equal(adj, t(adj))
  expect_equal(adj[2, 1], 1)
  m_na <- m; m_na[1, 2] <- NA
  expect_error(sp_adjacency(m_na), "missing")
  nb_bad <- structure(list(c(2L), c(1L, 99L), c(2L)), class = "nb")
  expect_error(sp_adjacency(nb_bad), "Neighbour indices")
  nb_frac <- structure(list(1.5, 1, 2), class = "nb")
  expect_error(sp_adjacency(nb_frac), "Neighbour indices")
  nb_asym <- structure(list(c(2L), c(3L), integer(0)), class = "nb")
  expect_warning(adj2 <- sp_adjacency(nb_asym), "symmetric")
  expect_equal(adj2, t(adj2))
  # spdep no-neighbour encoding (single 0) is accepted
  nb_none <- structure(list(0L, c(1L, 3L), 2L), class = "nb")
  expect_warning(adj3 <- sp_adjacency(nb_none), "symmetric")
  expect_equal(adj3[1, 2], 1)
})

test_that("estimate_anisotropic_transform caps points before pairs", {
  set.seed(5)
  n <- 5000
  coords <- cbind(runif(n), runif(n))
  res <- estimate_anisotropic_transform(coords, rnorm(n))
  expect_true(is.list(res))
  expect_true(res$ratio >= 1)
})

test_that("exact weighting is not passed to predict for CV+", {
  set.seed(6)
  s <- cbind(runif(40), runif(40)); y <- rnorm(40)
  expect_warning(
    out <- scp_geostatistical(s, y, s0 = cbind(0.5, 0.5),
                              calibration = "cv+", weighting = "exact",
                              seed = 1),
    "only available for split")
  expect_true(all(is.finite(out$lower)) && all(is.finite(out$upper)))
})

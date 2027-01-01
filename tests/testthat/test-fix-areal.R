# Regression tests for the 0.2.1 code-review fixes in scp_areal(),
# select_bandwidth() and sp_predictor().

path_adj <- function(n) {
  adj <- matrix(0, n, n)
  for (i in seq_len(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
  adj
}

test_that("areal calibration scores exclude the target response (double leave-out)", {
  # A pred_fun that records every training index set it is shown. For the
  # calibration score of unit j used for target i, neither i nor j may
  # appear in training. We verify this indirectly but exactly: changing
  # y[i] must not change qhat[i] through the scores -- with the old
  # single-leave-out scores it did, because scores of neighbours were
  # fitted on y[i]. Here pred is the training mean, so the centre moves
  # with y[i] excluded only; qhat[i] must be invariant to y[i] itself
  # when y[i] is replaced by an extreme value... except that scores
  # |y[j] - pred| do not involve y[i] at all under double leave-out.
  set.seed(3)
  n <- 15
  adj <- path_adj(n)
  y <- rnorm(n)
  mean_pred <- function(y_train, X_train, idx_train, idx_target, adjacency) {
    mean(y_train)
  }
  out1 <- scp_areal(y, adjacency = adj, pred_fun = mean_pred, alpha = 0.2)
  y2 <- y; y2[7] <- 1000
  out2 <- scp_areal(y2, adjacency = adj, pred_fun = mean_pred, alpha = 0.2)
  expect_equal(out2$qhat[7], out1$qhat[7])
  # Centre for unit 7 also excludes y[7].
  expect_equal(out2$pred[7], out1$pred[7])
})

test_that("areal exact weighting is rejected with a clear error", {
  adj <- path_adj(12)
  expect_error(scp_areal(rnorm(12), adjacency = adj, weighting = "exact"),
               "not available for areal")
})

test_that("areal validation: n, Inf, factor, X, pred_fun, decay, ambiguity", {
  adj12 <- path_adj(12)
  expect_error(scp_areal(c(1, 2), adjacency = path_adj(2)), "at least 3")
  expect_warning(scp_areal(rnorm(5), adjacency = path_adj(5)),
                 "very small")
  y <- rnorm(12); y[1] <- Inf
  expect_error(scp_areal(y, adjacency = adj12), "non-finite")
  expect_error(scp_areal(factor(rep(c("a", "b"), 6)), adjacency = adj12),
               "numeric vector")
  expect_error(scp_areal(rnorm(12), X = matrix(Inf, 12, 1),
                         adjacency = adj12), "non-finite")
  expect_error(scp_areal(rnorm(12),
                         X = data.frame(a = rnorm(12), b = letters[1:12]),
                         adjacency = adj12), "only numeric")
  expect_error(scp_areal(rnorm(12), adjacency = adj12, pred_fun = "mean"),
               "must be a function")
  expect_warning(scp_areal(rnorm(12), adjacency = adj12, decay = 100),
                 "very large")
  df <- data.frame(rate = rnorm(12))
  expect_error(scp_areal(rnorm(12), data = df, response = "rate",
                         adjacency = adj12), "Ambiguous")
  expect_error(scp_areal(df, adjacency = adj12), "response")
  expect_error(scp_areal("rate", response = "rate", adjacency = adj12),
               "requires 'data'")
  out <- scp_areal("rate", data = df, adjacency = adj12)
  expect_equal(length(out$pred), 12)
  expect_true(all(c("qhat", "resid_abs", "decay") %in% names(out)))
})

test_that("areal with covariates works and isolated units warn once", {
  set.seed(4)
  n <- 20
  adj <- path_adj(n)
  X <- matrix(rnorm(n * 2), ncol = 2)
  y <- 2 * X[, 1] - X[, 2] + rnorm(n, sd = 0.1)
  out <- scp_areal(y, X = X, adjacency = adj, alpha = 0.1)
  expect_true(all(out$upper >= out$lower))
  expect_gt(mean(y >= out$lower & y <= out$upper), 0.7)

  adj_iso <- path_adj(12); adj_iso[1, ] <- 0; adj_iso[, 1] <- 0
  expect_warning(scp_areal(rnorm(12), adjacency = adj_iso),
                 "no reachable neighbours")
  adj_asym <- path_adj(12); adj_asym[1, 2] <- 0
  expect_warning(scp_areal(rnorm(12), adjacency = adj_asym),
                 "not symmetric")
})

test_that("select_bandwidth is reproducible without a seed and preserves RNG", {
  set.seed(1)
  s <- cbind(runif(100), runif(100))
  y <- sin(3 * s[, 1]) + rnorm(100, sd = 0.3)
  set.seed(99); before <- .Random.seed
  r1 <- suppressWarnings(select_bandwidth(s, y, candidates = c(0.1, 0.3, 1)))
  expect_identical(.Random.seed, before)
  r2 <- suppressWarnings(select_bandwidth(s, y, candidates = c(0.1, 0.3, 1)))
  expect_identical(r1$coverage, r2$coverage)
  expect_identical(attr(r1, "best_bandwidth"), attr(r2, "best_bandwidth"))
  expect_identical(attr(r1, "seed"), 42L)
  # Scale invariance of the selection rule.
  r3 <- suppressWarnings(select_bandwidth(s, y * 1e6,
                                          candidates = c(0.1, 0.3, 1)))
  expect_identical(attr(r3, "best_bandwidth"), attr(r1, "best_bandwidth"))
})

test_that("select_bandwidth validation and edge-of-grid warning", {
  set.seed(1)
  s <- cbind(runif(60), runif(60)); y <- rnorm(60)
  expect_error(select_bandwidth(s, y, seed = 1.5), "integer")
  expect_error(select_bandwidth(s, y, scale_coords = "yes"), "TRUE or FALSE")
  expect_error(select_bandwidth(s, y, coord_weights = c(1, -1)),
               "coord_weights")
  expect_error(select_bandwidth(s, y, coord_weights = 1), "coord_weights")
  y_inf <- y; y_inf[1] <- Inf
  expect_error(select_bandwidth(s, y_inf), "non-finite")
  expect_error(select_bandwidth(s, factor(rep(c("a", "b"), 30))),
               "numeric vector")
  expect_warning(select_bandwidth(s, y, candidates = c(0.2, 0.4),
                                  pred_fun = "mean", method = "trend"),
                 "ignored")
  # A single candidate cannot be at a grid edge; two candidates always
  # select an edge, so the warning must fire.
  expect_warning(select_bandwidth(s, y, candidates = c(0.05, 5)),
                 "end of the candidate grid")
})

test_that("sp_predictor validates p, degree and ...", {
  expect_error(sp_predictor("idw", p = -1), "greater than")
  expect_error(sp_predictor("idw", p = NA_real_), "single finite")
  expect_error(sp_predictor("trend", degree = 3), "must be 1 or 2")
  expect_error(sp_predictor("trend", degree = 1.5), "must be 1 or 2")
  expect_error(sp_predictor("trend", family = "gaussian"),
               "only supported")
  expect_warning(sp_predictor("mean", p = 2), "ignored")
})

test_that("trend uses all dimensions and is stable in UTM units", {
  set.seed(5)
  s <- cbind(runif(60), runif(60), runif(60))
  y <- 1 + 2 * s[, 3] + rnorm(60, sd = 0.01)
  pred <- sp_predictor("trend", degree = 1)(s, y, s)
  expect_gt(cor(pred, y), 0.99)
  # Same surface in metres: centring/scaling must keep it finite/accurate.
  s_utm <- cbind(500000 + 1000 * s[, 1], 4000000 + 1000 * s[, 2])
  y2 <- 3 + 0.001 * (s_utm[, 1] - 500000) + rnorm(60, sd = 0.01)
  pred2 <- sp_predictor("trend")(s_utm, y2, s_utm)
  expect_true(all(is.finite(pred2)))
  expect_gt(cor(pred2, y2), 0.9)
})

test_that("predictor input validation: dimensions, NA/Inf, vector point", {
  s <- matrix(runif(40), ncol = 2); y <- rnorm(20)
  expect_error(sp_predictor("idw")(s, y, matrix(runif(6), ncol = 3)),
               "same number of coordinate columns")
  expect_error(sp_predictor("mean")(s, y[-1], s), "must match")
  s_na <- s; s_na[1, 1] <- NA
  expect_error(sp_predictor("trend")(s_na, y, s), "non-finite")
  y_inf <- y; y_inf[1] <- Inf
  expect_error(sp_predictor("idw")(s, y_inf, s), "non-finite")
  # Single query point as a plain vector.
  one <- sp_predictor("idw")(s, y, c(0.5, 0.5))
  expect_length(one, 1)
})

test_that("IDW is numerically stable near and far", {
  s <- rbind(c(0, 0), c(1, 0), c(0, 1))
  y <- c(10, 0, 0)
  near <- sp_predictor("idw", p = 10)(s, y, matrix(c(1e-9, 0), nrow = 1))
  expect_true(is.finite(near))
  expect_gt(near, 9)
  far <- sp_predictor("idw", p = 2)(s, y, matrix(c(1e8, 1e8), nrow = 1))
  expect_true(is.finite(far))
  exact <- sp_predictor("idw")(s, y, matrix(c(0, 0), nrow = 1))
  expect_equal(exact, 10)
})

test_that("GAM fallback is messaged, never silent", {
  skip_if(requireNamespace("mgcv", quietly = TRUE),
          "mgcv available; fallback path not exercised")
  set.seed(6)
  s <- matrix(runif(60), ncol = 2); y <- rnorm(30)
  expect_message(sp_predictor("gam")(s, y, s), "falling back")
})

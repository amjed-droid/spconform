test_that("invalid bandwidths and scalars are rejected clearly", {
  set.seed(1)
  s <- cbind(runif(40), runif(40)); y <- rnorm(40)
  expect_error(scp_fit(s, y, bandwidth = 0), "bandwidth")
  expect_error(scp_fit(s, y, bandwidth = -1), "bandwidth")
  expect_error(scp_fit(s, y, bandwidth = NA_real_), "bandwidth")
  expect_error(scp_fit(s, y, temporal_bandwidth = 0,
                       t_train = rep(1:4, each = 10)), "temporal_bandwidth")
  expect_error(scp_fit(s, y, k_neighbors = 2.5), "positive integer")
  expect_error(scp_fit(s, y, alpha = c(0.1, 0.2)), "single finite")
  expect_error(scp_fit(s, y, split = c(0.5, 0.6)), "single finite")
  expect_error(spatial_kernel_weights(c(0, 0), s, bandwidth = 0), "bandwidth")
})

test_that("pred_fun output is validated", {
  set.seed(1)
  s <- cbind(runif(40), runif(40)); y <- rnorm(40)
  bad_len <- function(s_tr, y_tr, s_new) 1
  bad_na <- function(s_tr, y_tr, s_new) rep(NA_real_, nrow(s_new))
  expect_error(scp_fit(s, y, pred_fun = bad_len, seed = 1), "length")
  expect_error(scp_fit(s, y, pred_fun = bad_na, seed = 1), "non-finite")
})

test_that("seed does not disturb the user's RNG state", {
  set.seed(99)
  before <- .Random.seed
  s <- cbind(runif(40), runif(40)); y <- rnorm(40)
  # reset so the comparison is against the state before scp_fit only
  set.seed(99); before <- .Random.seed
  invisible(scp_fit(s, y, seed = 42))
  expect_identical(.Random.seed, before)
})

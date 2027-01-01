test_that("scale_coords standardises from training data only", {
  set.seed(4)
  # second coordinate on a vastly larger scale (e.g. metres vs km)
  s <- cbind(runif(80), runif(80) * 10000)
  y <- sin(3 * s[, 1]) + rnorm(80, sd = 0.2)
  fit <- scp_fit(s, y, scale_coords = TRUE, seed = 1)
  set.seed(1)
  fit_idx <- sample(seq_len(80), 40)
  expect_equal(unname(fit$coord_center), unname(colMeans(s[fit_idx, ])))
  expect_equal(unname(fit$coord_scale),
               unname(apply(s[fit_idx, ], 2, sd)))
  out <- predict(fit, cbind(0.5, 5000), alpha = 0.1)
  expect_true(is.finite(out$lower) && is.finite(out$upper))
  expect_error(scp_fit(s, y, coord_weights = c(1, -1)), "coord_weights")
  expect_error(scp_fit(s, y, coord_weights = 1), "coord_weights")
})

test_that("split scale_coords uses fitting partition only", {
  set.seed(7)
  s <- cbind(rnorm(40), rnorm(40) * 100)
  y <- rnorm(40)
  fit <- scp_fit(s, y, scale_coords = TRUE, seed = 3, split = 0.5)
  # Reproduce the split the function draws with seed 3
  set.seed(3)
  fit_idx <- sample(seq_len(40), 20)
  expect_equal(unname(fit$coord_center), unname(colMeans(s[fit_idx, ])))
  expect_equal(unname(fit$coord_scale),
               unname(apply(s[fit_idx, ], 2, stats::sd)))
})

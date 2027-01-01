test_that("small calibration sets warn and CV+ uses all points", {
  set.seed(2)
  s <- cbind(runif(12), runif(12)); y <- rnorm(12)
  expect_warning(scp_fit(s, y, split = 0.65, seed = 1), "very small")
  fit <- scp_fit(s, y, calibration = "cv+", nfolds = 4, seed = 1)
  expect_equal(nrow(fit$s_cal), 12)
  out <- predict(fit, cbind(c(0.5, 0.2), c(0.5, 0.8)), alpha = 0.1)
  expect_true(all(out$lower <= out$upper))
  expect_true(all(is.finite(out$lower)))
})

test_that("jackknife+ produces finite ordered intervals", {
  set.seed(3)
  s <- cbind(runif(30), runif(30)); y <- sin(3 * s[, 1]) + rnorm(30, sd = 0.2)
  fit <- scp_fit(s, y, calibration = "jackknife+", seed = 1)
  out <- predict(fit, s[1:5, ], alpha = 0.1)
  expect_true(all(out$lower <= out$pred))
  expect_true(all(out$pred <= out$upper))
})

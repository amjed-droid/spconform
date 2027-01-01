# Regression tests for the 0.2.1 diagnose/methods review fixes.

make_obj <- function(pred, lower, upper, alpha = 0.1, type = "geostatistical") {
  structure(list(pred = pred, lower = lower, upper = upper,
                 alpha = alpha, type = type),
            class = c("spconform", "list"))
}

test_that("diagnose scores are true |y - pred|, half-widths separate", {
  obj <- make_obj(pred = c(0, 10), lower = c(-2, 9), upper = c(2, 11))
  d <- diagnose(obj, y_true = c(1, 13), plot = FALSE)
  expect_equal(d$raw_scores, c(1, 3))
  expect_equal(d$raw_residuals, c(1, 3))
  expect_equal(d$raw_half_widths, c(2, 1))
  expect_equal(d$scores$mean, 2)
  expect_equal(d$half_widths$mean, 1.5)
})

test_that("diagnose/coverage use one complete-case denominator", {
  obj <- make_obj(pred = c(0, 0, 0), lower = c(-1, -1, -1),
                  upper = c(1, 1, 1))
  y <- c(0, 5, NA)
  d <- diagnose(obj, y, plot = FALSE)
  expect_equal(d$marginal$n, 2)
  expect_equal(d$marginal$n_total, 3)
  expect_equal(d$marginal$n_missing, 1)
  expect_equal(d$marginal$coverage, 0.5)
  expect_equal(d$marginal$mean_width, 2)
  expect_true(is.na(d$raw_scores[3]))

  rep <- coverage_report(obj, y)
  expect_equal(rep$n, 2)
  expect_equal(rep$n_missing, 1)
  expect_equal(rep$coverage, 0.5)
  expect_equal(rep$mean_width, 2)
  rep_na <- coverage_report(obj, y, na.rm = FALSE)
  expect_true(is.na(rep_na$coverage))
  expect_true(is.na(rep_na$winkler_score))
})

test_that("coverage_report rejects dead modality objects clearly", {
  for (cl in c("spconform_classification", "spconform_count",
               "spconform_multivariate")) {
    obj <- structure(list(pred = 1, alpha = 0.1), class = c(cl, "list"))
    expect_error(coverage_report(obj, 1), "does not support")
  }
  expect_error(coverage_report(make_obj(0, -1, 1), factor("a")),
               "numeric")
})

test_that("boundary distance is to hull edges, not vertices", {
  # Square hull; centre point is 0.5 from every edge but ~0.707 from
  # every vertex. Edge-midpoint-adjacent point is 0.01 from the edge.
  s <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1),
             c(0.5, 0.5), c(0.5, 0.01), c(0.5, 0.3), c(0.2, 0.5))
  n <- nrow(s)
  obj <- make_obj(rep(0, n), rep(-1, n), rep(1, n))
  b <- boundary_diagnostics(obj, rep(0, n), s, threshold = 0.05)
  expect_equal(b$dist_to_boundary[5], 0.5, tolerance = 1e-10)
  expect_equal(b$dist_to_boundary[6], 0.01, tolerance = 1e-10)
  expect_true(b$is_near[6])
  expect_false(b$is_near[5])
  # Default threshold is 10% of hull diameter, not the median distance.
  b_def <- boundary_diagnostics(obj, rep(0, n), s)
  expect_equal(b_def$threshold, 0.1 * sqrt(2), tolerance = 1e-10)
  expect_error(boundary_diagnostics(obj, rep(0, 3), s), "length")
  expect_error(boundary_diagnostics(obj, rep(0, n), s, threshold = -1),
               "threshold")
})

test_that("boundary/strata NA rows are excluded, not counted as misses", {
  set.seed(3)
  s <- cbind(runif(40), runif(40))
  obj <- make_obj(rep(0, 40), rep(-1, 40), rep(1, 40))
  y <- rep(0, 40); y[1:4] <- NA
  b <- boundary_diagnostics(obj, y, s)
  expect_equal(b$n_missing, 4)
  expect_equal(b$near_boundary$n + b$far_boundary$n, 36)
  expect_equal(sum(b$coverage_table), 36)
  expect_equal(b$near_boundary$coverage, 1)

  st <- suppressWarnings(strata_diagnostics(obj, y, s, n_bins = 2))
  expect_equal(sum(st$strata$n), 36)
  expect_equal(sum(st$strata$n_total), 40)
  expect_true(all(st$strata$coverage == 1))
  expect_error(strata_diagnostics(obj, y[1:5], s), "length")
  expect_error(strata_diagnostics(obj, y, s, n_bins = 2.5), "integer")
  expect_error(strata_diagnostics(obj, y, s, n_bins = 0), "n_bins")
})

test_that("strata warns about small strata", {
  s <- rbind(c(0, 0), c(0.01, 0.01), c(1, 1), c(1.01, 1.01),
             c(2, 0), c(0, 2))
  obj <- make_obj(rep(0, 6), rep(-1, 6), rep(1, 6))
  expect_warning(strata_diagnostics(obj, rep(0, 6), s, n_bins = 3),
                 "fewer than 5")
})

test_that("spatial_moran reports non-computable cases honestly", {
  s <- cbind(runif(10), runif(10))
  m_const <- spatial_moran(rep(0, 10), y_true = rep(1, 10), s_test = s)
  expect_false(m_const$computable)
  expect_true(is.na(m_const$moran_i))
  expect_true(is.na(m_const$p_value))
  expect_true(is.na(m_const$is_random))
  expect_match(capture.output(print(m_const))[3], "not computable")

  s_same <- matrix(0.5, nrow = 10, ncol = 2)
  m_same <- spatial_moran(rep(0, 10), y_true = rnorm(10), s_test = s_same)
  expect_false(m_same$computable)

  expect_error(spatial_moran(rep(0, 10),
                             y_true = c(rnorm(9), NA), s_test = s),
               "finite")
  s_na <- s; s_na[1, 1] <- NA
  expect_error(spatial_moran(rep(0, 10), y_true = rnorm(10), s_test = s_na),
               "finite")
})

test_that("spatial_moran gives duplicate locations maximal weight", {
  set.seed(4)
  s <- rbind(c(0, 0), c(0, 0), cbind(runif(18), runif(18)))
  y <- rnorm(20)
  m <- spatial_moran(rep(0, 20), y_true = y, s_test = s)
  expect_true(m$computable)
  expect_true(is.finite(m$moran_i))
})

test_that("predict.spconform default interval is consistent", {
  set.seed(5)
  s <- cbind(runif(60), runif(60))
  y <- sin(3 * s[, 1]) + rnorm(60, sd = 0.2)
  out <- scp_geostatistical(s[1:45, ], y[1:45], s[46:60, ],
                            alpha = 0.1, seed = 1)
  expect_true(is.numeric(predict(out)))
  expect_length(predict(out), 15)
  expect_true(is.matrix(predict(out, interval = "prediction")))
  if (!is.null(out$fit)) {
    p_new <- predict(out, newdata = s[46:50, ])
    expect_true(is.numeric(p_new))
    expect_length(p_new, 5)
  }
  expect_error(predict(out, alpha = 0.05), "only used")
})

test_that("predict.spconform_fit downgrades exact with CV+ and validates", {
  set.seed(6)
  s <- cbind(runif(60), runif(60))
  y <- sin(3 * s[, 1]) + rnorm(60, sd = 0.2)
  fit_cv <- scp_fit(s, y, calibration = "cv+", nfolds = 4, seed = 1)
  expect_warning(
    p <- predict(fit_cv, newdata = s[1:5, ], weighting = "exact"),
    "downgrading to local")
  expect_equal(p$weighting, "local")
  expect_true(all(is.finite(p$lower)))

  fit <- scp_fit(s, y, seed = 1)
  expect_error(predict(fit, newdata = s[1:5, ], n_cores = 0), "n_cores")
  expect_error(predict(fit, newdata = s[1:5, ], n_cores = 1.5), "integer")
  expect_error(predict(fit, newdata = s[1:5, ], parallel = "yes"),
               "parallel")
  expect_error(predict(fit, newdata = cbind(s[1:5, ], 1)), "columns")
  s_inf <- s[1:5, ]; s_inf[1, 1] <- Inf
  expect_error(predict(fit, newdata = s_inf), "finite")
  expect_error(predict(fit, newdata = s[1:5, ],
                       t_new = c(1, 2, NA, 4, 5)), "finite")
  expect_warning(predict(fit, newdata = s[1:5, ], t_new = 1:5),
                 "ignored")
  # interval = "none" does not need alpha
  expect_length(predict(fit, newdata = s[1:5, ], interval = "none",
                        alpha = 2), 5)
})

test_that("plot/summary/as.data.frame handle overrides, NA, lengths", {
  obj <- make_obj(pred = c(0, 1, NA), lower = c(-1, 0, NA),
                  upper = c(1, 2, NA))
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_silent(plot(obj, y_true = c(0, 1, 2), pch = 2, main = "T",
                     ylim = c(-2, 3), col = "blue"))
  expect_error(plot(obj, y_true = 1:2), "length")

  out_sum <- capture.output(summary(obj))
  expect_true(any(grepl("Mean interval width: 2", out_sum)))

  obj2 <- make_obj(pred = c(0, 1), lower = c(-1, 0), upper = c(1, 2))
  obj2$s0 <- matrix(c(0.1, 0.2, 0.3, 0.4), ncol = 2,
                    dimnames = list(NULL, c("pred", "y")))
  df <- as.data.frame(obj2)
  expect_true("coord_pred" %in% names(df))
  expect_equal(anyDuplicated(names(df)), 0L)
  expect_error(as.data.frame(obj2, row.names = "a"), "row.names")
  df_rn <- as.data.frame(obj2, row.names = c("a", "b"))
  expect_equal(rownames(df_rn), c("a", "b"))

  obj3 <- obj2; obj3$s0 <- matrix(1:6, ncol = 2)
  expect_error(as.data.frame(obj3), "one row per prediction")
})

test_that("residuals validates y_true", {
  obj <- make_obj(pred = c(1, 2), lower = c(0, 1), upper = c(2, 3))
  expect_equal(residuals(obj, c(1.5, 1)), c(0.5, -1))
  expect_equal(residuals(obj, c(1.5, 1), type = "abs"), c(0.5, 1))
  expect_error(residuals(obj, factor(c("a", "b"))), "numeric")
  expect_error(residuals(obj, 1), "length")
})

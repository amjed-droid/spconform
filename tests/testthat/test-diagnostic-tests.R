test_that("coverage_report returns an exact binomial p-value", {
  set.seed(5)
  s <- cbind(runif(80), runif(80)); y <- sin(3 * s[, 1]) + rnorm(80, sd = 0.2)
  out <- scp_geostatistical(s[1:60, ], y[1:60], s[61:80, ],
                            alpha = 0.1, seed = 1)
  rep <- coverage_report(out, y[61:80])
  expect_true(is.finite(rep$coverage_p_value))
  expect_length(rep$coverage_conf_int, 2)
})

test_that("boundary and strata diagnostics return p-values", {
  set.seed(6)
  s <- cbind(runif(100), runif(100)); y <- sin(3 * s[, 1]) + rnorm(100, sd = 0.2)
  out <- scp_geostatistical(s[1:70, ], y[1:70], s[71:100, ],
                            alpha = 0.1, seed = 1)
  b <- boundary_diagnostics(out, y[71:100], s[71:100, ])
  expect_true(is.finite(b$fisher_p_value))
  st <- strata_diagnostics(out, y[71:100], s[71:100, ], n_bins = 2)
  expect_true("covered" %in% names(st$strata))
  expect_true(is.na(st$homogeneity_p_value) ||
              is.finite(st$homogeneity_p_value))
})

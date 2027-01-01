test_that("sf polygon input works end to end", {
  skip_if_not_installed("sf")
  nc <- sf::st_read(system.file("shape/nc.shp", package = "sf"),
                    quiet = TRUE)
  out <- scp_areal(nc, response = "BIR74", alpha = 0.1)
  expect_equal(length(out$pred), nrow(nc))
  expect_true(all(out$lower <= out$upper))
})

test_that("spdep nb / listw adjacency works", {
  skip_if_not_installed("spdep")
  skip_if_not_installed("sf")
  nc <- sf::st_read(system.file("shape/nc.shp", package = "sf"),
                    quiet = TRUE)
  nb <- spdep::poly2nb(nc)
  out_nb <- scp_areal(nc$BIR74, adjacency = nb, alpha = 0.1)
  expect_equal(length(out_nb$pred), nrow(nc))
  lw <- spdep::nb2listw(nb, style = "B", zero.policy = TRUE)
  out_lw <- scp_areal(nc$BIR74, adjacency = lw, alpha = 0.1)
  expect_equal(length(out_lw$pred), nrow(nc))
})

test_that("gam predictor works when mgcv is available", {
  skip_if_not_installed("mgcv")
  set.seed(7)
  s <- cbind(runif(80), runif(80)); y <- sin(3 * s[, 1]) + rnorm(80, sd = 0.2)
  fit <- scp_fit(s, y, method = "gam", seed = 1)
  out <- predict(fit, s[1:5, ], alpha = 0.1)
  expect_true(all(is.finite(out$lower)))
})

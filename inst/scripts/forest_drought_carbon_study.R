#' ============================================================================
#' Case Study: Detecting Forest Drought Vulnerability & Climate Model Failure
#' Using Localized Spatial Conformal Prediction (spconform)
#'
#' Proxy for JULES / Global Carbon Budget Gridded GPP (0.5 deg x 0.5 deg)
#' ============================================================================

library(spconform)

set.seed(2026)

# ----------------------------------------------------------------------------
# Step A: Build 20x20 Spatial Grid (400 cells) & Adjacency Matrix
# ----------------------------------------------------------------------------
nx <- 20
ny <- 20
n_cells <- nx * ny

grid_df <- expand.grid(cell_x = 1:nx, cell_y = 1:ny)
grid_df$cell_id <- seq_len(n_cells)
s_coords <- as.matrix(grid_df[, c("cell_x", "cell_y")])

# Build Queen contiguity adjacency matrix (8-neighborhood)
adj <- matrix(0, nrow = n_cells, ncol = n_cells)
for (i in seq_len(n_cells)) {
  nbrs <- which(
    abs(grid_df$cell_x - grid_df$cell_x[i]) <= 1 &
    abs(grid_df$cell_y - grid_df$cell_y[i]) <= 1 &
    seq_len(n_cells) != i
  )
  adj[i, nbrs] <- 1
}

# Optional: If using real satellite/raster data (e.g. terra / geodata / MODISTools):
# library(terra)
# r <- rast(nrows = 20, ncols = 20, xmin = -65, xmax = -55, ymin = -10, ymax = 0)
# values(r) <- ... # load MODIS GPP or NDVI
# adj <- sp_adjacency(sf::st_as_sf(as.polygons(r)), contiguity = "queen")

# ----------------------------------------------------------------------------
# Simulate Pre-Drought (Normal) vs Drought Climate & GPP
# ----------------------------------------------------------------------------
# Spatial climate gradients
temp_normal <- 24 + 0.15 * grid_df$cell_x + 0.10 * grid_df$cell_y + rnorm(n_cells, 0, 0.4)
precip_normal <- 180 - 2.0 * grid_df$cell_x + 1.5 * grid_df$cell_y + rnorm(n_cells, 0, 5)

# True ecological GPP response under normal conditions (gC m^-2 day^-1)
gpp_normal <- 6.0 + 0.12 * temp_normal + 0.015 * precip_normal + rnorm(n_cells, 0, 0.25)

# Drought event: concentrated in the eastern/northeastern sector (cell_x > 12)
drought_zone <- (grid_df$cell_x > 12)
temp_drought <- temp_normal + ifelse(drought_zone, 4.5, 0.8) + rnorm(n_cells, 0, 0.3)
precip_drought <- precip_normal - ifelse(drought_zone, 75, 10) + rnorm(n_cells, 0, 4)

# True GPP during drought: non-linear ecosystem collapse & higher volatility in drought zone
gpp_drought <- 6.0 + 0.12 * temp_drought + 0.015 * precip_drought -
  ifelse(drought_zone, 2.8 + 0.15 * (grid_df$cell_x - 12), 0) +
  rnorm(n_cells, 0, ifelse(drought_zone, 0.85, 0.25))

# ----------------------------------------------------------------------------
# Step B: Physical Model Proxy (JULES-like model trained on normal conditions)
# ----------------------------------------------------------------------------
normal_data <- data.frame(gpp = gpp_normal, temp = temp_normal, precip = precip_normal)
jules_proxy_fit <- lm(gpp ~ temp + precip, data = normal_data)

# Model-agnostic pred_fun for scp_geostatistical (predicts using JULES proxy)
pred_fun_jules <- function(s_train, y_train, s_new) {
  # Match s_new rows to drought covariates via nearest grid coordinate
  idx_new <- apply(s_new, 1, function(pt) {
    which.min((s_coords[, 1] - pt[1])^2 + (s_coords[, 2] - pt[2])^2)
  })
  new_covs <- data.frame(temp = temp_drought[idx_new], precip = precip_drought[idx_new])
  as.numeric(predict(jules_proxy_fit, newdata = new_covs))
}

# ----------------------------------------------------------------------------
# Step C: Apply spconform to Detect Model Failure & Forest Vulnerability
# ----------------------------------------------------------------------------
# 1. Geostatistical conformal prediction (90% intervals)
set.seed(42)
train_idx <- sample(n_cells, floor(0.6 * n_cells))
test_idx  <- setdiff(seq_len(n_cells), train_idx)

out_geo <- scp_geostatistical(
  s_train  = s_coords[train_idx, ],
  y_train  = gpp_drought[train_idx],
  s0       = s_coords[test_idx, ],
  pred_fun = pred_fun_jules,
  alpha    = 0.10,
  seed     = 42
)

# Overall coverage report
cat("\n=== Overall Drought Coverage Report (Nominal = 90%) ===\n")
print(coverage_report(out_geo, gpp_drought[test_idx]))

# Compare Stable Zone vs Drought-Affected Zone
is_drought_test <- drought_zone[test_idx]
cat("\n=== Stable Zone Coverage ===\n")
cov_stable <- mean(gpp_drought[test_idx][!is_drought_test] >= out_geo$lower[!is_drought_test] &
                   gpp_drought[test_idx][!is_drought_test] <= out_geo$upper[!is_drought_test])
width_stable <- mean(out_geo$upper[!is_drought_test] - out_geo$lower[!is_drought_test])
cat(sprintf("Empirical Coverage: %.3f | Mean Width: %.3f\n", cov_stable, width_stable))

cat("\n=== Drought-Affected Zone Coverage ===\n")
cov_drought <- mean(gpp_drought[test_idx][is_drought_test] >= out_geo$lower[is_drought_test] &
                    gpp_drought[test_idx][is_drought_test] <= out_geo$upper[is_drought_test])
width_drought <- mean(out_geo$upper[is_drought_test] - out_geo$lower[is_drought_test])
cat(sprintf("Empirical Coverage: %.3f | Mean Width: %.3f\n", cov_drought, width_drought))

# 2. Areal conformal prediction using the Queen contiguity graph
out_areal <- scp_areal(
  y         = gpp_drought,
  X         = cbind(temp_drought, precip_drought),
  adjacency = adj,
  alpha     = 0.10
)
cat("\n=== Areal Conformal Coverage Report ===\n")
print(coverage_report(out_areal, gpp_drought))

# 3. Spatial Diagnostics (Strata, Boundary Effects, Moran's I)
diag <- diagnose(out_geo, y_true = gpp_drought[test_idx], s_test = s_coords[test_idx, ])
print(diag)
plot(diag)

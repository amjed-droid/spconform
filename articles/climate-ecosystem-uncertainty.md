# Spatial Uncertainty Quantification for Gridded Climate & Ecosystem Models

## Overview

Process-based land surface and climate models (such as **JULES** in the
Global Carbon Budget) predict gridded forest productivity (Gross Primary
Productivity, **GPP**) from meteorological drivers like temperature and
precipitation. When an extreme climate event—such as a severe regional
drought—hits an ecosystem, these models often fail to capture non-linear
ecosystem collapse and increased local volatility.

This vignette demonstrates how `spconform` wraps around any climate or
ecosystem model to:

1.  Generate **distribution-free 90% conformal prediction intervals**
    across gridded spatial cells
    ([`scp_geostatistical()`](https://amjed-droid.github.io/spconform/reference/scp_geostatistical.md)
    and
    [`scp_areal()`](https://amjed-droid.github.io/spconform/reference/scp_areal.md)).
2.  Audit **where and how the underlying model fails** using
    [`coverage_report()`](https://amjed-droid.github.io/spconform/reference/coverage_report.md)
    and
    [`diagnose()`](https://amjed-droid.github.io/spconform/reference/diagnose.md).
3.  Pinpoint **drought-induced forest vulnerability** through localized
    drops in conditional coverage and spikes in interval width across
    spatial strata.

------------------------------------------------------------------------

## Step 1: Gridded Carbon & Climate Setup (20×20 Grid)

We construct a $`20 \times 20`$ spatial grid ($`400`$ cells, analogous
to $`0.5^\circ \times 0.5^\circ`$ gridded climate model outputs) along
with a **Queen contiguity** adjacency matrix. We simulate normal
(pre-drought) and drought conditions where a severe drought strikes the
eastern sector (`cell_x > 12`).

``` r

library(spconform)

set.seed(2026)

nx <- 20
ny <- 20
n_cells <- nx * ny

grid_df <- expand.grid(cell_x = 1:nx, cell_y = 1:ny)
grid_df$cell_id <- seq_len(n_cells)
s_coords <- as.matrix(grid_df[, c("cell_x", "cell_y")])

# Queen contiguity adjacency matrix (8-neighborhood)
adj <- matrix(0, nrow = n_cells, ncol = n_cells)
for (i in seq_len(n_cells)) {
  nbrs <- which(
    abs(grid_df$cell_x - grid_df$cell_x[i]) <= 1 &
    abs(grid_df$cell_y - grid_df$cell_y[i]) <= 1 &
    seq_len(n_cells) != i
  )
  adj[i, nbrs] <- 1
}

# Pre-drought (normal) climate and GPP (gC m^-2 day^-1)
temp_normal   <- 24 + 0.15 * grid_df$cell_x + 0.10 * grid_df$cell_y + rnorm(n_cells, 0, 0.4)
precip_normal <- 180 - 2.0 * grid_df$cell_x + 1.5 * grid_df$cell_y + rnorm(n_cells, 0, 5)
gpp_normal    <- 6.0 + 0.12 * temp_normal + 0.015 * precip_normal + rnorm(n_cells, 0, 0.25)

# Drought event concentrated in eastern sector (cell_x > 12)
drought_zone   <- (grid_df$cell_x > 12)
temp_drought   <- temp_normal + ifelse(drought_zone, 4.5, 0.8) + rnorm(n_cells, 0, 0.3)
precip_drought <- precip_normal - ifelse(drought_zone, 75, 10) + rnorm(n_cells, 0, 4)

# True GPP during drought: non-linear ecosystem collapse & higher volatility
gpp_drought <- 6.0 + 0.12 * temp_drought + 0.015 * precip_drought -
  ifelse(drought_zone, 2.8 + 0.15 * (grid_df$cell_x - 12), 0) +
  rnorm(n_cells, 0, ifelse(drought_zone, 0.85, 0.25))
```

------------------------------------------------------------------------

## Step 2: Physical Model Proxy (Trained on Normal Conditions)

We fit a baseline climate-response model on pre-drought
conditions—representing a physical model like JULES that assumes
stationary ecosystem responses—and wrap it as a model-agnostic
`pred_fun`.

``` r

normal_data <- data.frame(gpp = gpp_normal, temp = temp_normal, precip = precip_normal)
jules_proxy_fit <- lm(gpp ~ temp + precip, data = normal_data)

pred_fun_jules <- function(s_train, y_train, s_new) {
  idx_new <- apply(s_new, 1, function(pt) {
    which.min((s_coords[, 1] - pt[1])^2 + (s_coords[, 2] - pt[2])^2)
  })
  new_covs <- data.frame(temp = temp_drought[idx_new], precip = precip_drought[idx_new])
  as.numeric(predict(jules_proxy_fit, newdata = new_covs))
}
```

------------------------------------------------------------------------

## Step 3: Localized Conformal Prediction & Coverage Audit

We apply
[`scp_geostatistical()`](https://amjed-droid.github.io/spconform/reference/scp_geostatistical.md)
to calibrate 90% prediction intervals during the drought, then compare
empirical coverage and interval width between the stable zone and the
drought-affected zone.

``` r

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

coverage_report(out_geo, gpp_drought[test_idx])
#> ====================================================
#>   spconform Coverage & Efficiency Audit (CONTINUOUS)
#> ====================================================
#>   Target Nominal Level :  90.0%
#>   Empirical Coverage   :  95.6% (Gap = +5.63%)
#>   Mean Interval Width  : 8.5549
#>   Winkler Score (WIS)  : 8.9574 (Strictly Proper)
#>   Sample Size Evaluated: 160 locations
#> ====================================================

is_drought_test <- drought_zone[test_idx]
cov_stable   <- mean(gpp_drought[test_idx][!is_drought_test] >= out_geo$lower[!is_drought_test] &
                     gpp_drought[test_idx][!is_drought_test] <= out_geo$upper[!is_drought_test])
width_stable <- mean(out_geo$upper[!is_drought_test] - out_geo$lower[!is_drought_test])

cov_drought   <- mean(gpp_drought[test_idx][is_drought_test] >= out_geo$lower[is_drought_test] &
                      gpp_drought[test_idx][is_drought_test] <= out_geo$upper[is_drought_test])
width_drought <- mean(out_geo$upper[is_drought_test] - out_geo$lower[is_drought_test])

cat(sprintf("Stable Zone  -> Coverage: %.3f | Mean Width: %.3f\n", cov_stable, width_stable))
#> Stable Zone  -> Coverage: 1.000 | Mean Width: 8.079
cat(sprintf("Drought Zone -> Coverage: %.3f | Mean Width: %.3f\n", cov_drought, width_drought))
#> Drought Zone -> Coverage: 0.896 | Mean Width: 9.216
```

We can also run
[`scp_areal()`](https://amjed-droid.github.io/spconform/reference/scp_areal.md)
directly on the Queen contiguity graph across all 400 grid cells:

``` r

out_areal <- scp_areal(
  y         = gpp_drought,
  X         = cbind(temp_drought, precip_drought),
  adjacency = adj,
  alpha     = 0.10
)
coverage_report(out_areal, gpp_drought)
#> ====================================================
#>   spconform Coverage & Efficiency Audit (CONTINUOUS)
#> ====================================================
#>   Target Nominal Level :  90.0%
#>   Empirical Coverage   :  89.8% (Gap = -0.25%)
#>   Mean Interval Width  : 1.9710
#>   Winkler Score (WIS)  : 2.5097 (Strictly Proper)
#>   Sample Size Evaluated: 400 locations
#> ====================================================
```

------------------------------------------------------------------------

## Step 4: Spatial Diagnostics (`diagnose()`)

Finally,
[`diagnose()`](https://amjed-droid.github.io/spconform/reference/diagnose.md)
reveals the exact spatial footprint of model failure:

- **Spatial Autocorrelation (Moran’s $`I`$):** Detects strong residual
  clustering ($`I = +0.3175, p < 0.0001`$) driven by the unmodeled
  drought regime.
- **Conditional Spatial Strata:** Stable western strata (`Q1-1` through
  `Q3-2`) achieve `100%` coverage with narrower intervals (`7.58–8.74`),
  whereas drought-affected eastern strata (`Q4-1` through `Q4-4`) drop
  to `81.8%–90.0%` coverage while interval widths spike to `9.31–9.45`
  and Winkler Scores rise to `12.41`.

``` r

diag <- diagnose(out_geo, y_true = gpp_drought[test_idx], s_test = s_coords[test_idx, ])
```

![Four-panel spatial diagnostic audit of the gridded forest drought
model.](climate-ecosystem-uncertainty_files/figure-html/diagnostics-1.png)

Four-panel spatial diagnostic audit of the gridded forest drought model.

``` r

print(diag)
#> ======================================================================
#>   spconform Diagnostic Audit Report
#> ======================================================================
#> 
#> >> 1. Marginal Coverage Validity & Sharpness:
#>    - Target Nominal Level  :  90.0%
#>    - Empirical Coverage    :  95.6% (153 of 160 covered)
#>    - Interval Width        : Mean = 8.555 | Median = 8.380 | SD = 0.677
#>    - Winkler Score (WIS)   : Mean = 8.957 (Proper Interval Score)
#> 
#> >> 2. Spatial Autocorrelation Audit (Moran's I on Residuals):
#>    - Moran's I Statistic   : +0.3175 (Expected = -0.0063)
#>    - Standardized Z-Score  : +38.9867 (p-value = 0.0000)
#>    - Residual Pattern      : Warning (Significant spatial clustering detected, p < 0.05)
#> 
#> >> 3. Conditional Coverage across Spatial Quadrants:
#>    - Strata Q1-1   : Cov = 100.0% | Mean Width =  7.906 | WIS =  7.906 (n = 8)
#>    - Strata Q1-2   : Cov = 100.0% | Mean Width =  7.824 | WIS =  7.824 (n = 9)
#>    - Strata Q1-3   : Cov = 100.0% | Mean Width =  7.586 | WIS =  7.586 (n = 7)
#>    - Strata Q1-4   : Cov = 100.0% | Mean Width =  7.583 | WIS =  7.583 (n = 12)
#>    - Strata Q2-1   : Cov = 100.0% | Mean Width =  8.347 | WIS =  8.347 (n = 16)
#>    - Strata Q2-2   : Cov = 100.0% | Mean Width =  8.280 | WIS =  8.280 (n = 10)
#>    - Strata Q2-3   : Cov = 100.0% | Mean Width =  8.263 | WIS =  8.263 (n = 7)
#>    - Strata Q2-4   : Cov = 100.0% | Mean Width =  8.180 | WIS =  8.180 (n = 12)
#>    - Strata Q3-1   : Cov = 100.0% | Mean Width =  8.524 | WIS =  8.524 (n = 6)
#>    - Strata Q3-2   : Cov = 100.0% | Mean Width =  8.743 | WIS =  8.743 (n = 13)
#>    - Strata Q3-3   : Cov =  90.9% | Mean Width =  8.779 | WIS =  8.780 (n = 11)
#>    - Strata Q3-4   : Cov = 100.0% | Mean Width =  8.869 | WIS =  8.869 (n = 6)
#>    - Strata Q4-1   : Cov =  90.0% | Mean Width =  9.453 | WIS = 10.050 (n = 10)
#>    - Strata Q4-2   : Cov =  83.3% | Mean Width =  9.387 | WIS = 10.582 (n = 12)
#>    - Strata Q4-3   : Cov =  81.8% | Mean Width =  9.306 | WIS = 12.408 (n = 11)
#>    - Strata Q4-4   : Cov =  90.0% | Mean Width =  9.453 | WIS = 10.449 (n = 10)
#> 
#> >> 4. Domain Boundary Effect (Convex Hull):
#>    - Near Boundary (Edge) : Cov =  92.7% | Mean Width =  8.598 | WIS =  9.384 (n = 82)
#>    - Far Boundary (Core) : Cov =  98.7% | Mean Width =  8.509 | WIS =  8.509 (n = 78)
#> 
#> >> 5. Nonconformity Score Distribution Moments:
#>    * Mean = 4.2775 | Median = 4.1900 | SD = 0.3384 | Q90 = 4.5693 | Q95 = 4.9821
#> ======================================================================
plot(diag)
```

# spconform

[![CRAN
status](https://www.r-pkg.org/badges/version/spconform)](https://CRAN.R-project.org/package=spconform)
[![CRAN
DOI](https://img.shields.io/badge/DOI-10.32614%2FCRAN.package.spconform-blue.svg)](https://doi.org/10.32614/CRAN.package.spconform)
[![R-CMD-check](https://github.com/amjed-droid/spconform/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/amjed-droid/spconform/actions/workflows/R-CMD-check.yaml)
[![License: GPL
v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://cran.r-project.org/web/licenses/GPL-3)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21862024.svg)](https://doi.org/10.5281/zenodo.21862024)
[![CRAN RStudio mirror
downloads](https://cranlogs.r-pkg.org/badges/grand-total/spconform)](https://r-pkg.org/pkg/spconform)

**Conformal Prediction for Spatially and Spatio-Temporally Dependent
Data in R**

`spconform` provides distribution-free prediction intervals with
finite-sample coverage properties for spatial and spatio-temporal data.
It relaxes the exchangeability assumption of standard conformal
prediction by using spatial-distance and graph-neighbourhood kernel
weights, offering a unified framework for both **geostatistical
(point-referenced)** and **areal (lattice)** data structures.

`spconform` is listed in the [CRAN Task View: Analysis of Spatial
Data](https://cran.r-project.org/view=Spatial) under *Machine learning
of spatial data*.

------------------------------------------------------------------------

## Why spconform?

Standard conformal prediction assumes exchangeable data — an assumption
routinely violated in spatial settings where nearby observations are
more similar than distant ones. Existing R packages address either
purely **temporal** dependence (`conformalForecast`,
`AdaptiveConformal`) or standard **exchangeable** data
(`conformalInference`, `conformalClassification`, `cfcausal`), but none
provides a documented, unit-tested, unified solution for spatial data on
CRAN.

| Feature | `conformalInference` | `conformalForecast` | `scp` (GitHub) | `geoconformal` (Python) | **`spconform`** |
|:---|:--:|:--:|:--:|:--:|:--:|
| Language | R | R | R | Python | **R** |
| Geostatistical (point-ref.) | — | — | ✓ | ✓ | **✓** |
| Areal (lattice) | — | — | — | — | **✓** |
| Spatio-temporal | — | — (temp. only) | — | — | **✓ (opt.)** |
| Model-agnostic | ✓ | ✓ | ✓ | ✓ | **✓** |
| Unit-tested / CRAN | ✓ | ✓ | — | — | **✓** |

`spconform` is, to our knowledge, the first R package to offer conformal
prediction spanning both major spatial data structures with optional
spatio-temporal extension.

> **Status:** `spconform` is on CRAN and listed in the CRAN Task View:
> Analysis of Spatial Data. A permanent, citable snapshot is archived on
> Zenodo (DOI above).

------------------------------------------------------------------------

## Installation

``` r

# Install release version from CRAN:
install.packages("spconform")

# Or the development version from GitHub:
remotes::install_github("amjed-droid/spconform")
```

**Dependencies**: The package imports only base R packages (`stats`,
`graphics`, `grDevices`, `parallel`). Suggested packages (`sf`, `sp`,
`spdep`, `mgcv`, `knitr`, `rmarkdown`) enable spatial-object input, GAM
predictors, and the vignettes, and are not required for core package
functionality.

------------------------------------------------------------------------

## Quick start

### 1. Geostatistical data (point-referenced)

``` r

library(spconform)
library(sp)

data(meuse)
# In v0.2.0: Natively accepts sf, sp, data.frame (coords = c("x", "y")), or raw matrices
y <- log(meuse$zinc)

# Any user-supplied point predictor
pred_fun <- function(s_train, y_train, s_new) {
  fit <- lm(y_train ~ s_train[, 1] + s_train[, 2] +
            I(s_train[, 1]^2) + I(s_train[, 2]^2))
  cbind(1, s_new[, 1], s_new[, 2],
        s_new[, 1]^2, s_new[, 2]^2) %*% coef(fit)
}

# 90% locally weighted conformal intervals
set.seed(123)
idx <- sample(nrow(meuse), floor(0.7 * nrow(meuse)))
# Pass data.frame directly with coords (or pass sf/sp objects natively):
out <- scp_geostatistical(meuse[idx, ], y[idx], meuse[-idx, ], pred_fun,
                          coords = c("x", "y"), alpha = 0.1)

print(out)
#> <spconform> geostatistical conformal prediction
#> Target coverage: 90.0%
#> Number of prediction points: 47

coverage_report(out, y[-idx])
#> $coverage
#> [1] 0.957
#> $mean_width
#> [1] 2.21

# spconform objects support standard S3 methods:
predict(out, interval = "prediction")
#>   fit   lwr   upr
#> 1 5.30  2.85  7.45
#> 2 5.12  2.70  7.32

# Extract residuals
residuals(out, y_true = y[-idx], type = "abs")
```

### 2. Comprehensive Spatial Diagnostics

`spconform` includes a multi-panel diagnostic suite
([`diagnose()`](https://amjed-droid.github.io/spconform/reference/diagnose.md))
to evaluate marginal coverage, conditional coverage across spatial
strata, boundary effects, and the distribution of nonconformity scores:

``` r

# Generate a comprehensive 4-panel diagnostic plot
diag <- diagnose(out, y_true = y[-idx],
                 s_test = as.matrix(meuse[-idx, c("x", "y")]))
plot(diag) # S3 plot method for visual inspection

# View S3 printed summary including Moran's I
print(diag)
#> === spconform Diagnostic Report ===
#> 
#> Marginal coverage:
#>   Empirical: 0.9574 (nominal: 0.9)
#>   Mean width: 2.2105 
#>   n = 47 , covered = 45 
#> 
#> Conditional coverage by spatial bin:
#>   Q1-1: 1.0000 (n=7, width=3.529)
#>   Q1-2: 1.0000 (n=6, width=2.975)
#>   Q4-4: 0.8889 (n=9, width=1.930)
#> 
#> Boundary effect:
#>   Near boundary:    0.9583 (n=24)
#>   Far from boundary: 0.9565 (n=23)
```

### 3. Areal / lattice data

``` r

# Aggregate Meuse to a 6x6 grid (21 occupied cells)
xbreaks <- seq(min(meuse$x), max(meuse$x), length.out = 7)
ybreaks <- seq(min(meuse$y), max(meuse$y), length.out = 7)
meuse$cell_x  <- cut(meuse$x, xbreaks, include.lowest = TRUE, labels = FALSE)
meuse$cell_y  <- cut(meuse$y, ybreaks, include.lowest = TRUE, labels = FALSE)
meuse$cell_id <- (meuse$cell_y - 1) * 6 + meuse$cell_x

agg <- aggregate(log(zinc) ~ cell_id, data = meuse, FUN = mean)
names(agg) <- c("cell_id", "y")
cell_coords <- unique(meuse[, c("cell_id", "cell_x", "cell_y")])
agg <- merge(agg, cell_coords, by = "cell_id")
agg <- agg[order(agg$cell_id), ]

# In v0.2.0: Easily construct adjacency without manual loops:
# - Directly from sf polygons: scp_areal(y = "val", data = my_sf_polygons)
# - Using sp_adjacency(): adj <- sp_adjacency(my_sf_polygons, contiguity = "queen")
# - From spdep neighbor list: scp_areal(y, adjacency = nb)

# Example with an spdep neighbor list or spatial adjacency:
# (Here agg cells are connected by spatial graph):
adj <- matrix(0, nrow(agg), nrow(agg))
for (i in 1:nrow(agg)) {
  nbrs <- which(abs(agg$cell_x - agg$cell_x[i]) <= 1 & abs(agg$cell_y - agg$cell_y[i]) <= 1 & seq_len(nrow(agg)) != i)
  adj[i, nbrs] <- 1
}

# 80% neighbourhood-weighted conformal intervals
out_areal <- scp_areal(agg$y, adjacency = adj, alpha = 0.2, decay = 0.5)
coverage_report(out_areal, agg$y)
#> $coverage
#> [1] 0.81
#> $mean_width
#> [1] 1.79
```

### 4. Spatio-temporal data

``` r

library(mgcv)
library(bmstdr)

data("nysptime")
df <- nysptime[complete.cases(nysptime[, c("utmx", "utmy", "y8hrmax", "Day", "Month")]), ]
df$day_idx <- ifelse(df$Month == 7, df$Day, 31 + df$Day)

s <- as.matrix(df[, c("utmx", "utmy")])
t <- df$day_idx
s_3d <- cbind(s, t)
y <- df$y8hrmax

# Spatio-temporal GAM predictor
pred_fun_st <- function(s_train, y_train, s_new) {
  train_df <- data.frame(x = s_train[, 1], y = s_train[, 2],
                         day = s_train[, 3], z = y_train)
  fit <- gam(z ~ te(x, y, day, k = c(8, 8, 4)), data = train_df)
  new_df <- data.frame(x = s_new[, 1], y = s_new[, 2], day = s_new[, 3])
  as.numeric(predict(fit, newdata = new_df))
}

set.seed(123)
n <- nrow(s_3d)
train_idx <- sample(n, floor(0.7 * n))
out_st <- scp_geostatistical(
  s_train = s_3d[train_idx, ],
  y_train = y[train_idx],
  s0 = s_3d[-train_idx, ],
  pred_fun = pred_fun_st,
  t_train = t[train_idx],
  t0 = t[-train_idx],
  temporal_bandwidth = 5,
  alpha = 0.1,
  split = 0.5
)

coverage_report(out_st, y[-train_idx])
#> $coverage
#> [1] 0.909
#> $mean_width
#> [1] 41.7
```

### 5. From an `sf` object to diagnostics

``` r

library(sf)

# Any sf point layer works directly; here the Meuse data as sf
meuse_sf <- st_as_sf(meuse, coords = c("x", "y"))
meuse_sf$y <- log(meuse$zinc)

set.seed(123)
idx <- sample(nrow(meuse_sf), floor(0.7 * nrow(meuse_sf)))

out_sf <- scp_geostatistical(meuse_sf[idx, ], meuse_sf$y[idx],
                             meuse_sf[-idx, ], pred_fun, alpha = 0.1)

coverage_report(out_sf, meuse_sf$y[-idx])
diag_sf <- diagnose(out_sf, y_true = meuse_sf$y[-idx],
                    s_test = st_coordinates(meuse_sf[-idx, ]),
                    plot = FALSE)
print(diag_sf)
```

Watching the Winkler score and conditional coverage across strata over
time is also a practical regime-shift screen: a sustained rise in
Winkler score with falling coverage in one region signals that the
underlying process has moved away from the calibration regime, even when
marginal coverage still looks acceptable. Treat it as a descriptive
screen, not a formal change-point test.

## Quality Assurance

`spconform` has been rigorously tested across all major platforms to
ensure CRAN readiness:

| Platform        | R Version | Status  |
|-----------------|-----------|---------|
| Linux (Ubuntu)  | R-devel   | ✅ Pass |
| macOS (Sequoia) | R-devel   | ✅ Pass |
| Windows         | R-devel   | ✅ Pass |

The package passes `R CMD check --as-cran` with **0 errors, 0 warnings,
and 0 notes** on all tested platforms. Continuous integration is
monitored via GitHub Actions.

------------------------------------------------------------------------

## Key features

- **Model-agnostic**: Works with any user-supplied point predictor
  (kriging, GAM, random forest, linear model, …).
- **Finite-sample coverage**: Maintains coverage close to nominal level
  regardless of predictor misspecification (under local
  exchangeability).
- **Lightweight**: Imports only base R packages; no heavy
  spatial-modelling dependencies.
- **Idiomatic R Design**: Seamless integration with the R ecosystem via
  full support for standard S3 generics (`predict`, `residuals`, `plot`,
  `print`, `summary`, `as.data.frame`).
- **Advanced Diagnostics**: Built-in 4-panel visual diagnostics
  including evaluation of conditional coverage across spatial strata and
  Moran’s $`I`$ test for residual spatial autocorrelation.

------------------------------------------------------------------------

## Citation

If you use `spconform` in your research, please cite the official CRAN
package:

> Jabbar, A. S. (2026). *spconform: Conformal Prediction for Spatially
> and Spatio-Temporally Dependent Data*. Comprehensive R Archive Network
> (CRAN). <https://doi.org/10.32614/CRAN.package.spconform>

A permanent software release snapshot is also archived on Zenodo (DOI:
[10.5281/zenodo.25884141](https://doi.org/10.5281/zenodo.25884141)).

``` r

citation("spconform")
```

------------------------------------------------------------------------

## Reproducibility & Empirical Case Studies

All methodology, simulations, empirical benchmarks, and publication
figures are fully reproducible via self-contained scripts in
[`inst/scripts/`](https://amjed-droid.github.io/spconform/inst/scripts/):

| Script | Domain / Application | Description |
|:---|:---|:---|
| [`code.R`](https://amjed-droid.github.io/spconform/inst/scripts/code.R) | **Master Replication** | Reproduces all core simulation studies, real-world benchmarks (Meuse, NY Ozone, Remote Sensing, NC SIDS), numerical tables, and publication figures. |
| [`nc_sids_areal_study.R`](https://amjed-droid.github.io/spconform/inst/scripts/nc_sids_areal_study.R) | Areal / Lattice | North Carolina sudden infant death syndrome (SIDS) epidemiology study on 100 counties with Queen contiguity network graph weighting. |
| [`drone_sensing_study.R`](https://amjed-droid.github.io/spconform/inst/scripts/drone_sensing_study.R) | Geostatistical / UAV | High-resolution UAV multispectral imagery and micro-spatial uncertainty quantification. |
| [`satellite_sensing_study.R`](https://amjed-droid.github.io/spconform/inst/scripts/satellite_sensing_study.R) | Geostatistical / Earth Observation | Satellite-derived surface reflectance and environmental monitoring. |
| [`baghdad_temperature_conformal_prediction.R`](https://amjed-droid.github.io/spconform/inst/scripts/baghdad_temperature_conformal_prediction.R) | Spatio-Temporal | Daily maximum temperature monitoring across 16 urban meteorological stations in Baghdad. |
| [`Comparison.R`](https://amjed-droid.github.io/spconform/inst/scripts/Comparison.R) | Comparative Modeling | Benchmark comparing linear regression, Generalized Additive Models (GAM), and Random Forest base predictors under conformal coverage. |
| [`eval_areal_heldout.R`](https://amjed-droid.github.io/spconform/inst/scripts/eval_areal_heldout.R) | Areal Evaluation | Out-of-sample held-out validation protocol for lattice networks. |

------------------------------------------------------------------------

## Getting help

- **Bug reports & feature requests**: [GitHub
  Issues](https://github.com/amjed-droid/spconform/issues)
- **Documentation & Walkthroughs**:
  [`?scp_geostatistical`](https://amjed-droid.github.io/spconform/reference/scp_geostatistical.md),
  [`?scp_areal`](https://amjed-droid.github.io/spconform/reference/scp_areal.md),
  [`?diagnose`](https://amjed-droid.github.io/spconform/reference/diagnose.md),
  [`vignette("spconform-intro", package = "spconform")`](https://amjed-droid.github.io/spconform/articles/spconform-intro.md)
- **Questions & Discussions**: [GitHub
  Issues](https://github.com/amjed-droid/spconform/issues)
- **Author Contact**: Ahmed Sattar Jabbar (<ahmed.state.me@gmail.com>)
- **Reproducible scripts**: See
  [`inst/scripts/code.R`](https://amjed-droid.github.io/spconform/inst/scripts/code.R)
  in the package source for the master replication workflow.

------------------------------------------------------------------------

## License

This package is free software; you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the
Free Software Foundation; either version 3 of the License, or (at your
option) any later version.

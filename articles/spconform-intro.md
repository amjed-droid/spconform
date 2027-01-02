# Introduction to spconform: Spatial and Spatio-Temporal Conformal Prediction

``` r

library(spconform)
```

## Overview

`spconform` provides distribution-free, locally calibrated prediction
intervals for spatial and spatio-temporally dependent data by relaxing
the standard exchangeability assumption. Under spatial dependence the
default local weighting targets approximate local coverage; an exact
weighted-exchangeability form is available for split calibration via
`weighting = "exact"` (Tibshirani et al., 2019). It provides two
foundational procedures:

- [`scp_geostatistical()`](https://amjed-droid.github.io/spconform/reference/scp_geostatistical.md)
  for point-referenced (geostatistical) data, implementing locally
  weighted split conformal prediction with spatial (and spatio-temporal)
  distance kernels.
- [`scp_areal()`](https://amjed-droid.github.io/spconform/reference/scp_areal.md)
  for areal (lattice) data, implementing neighbourhood-weighted
  leave-one-out conformal prediction based on graph adjacency
  structures.
- [`diagnose()`](https://amjed-droid.github.io/spconform/reference/diagnose.md)
  for comprehensive multi-panel diagnostics: assessing marginal
  validity, Winkler Interval Score (WIS) sharpness, conditional coverage
  across spatial strata, boundary effects, and Moran’s $`I`$ spatial
  residual autocorrelation.

Both procedures are **model-agnostic**: you can supply any point
predictor (e.g., Random Forest, Kriging, GAM, Splines, or Neural
Networks), and `spconform` constructs locally calibrated prediction
intervals even when the point predictor is misspecified; calibration
quality still depends on how well local weighting approximates the
dependence structure, so empirical coverage should be audited with
[`diagnose()`](https://amjed-droid.github.io/spconform/reference/diagnose.md).

------------------------------------------------------------------------

## 1. Geostatistical (Point-Referenced) Prediction

We illustrate the workflow on the `meuse` river dataset (Pebesma and
Bivand 2005), a classic environmental spatial benchmark.

``` r

library(sp)
data(meuse)

coords <- as.matrix(meuse[, c("x", "y")])
coords_scaled <- scale(coords)
y <- log(meuse$zinc)
```

### Visualizing the Spatial Layout

``` r

plot(meuse$x, meuse$y, col = rgb(0.2, 0.4, 0.8, 0.6), pch = 19,
     xlab = "Easting (m)", ylab = "Northing (m)",
     main = "Meuse River Topsoil Sampling Locations (n = 155)")
```

![](spconform-intro_files/figure-html/fig-layout-1.png)

### Defining a Model-Agnostic Predictor

[`scp_geostatistical()`](https://amjed-droid.github.io/spconform/reference/scp_geostatistical.md)
accepts any prediction function with signature
`function(s_train, y_train, s_new)`:

``` r

pred_fun <- function(s_train, y_train, s_new) {
  df_tr <- data.frame(y = y_train, x1 = s_train[, 1], x2 = s_train[, 2])
  df_new <- data.frame(x1 = s_new[, 1], x2 = s_new[, 2])
  fit <- lm(y ~ x1 + x2 + I(x1^2) + I(x2^2) + I(x1 * x2), data = df_tr)
  as.numeric(predict(fit, newdata = df_new))
}
```

### Fitting Locally Weighted Conformal Prediction Intervals

We split the observations into 70% training and 30% independent testing,
generating 90% prediction intervals ($`\alpha = 0.10`$):

``` r

set.seed(42)
n <- nrow(coords_scaled)
train_idx <- sample(n, floor(0.70 * n))
test_idx  <- setdiff(seq_len(n), train_idx)

s_train <- coords_scaled[train_idx, ]; y_train <- y[train_idx]
s_test  <- coords_scaled[test_idx, ];  y_test  <- y[test_idx]

out <- scp_geostatistical(
  s_train = s_train,
  y_train = y_train,
  s0 = s_test,
  pred_fun = pred_fun,
  alpha = 0.10,
  split = 0.50,
  seed = 123
)

print(out)
#> <spconform_prediction> geostatistical conformal predictions
#> Target coverage: 90.0% (alpha = 0.10)
#> Number of prediction points: 47
#>    pred lower upper width
#> 1 6.141 5.440 6.841 1.402
#> 2 5.559 4.804 6.314 1.510
#> 3 5.762 4.973 6.550 1.577
#> 4 6.614 5.826 7.402 1.577
#> 5 6.378 5.461 7.296 1.834
#> 6 5.818 4.900 6.735 1.834
#> ... (41 more)
summary(out)
#> spconform summary
#> ------------------
#> Type:               geostatistical 
#> Target coverage:    90.0% 
#> Intervals:          47 (47 with finite width)
#> Mean interval width: 2.0079 
#> Median interval width: 2.1986

# Standard S3 methods for seamless integration with R workflows:
head(predict(out, interval = "prediction"))
#>           fit      lwr      upr
#> [1,] 6.140641 5.439800 6.841483
#> [2,] 5.559277 4.804208 6.314346
#> [3,] 5.761763 4.973349 6.550176
#> [4,] 6.613941 5.825527 7.402354
#> [5,] 6.378492 5.461288 7.295695
#> [6,] 5.817680 4.900477 6.734883
head(residuals(out, y_true = y_test, type = "abs"))
#> [1] 0.29420248 0.31752988 0.23630978 0.20706075 0.22137896 0.02005065
head(as.data.frame(out))
#>            x         y     pred    lower    upper    width
#> 7  1.5554130 1.6559960 6.140641 5.439800 6.841483 1.401683
#> 11 1.5902637 1.4126166 5.559277 4.804208 6.314346 1.510139
#> 12 1.3771384 1.3324446 5.761763 4.973349 6.550176 1.576827
#> 17 1.0165678 1.4021179 6.613941 5.825527 7.402354 1.576827
#> 19 0.8315911 1.1568296 6.378492 5.461288 7.295695 1.834407
#> 23 0.9374835 0.9821691 5.817680 4.900477 6.734883 1.834407
```

``` r

plot(out, y_true = y_test)
```

![](spconform-intro_files/figure-html/fig-intervals-1.png)

------------------------------------------------------------------------

## 2. Comprehensive Diagnostic Suite (`diagnose()`)

`spconform` includes an advanced spatial diagnostic tool that
evaluates: 1. **Marginal Coverage** and the strictly proper **Winkler
Interval Score (WIS)**. 2. **Spatial Residual Autocorrelation (Moran’s
$`I`$)** to check for evidence of unmodelled spatial error clustering
(non-rejection is not proof of absence). 3. **Conditional Coverage
across Spatial Strata Quadrants**. 4. **Boundary Proximity Effects** via
2D convex hull geometric analysis.

``` r

# Generate structured diagnostic object
diag_res <- diagnose(out, y_true = y_test, s_test = s_test, plot = FALSE)
#> Warning: Strata with fewer than 5 evaluated points (Q1-2, Q2-1, Q2-2, Q3-2,
#> Q3-4, Q4-3); their coverage is unstable.

# S3 print method displays text summary including Moran's I
print(diag_res)
#> ======================================================================
#>   spconform Diagnostic Audit Report
#> ======================================================================
#> 
#> >> 1. Marginal Coverage Validity & Sharpness:
#>    - Target Nominal Level  :  90.0%
#>    - Empirical Coverage    :  97.9% (46 of 47 evaluated covered)
#>    - Interval Width        : Mean = 2.008 | Median = 2.199 | SD = 0.252
#>    - Winkler Score (WIS)   : Mean = 2.015 (proper interval score)
#> 
#> >> 2. Spatial Autocorrelation Audit (Moran's I on Residuals):
#>    - Moran's I Statistic   : +0.0578 (Expected = -0.0217)
#>    - Standardized Z-Score  : +2.7632 (p-value = 0.0057)
#>    - Residual Pattern      : Warning (significant spatial clustering, p < 0.05)
#> 
#> >> 3. Conditional Coverage across Spatial Quadrants:
#>    - Strata Q1-1   : Cov =  87.5% | Mean Width =  1.880 | WIS =  1.920 (n = 8)
#>    - Strata Q1-2   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 4, small stratum)
#>    - Strata Q2-1   : Cov = 100.0% | Mean Width =  1.956 | WIS =  1.956 (n = 3, small stratum)
#>    - Strata Q2-2   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 3, small stratum)
#>    - Strata Q2-3   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 5)
#>    - Strata Q3-2   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 3, small stratum)
#>    - Strata Q3-3   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 10)
#>    - Strata Q3-4   : Cov = 100.0% | Mean Width =  2.199 | WIS =  2.199 (n = 1, small stratum)
#>    - Strata Q4-3   : Cov = 100.0% | Mean Width =  1.706 | WIS =  1.706 (n = 2, small stratum)
#>    - Strata Q4-4   : Cov = 100.0% | Mean Width =  1.611 | WIS =  1.611 (n = 8)
#>    - Homogeneity p-value   : 0.7872
#>    Note: p-value assumes independent evaluation points; spatial dependence and the shared calibration set make it optimistic (anti-conservative). Treat it as descriptive, not confirmatory.
#> 
#> >> 4. Domain Boundary Effect (Convex Hull):
#>    - Near Boundary (Edge): Cov =  97.5% | Mean Width =  1.984 | WIS =  1.992 (n = 40)
#>    - Far Boundary (Core) : Cov = 100.0% | Mean Width =  2.147 | WIS =  2.147 (n = 7)
#>    - Fisher exact p-value  : 1
#>    Note: p-value assumes independent evaluation points; spatial dependence and the shared calibration set make it optimistic (anti-conservative). Treat it as descriptive, not confirmatory.
#> 
#> >> 5. Nonconformity Scores |y - pred| at Evaluation Points:
#>    * Mean = 0.3844 | Median = 0.3737 | SD = 0.2504 | Q90 = 0.7142 | Q95 = 0.8584
#>    * Interval half-widths (separate quantity): Mean = 1.0039 | Median = 1.0993
#> ======================================================================

# S3 plot method produces multi-panel spatial diagnostic layout
plot(diag_res)
```

![](spconform-intro_files/figure-html/fig-diagnostics-1.png)

------------------------------------------------------------------------

## 3. Areal (Lattice) Conformal Prediction

[`scp_areal()`](https://amjed-droid.github.io/spconform/reference/scp_areal.md)
constructs distribution-free prediction intervals for areal units
(polygons, counties, grid cells) linked by graph adjacency matrices:

``` r

# Aggregate Meuse observations onto a 6x6 spatial grid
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

# Construct Rook/Queen graph adjacency matrix
n_cells <- nrow(agg)
adj <- matrix(0, n_cells, n_cells)
for (i in 1:n_cells) {
  for (j in 1:n_cells) {
    if (i != j) {
      dx <- abs(agg$cell_x[i] - agg$cell_x[j])
      dy <- abs(agg$cell_y[i] - agg$cell_y[j])
      if (dx <= 1 && dy <= 1) adj[i, j] <- 1
    }
  }
}

# Run 80% Areal Conformal Prediction
out_areal <- scp_areal(y = agg$y, adjacency = adj, alpha = 0.20, decay = 1.0)
print(out_areal)
#> <spconform> areal conformal prediction
#> Target coverage: 80.0%
#> Number of prediction points: 21
#>    pred lower upper
#> 1 5.966 5.148 6.785
#> 2 5.749 4.779 6.718
#> 3 5.981 5.145 6.817
#> 4 5.502 4.968 6.036
#> 5 6.495 4.434 8.557
#> 6 5.934 5.116 6.752
#> ... (15 more)
# Descriptive only: evaluated on the same units used for calibration,
# so this is not an out-of-sample coverage estimate.
coverage_report(out_areal, agg$y)
#> ====================================================
#>   spconform Coverage & Efficiency Audit (CONTINUOUS)
#> ====================================================
#>   Target Nominal Level :  80.0%
#>   Empirical Coverage   :  71.4% (Gap = -8.57%)
#>   Mean Interval Width  : 1.9462
#>   Winkler Score (WIS)  : 2.9493 (proper interval score)
#>   Sample Size Evaluated: 21 of 21 locations (0 excluded as missing/non-finite)
#>   Coverage Test (binomial vs nominal): p = 0.4094, 95% CI [0.478, 0.887]
#>   Note: p-value assumes independent evaluation points; spatial dependence and the shared calibration set make it optimistic (anti-conservative). Treat it as descriptive, not confirmatory.
#> ====================================================
```

``` r

plot(out_areal, y_true = agg$y)
```

![](spconform-intro_files/figure-html/fig-areal-intervals-1.png)

------------------------------------------------------------------------

## 4. Decoupled Fit & Predict Workflow (`scp_fit()`)

Starting in `spconform` 0.2.0, `pred_fun` is optional (`pred_fun = NULL`
uses the built-in `"trend"` predictor via
[`sp_predictor()`](https://amjed-droid.github.io/spconform/reference/sp_predictor.md)),
and model fitting can be decoupled from prediction using
[`scp_fit()`](https://amjed-droid.github.io/spconform/reference/scp_fit.md)
and [`predict()`](https://rdrr.io/r/stats/predict.html):

``` r

# Fit and calibrate once (returns an 'spconform_fit' object)
fit <- scp_fit(s_train, y_train)

# Query intervals at any alpha without refitting
pred_90 <- predict(fit, newdata = s_test, alpha = 0.10)
coverage_report(pred_90, y_test)
```

For areal data with `sf` polygons or `spdep` objects (`nb` / `listw`),
[`sp_adjacency()`](https://amjed-droid.github.io/spconform/reference/sp_adjacency.md)
constructs the binary contiguity matrix in one line without manual
loops.

------------------------------------------------------------------------

## 5. Small Samples, Mixed Units, and Bandwidth Choice (0.2.1)

For small samples or short sliding windows, CV+ calibration uses every
observation for both fitting and calibration, avoiding the instability
of a tiny split calibration set:

``` r

fit_cv <- scp_fit(s_train, y_train, calibration = "cv+",
                  nfolds = 5, seed = 1)
fit_jk <- scp_fit(s_train, y_train, calibration = "jackknife+",
                  seed = 1)
```

If coordinates mix units or scales (kilometres horizontally and metres
vertically, or space with elevation/time), standardise them using
training statistics only, optionally reweighting dimensions:

``` r

fit_scaled <- scp_fit(s_train, y_train, scale_coords = TRUE,
                      coord_weights = c(1, 1), seed = 1)
```

Coverage is sensitive to the kernel bandwidth under spatial
heteroskedasticity. Select it by spatial-block validation:

``` r

select_bandwidth(s_train, y_train, alpha = 0.10, seed = 1)
```

[`coverage_report()`](https://amjed-droid.github.io/spconform/reference/coverage_report.md)
also returns a binomial p-value and confidence interval for empirical
coverage versus the nominal level;
[`boundary_diagnostics()`](https://amjed-droid.github.io/spconform/reference/boundary_diagnostics.md)
and
[`strata_diagnostics()`](https://amjed-droid.github.io/spconform/reference/strata_diagnostics.md)
return p-values for boundary degradation and coverage homogeneity across
strata. Treat these p-values as screening devices: spatial dependence
among evaluation points makes independence-based tests optimistic.

## 6. Implementation Notes

`spconform` is written in base R and uses only functions from the base
packages `stats`, `graphics`, `grDevices`, and `parallel`, so it
requires no compiler or external libraries. Suggested packages (`sp`,
`sf`, `spdep`, `mgcv`, `knitr`, `rmarkdown`) are used for spatial object
ingestion, GAM predictors, and building vignettes.

------------------------------------------------------------------------

## References

- Mao, H., Martin, R., and Reich, B. J. (2024). Valid Model-Free Spatial
  Prediction. *Journal of the American Statistical Association*,
  119(546), 904–914.
- Pebesma, E. J., and Bivand, R. S. (2005). Classes and Methods for
  Spatial Data in R. *R News*, 5(2), 9–13.
- Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval
  Estimation. *Journal of the American Statistical Association*,
  67(337), 187–191.
- Vovk, V., Gammerman, A., and Shafer, G. (2005). *Algorithmic Learning
  in a Random World*. Springer.
- Barber, R. F., Candes, E. J., Ramdas, A., and Tibshirani, R. J.
  (2021). Predictive Inference with the Jackknife+. *Annals of
  Statistics*, 49(1), 486-507.
- Tibshirani, R. J., Barber, R. F., Candes, E. J., and Ramdas, A.
  (2019). Conformal Prediction Under Covariate Shift. *Advances in
  Neural Information Processing Systems*, 32.

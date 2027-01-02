# Domain Boundary Proximity Diagnostics for Conformal Prediction

Evaluates whether prediction intervals degrade near the convex-hull
boundary of the spatial prediction domain versus interior locations.

## Usage

``` r
boundary_diagnostics(object, y_true, s_test, threshold = NULL)
```

## Arguments

- object:

  An object of class `"spconform"`.

- y_true:

  Numeric vector of true observed responses, same length as
  `object$pred`.

- s_test:

  Numeric matrix of spatial coordinates (\\m \times 2\\); the first two
  columns are used.

- threshold:

  Optional non-negative distance defining "near" the boundary. Default
  `NULL` uses 10% of the convex-hull diameter, so "near" means within
  that distance of a hull edge, not merely in the closer half of the
  points.

## Value

An S3 object of class `"spconform_boundary"` comparing empirical
coverage, interval width, and Winkler scores across edge and interior
subdomains, including `dist_to_boundary`, `threshold`, `hull_diameter`,
`n_total` and `n_missing`.

## Details

Distance to the boundary is the distance to the nearest convex-hull
*edge* (line segment), not to the nearest hull vertex. Coverage, width
and Winkler use complete cases only (finite `y_true` and bounds) with
one shared denominator per group; excluded rows are counted in
`n_missing`. The Fisher p-value assumes independent evaluation points
and is anti-conservative under spatial dependence.

## References

Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval
Estimation. *Journal of the American Statistical Association*, 67(337),
187–191.

## Examples

``` r
set.seed(42)
n <- 50
s <- matrix(runif(n * 2), n, 2)
y <- sin(3 * s[, 1]) + rnorm(n, sd = 0.2)
pfun <- function(s_tr, y_tr, s_new) rep(mean(y_tr), nrow(s_new))
fit <- scp_geostatistical(s[1:35, ], y[1:35], s[36:50, ], pfun, alpha = 0.1)
b_res <- boundary_diagnostics(fit, y[36:50], s[36:50, ])
print(b_res)
#> Domain Boundary Proximity Audit (Convex Hull)
#> --------------------------------------------
#> Near-boundary threshold: 0.1193 (distance to nearest hull edge)
#> Near Boundary (Edge) : n = 11 | Cov = 100.0% | Mean Width =  1.330 | WIS =  1.330
#> Far Boundary (Core)  : n = 4 | Cov = 100.0% | Mean Width =  1.142 | WIS =  1.142
#> Boundary vs interior coverage (Fisher exact): p = 1, odds ratio = 0.000
#> Note: p-value assumes independent evaluation points; spatial dependence and the shared calibration set make it optimistic (anti-conservative). Treat it as descriptive, not confirmatory.
```

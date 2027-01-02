# Empirical Coverage and Average Interval Width for an spconform Object

Evaluates empirical coverage, average prediction interval width, and the
Winkler interval score (a proper interval score) for a continuous
`"spconform"` object on held-out evaluation points.

## Usage

``` r
coverage_report(object, y_true, na.rm = TRUE)
```

## Arguments

- object:

  An object of class `"spconform"` with numeric `pred`, `lower` and
  `upper` of equal length. Classification, count and multivariate
  conformal objects are not supported: this package has no constructors
  for them, and passing such an object is an error rather than a
  silently different audit.

- y_true:

  Numeric vector of true observed values at the prediction locations,
  same length/order as `object$pred`. Evaluate on held-out points, not
  on data used to fit or calibrate the intervals.

- na.rm:

  Logical; if `TRUE` (default), rows with missing or non-finite
  `y_true`/bounds are excluded from every metric (one shared
  complete-case denominator) and counted in `n_missing`. If `FALSE` and
  any such row exists, the metrics are `NA`.

## Value

An object of class `"spconform_coverage_report"` with:

- coverage:

  Proportion of evaluated observations in `[lower, upper]`.

- coverage_p_value:

  Binomial p-value against the nominal level. Assumes independent
  evaluation points; spatial dependence makes it optimistic
  (anti-conservative).

- coverage_conf_int:

  95% binomial confidence interval for coverage.

- mean_width:

  Average interval width over the same evaluated rows.

- winkler_score:

  Mean Winkler interval score over the same rows.

- n:

  Number of evaluated (complete-case) rows.

- n_total:

  Total rows supplied.

- n_missing:

  Rows excluded as missing/non-finite.

## References

Winkler, R. L. (1972). A Decision-Theoretic Approach to Interval
Estimation. *Journal of the American Statistical Association*, 67(337),
187–191.

## Examples

``` r
set.seed(1)
s <- cbind(runif(80), runif(80))
y <- sin(3 * s[, 1]) + rnorm(80, sd = 0.2)
out <- scp_geostatistical(s[1:60, ], y[1:60], s[61:80, ],
                          alpha = 0.1, seed = 1)
coverage_report(out, y[61:80])
#> ====================================================
#>   spconform Coverage & Efficiency Audit (CONTINUOUS)
#> ====================================================
#>   Target Nominal Level :  90.0%
#>   Empirical Coverage   :  75.0% (Gap = -15.00%)
#>   Mean Interval Width  : 0.6988
#>   Winkler Score (WIS)  : 1.3378 (proper interval score)
#>   Sample Size Evaluated: 20 of 20 locations (0 excluded as missing/non-finite)
#>   Coverage Test (binomial vs nominal): p = 0.04317, 95% CI [0.509, 0.913]
#>   Note: p-value assumes independent evaluation points; spatial dependence and the shared calibration set make it optimistic (anti-conservative). Treat it as descriptive, not confirmatory.
#> ====================================================
```

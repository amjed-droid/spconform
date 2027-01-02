# Weighted Conformal Quantile

Computes the weighted conformal quantile of calibration nonconformity
scores. This is the single implementation used by both the
geostatistical and areal paths.

## Usage

``` r
conformal_quantile(
  scores,
  weights,
  alpha = 0.1,
  weighting = c("local", "exact"),
  test_weight = 1
)
```

## Arguments

- scores:

  Numeric vector of calibration nonconformity scores.

- weights:

  Non-negative numeric vector of calibration weights, same length as
  `scores`.

- alpha:

  Miscoverage level in (0, 1).

- weighting:

  Either `"local"` (default) or `"exact"`. `"local"` normalises the
  calibration weights and applies the finite-sample level correction
  \\(1-\alpha)(n+1)/n\\, where \\n\\ is the number of scores actually
  supplied (so a `k_neighbors` subset is corrected with \\k\\, not the
  full calibration size). This is the practical local-calibration form.
  `"exact"` implements the weighted-exchangeability form of Tibshirani
  et al. (2019): the test point contributes mass `test_weight` at
  \\+\infty\\, so the result is `Inf` when the calibration weights carry
  too little mass relative to the test point.

- test_weight:

  Non-negative weight of the test point, used only when
  `weighting = "exact"`. For kernel localisation weights this is the
  kernel evaluated at zero distance, i.e. 1.

## Value

A single numeric value: the conformal quantile of `scores`, possibly
`Inf` in exact mode. In local mode, if \\(1-\alpha)(n+1)/n \> 1\\ (the
requested coverage is not attainable with \\n\\ calibration scores) the
largest score is returned with a warning rather than silently. If all
weights are zero in local mode, uniform weights are used with a warning:
that is global, not local, calibration.

## References

Tibshirani, R. J., Barber, R. F., Candes, E. J., and Ramdas, A. (2019).
Conformal Prediction Under Covariate Shift. *Advances in Neural
Information Processing Systems* 32.

## Examples

``` r
conformal_quantile(1:10, rep(1, 10), alpha = 0.1)
#> [1] 10
conformal_quantile(1:10, rep(1e-9, 10), alpha = 0.1,
                   weighting = "exact")
#> [1] Inf
```

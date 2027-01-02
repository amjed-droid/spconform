# Predict Method for Fitted Spatial Conformal Models

Evaluates point predictions and locally weighted conformal prediction
intervals at new spatial query locations using a fitted
`"spconform_fit"` object.

## Usage

``` r
# S3 method for class 'spconform_fit'
predict(
  object,
  newdata,
  alpha = NULL,
  coords = NULL,
  k_neighbors = NULL,
  t_new = NULL,
  parallel = FALSE,
  n_cores = NULL,
  batch_size = 2000,
  weighting = NULL,
  interval = c("prediction", "none"),
  ...
)
```

## Arguments

- object:

  An object of class `"spconform_fit"`.

- newdata:

  Spatial coordinates at which predictions and intervals are desired: a
  numeric matrix, `data.frame`, `sf` point object, or `sp` object, with
  the same number of coordinate columns as the training data and only
  finite values.

- alpha:

  Optional numeric miscoverage level in (0, 1). If `NULL` (default),
  inherits the miscoverage level from `object$alpha`. Ignored when
  `interval = "none"`.

- coords:

  Optional character vector of length 2 giving coordinate column names
  when `newdata` is a `data.frame`.

- k_neighbors:

  Optional positive integer; number of nearest calibration neighbours to
  retain. If `NULL`, uses `object$k_neighbors`.

- t_new:

  Optional finite numeric vector of temporal indices at `newdata`, one
  per row. Warned about and ignored if the fit has no temporal
  calibration times; conversely, omitting it for a temporal fit drops
  the temporal weights (with a warning).

- parallel:

  Logical; if `TRUE`, parallelises interval evaluation across CPU cores.
  Only used for split calibration with at least 50 query points;
  otherwise it is ignored with a warning. Worker failures fall back to
  sequential evaluation with a warning.

- n_cores:

  Optional positive integer number of CPU cores to use when
  `parallel = TRUE`. Defaults to `max(1, parallel::detectCores() - 1)`.
  Validated whenever supplied, even if parallel evaluation is not used.

- batch_size:

  Positive integer chunk size for vectorised distance calculations
  (default 2000). Controls peak memory on large grids.

- weighting:

  Either `"local"` (default) or `"exact"`; see
  [`conformal_quantile`](https://amjed-droid.github.io/spconform/reference/conformal_quantile.md).
  If `NULL`, inherits the weighting stored in the fitted object.
  `"exact"` is only defined for split calibration: with
  `"cv+"`/`"jackknife+"` it is downgraded to `"local"` with a warning,
  never applied to fold residuals.

- interval:

  Character string specifying output format: `"prediction"` (default;
  returns an `"spconform_prediction"` object) or `"none"` (returns a
  numeric vector of point predictions only).

- ...:

  Further arguments (currently unused).

## Value

If `interval = "prediction"`, an object of class
`c("spconform_prediction", "spconform", "list")` containing `pred`,
`lower`, `upper`, `width`, `alpha`, `weighting` (after any downgrade),
`calibration`, `s0`, and `fit`. If `interval = "none"`, a numeric vector
of point predictions.

## Details

Localisation is heuristic: distance-weighted calibration, optional
`k_neighbors` truncation, and the locally weighted CV+/jackknife+
endpoints do not inherit the exact finite-sample coverage guarantees of
unweighted split conformal or of Barber et al. (2021) CV+. They target
approximately correct local coverage under spatial dependence. The
`"exact"` weighting is exact only under the weighted-exchangeability
assumption of Tibshirani et al. (2019), which spatial kernel weights do
not generally satisfy.

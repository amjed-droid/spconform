# Predict Method for Fitted Spatial Conformal Models

Evaluates point predictions and distribution-free locally weighted
conformal prediction intervals at new spatial query locations using a
fitted `"spconform_fit"` object.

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
  interval = c("prediction", "none"),
  ...
)
```

## Arguments

- object:

  An object of class `"spconform_fit"`.

- newdata:

  Spatial coordinates at which predictions and intervals are desired: an
  \\m \times 2\\ numeric matrix, `data.frame`, `sf` point object, or
  `sp` object.

- alpha:

  Optional numeric miscoverage level in (0, 1). If `NULL` (default),
  inherits the default miscoverage level from `object$alpha`.

- coords:

  Optional character vector of length 2 giving coordinate column names
  when `newdata` is a `data.frame`.

- k_neighbors:

  Optional integer; number of nearest calibration neighbours to retain.
  If `NULL`, uses `object$k_neighbors`.

- t_new:

  Optional numeric vector of temporal indices at `newdata`.

- parallel:

  Logical; if `TRUE`, parallelizes spatial kernel weight computation and
  interval evaluation across multiple CPU cores. Default is `FALSE`.

- n_cores:

  Optional integer specifying the number of CPU cores to use when
  `parallel = TRUE`. Defaults to `max(1, parallel::detectCores() - 1)`.

- batch_size:

  Integer specifying the batch chunk size for vectorized matrix distance
  calculations (default 2000). Controls peak memory footprint on large
  spatial grids.

- interval:

  Character string specifying output format: `"prediction"` (returns an
  `"spconform_prediction"` object with `pred`, `lower`, `upper`) or
  `"none"` (returns numeric vector of point predictions only).

- ...:

  Further arguments passed to or from other methods.

## Value

If `interval = "prediction"`, an object of class
`c("spconform_prediction", "spconform", "list")` containing `pred`,
`lower`, `upper`, `width`, `alpha`, `s0`, and `fit`. If
`interval = "none"`, a numeric vector of point predictions.

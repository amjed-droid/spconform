# Fit a Spatial Conformal Prediction Model

Fits a spatial prediction model on a training partition, computes
nonconformity scores on a spatial calibration partition, evaluates
directional geometric anisotropy, and precomputes spatial kernel
bandwidths without immediately generating predictions. Prediction
intervals at arbitrary query locations can subsequently be evaluated
on-demand using
[`predict.spconform_fit`](https://amjed-droid.github.io/spconform/reference/predict.spconform_fit.md)
at any desired miscoverage level `alpha`.

## Usage

``` r
scp_fit(
  s_train,
  y_train,
  pred_fun = NULL,
  method = c("trend", "idw", "gam", "mean"),
  coords = NULL,
  alpha = 0.1,
  split = 0.5,
  bandwidth = NULL,
  auto_anisotropy = FALSE,
  t_train = NULL,
  temporal_bandwidth = NULL,
  k_neighbors = NULL,
  seed = NULL
)
```

## Arguments

- s_train:

  Spatial coordinates of training observations: an \\n \times 2\\
  numeric matrix, a `data.frame` with coordinate columns, an `sf` point
  data frame, or an `sp` `SpatialPoints` object.

- y_train:

  Numeric vector of training responses, same length as `s_train`, or
  character string giving the response column name in `s_train`.

- pred_fun:

  Optional prediction function with signature
  `function(s_train, y_train, s_new)` or a character string specifying a
  built-in predictor (see `method`). If `NULL` (default), uses the
  built-in spatial method specified by `method`.

- method:

  Character string specifying the built-in spatial predictor when
  `pred_fun` is `NULL`: `"trend"` (default; 2nd-degree spatial
  polynomial surface), `"idw"` (Inverse Distance Weighting), `"gam"`
  (Thin Plate Splines), or `"mean"` (global mean). See
  [`sp_predictor`](https://amjed-droid.github.io/spconform/reference/sp_predictor.md).

- coords:

  Optional character vector of length 2 giving coordinate column names
  when `s_train` is a `data.frame` (e.g. `c("x", "y")`).

- alpha:

  Miscoverage level; prediction intervals target \\1 - \alpha\\
  coverage. Default 0.1 (90 percent intervals).

- split:

  Proportion of the training data used for model fitting; the remainder
  is used as the calibration set for conformal scores. Default 0.5.

- bandwidth:

  Optional spatial kernel bandwidth passed to
  [`spatial_kernel_weights`](https://amjed-droid.github.io/spconform/reference/spatial_kernel_weights.md);
  if `NULL`, chosen automatically.

- auto_anisotropy:

  Logical; if `TRUE`, tests for directional geometric anisotropy and
  applies affine coordinate rotation and scaling (default `FALSE`).

- t_train, temporal_bandwidth:

  Optional time indices (and temporal bandwidth) for spatio-temporal
  weighting; see
  [`spatial_kernel_weights`](https://amjed-droid.github.io/spconform/reference/spatial_kernel_weights.md).

- k_neighbors:

  Optional integer; number of nearest calibration neighbours to retain
  for localized calibration. Defaults to `NULL` (all units).

- seed:

  Optional integer seed for the train/calibration split, for
  reproducibility.

## Value

An object of class `"spconform_fit"` (inheriting from `"spconform"`),
ready to be queried by
[`predict.spconform_fit`](https://amjed-droid.github.io/spconform/reference/predict.spconform_fit.md).

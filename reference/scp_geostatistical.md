# Locally Weighted Split Conformal Prediction for Geostatistical (Point-Referenced) Data

Constructs distribution-free prediction intervals at new spatial (or
spatio-temporal) locations by combining split conformal prediction with
spatial-distance kernel weights. Provides built-in spatial point
predictors (spatial polynomial trend surfaces, IDW, GAM) so users are
never forced to manually write predictive model wrappers. Natively
supports simple feature (`sf`) points, `sp` SpatialPoints, data frames
with coordinates, or raw matrices. If `s0 = NULL`, returns a fitted
[`scp_fit`](https://amjed-droid.github.io/spconform/reference/scp_fit.md)
model that can be queried on demand with
[`predict.spconform_fit`](https://amjed-droid.github.io/spconform/reference/predict.spconform_fit.md).

## Usage

``` r
scp_geostatistical(
  s_train,
  y_train,
  s0 = NULL,
  pred_fun = NULL,
  method = c("trend", "idw", "gam", "mean"),
  coords = NULL,
  alpha = 0.1,
  split = 0.5,
  bandwidth = NULL,
  auto_anisotropy = FALSE,
  t_train = NULL,
  t0 = NULL,
  temporal_bandwidth = NULL,
  k_neighbors = NULL,
  parallel = FALSE,
  n_cores = NULL,
  batch_size = 2000,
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

- s0:

  Optional spatial coordinates at which prediction intervals are
  desired: an \\m \times 2\\ numeric matrix, `data.frame`, `sf` point
  object, or `sp` object. If `NULL`, returns a fitted model of class
  `"spconform_fit"`.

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

- t0:

  Optional time indices at target locations `s0`.

- k_neighbors:

  Optional integer; number of nearest calibration neighbours to retain
  for localized calibration. Defaults to `NULL` (all units).

- parallel:

  Logical; if `TRUE`, parallelizes spatial kernel weight computation and
  interval evaluation across multiple CPU cores. Default is `FALSE`.

- n_cores:

  Optional integer; number of worker CPU cores to use when
  `parallel = TRUE`. Defaults to `max(1, parallel::detectCores() - 1)`.

- batch_size:

  Integer; batch size for block distance computation (default 2000).

- seed:

  Optional integer seed for the train/calibration split, for
  reproducibility.

## Value

An object of class `"spconform"` (or `"spconform_fit"` if `s0 = NULL`).

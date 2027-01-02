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
  seed = NULL,
  weighting = c("local", "exact"),
  calibration = c("split", "cv+", "jackknife+"),
  nfolds = 5,
  scale_coords = FALSE,
  coord_weights = NULL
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

  Optional character vector of at least 2 distinct coordinate column
  names when `s_train` is a `data.frame` (e.g. `c("x", "y")`). Required
  when the data frame has no recognised coordinate column names; all
  columns are never used silently (that could include the response).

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

  Logical; if `TRUE`, screens for directional geometric anisotropy and
  applies affine coordinate rotation and scaling (default `FALSE`). The
  transform is estimated from the fitting partition only (in-sample
  residuals there), never from calibration scores, so the calibration
  set is not used to choose its own metric. It is a heuristic screen:
  the directional p-value treats dependent pairs as independent and is
  optimistic. Combining it with `weighting = "exact"` downgrades to
  local weighting with a warning, because a data-chosen metric does not
  satisfy weighted exchangeability.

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

- weighting:

  Either `"local"` (default) or `"exact"`; see
  [`conformal_quantile`](https://amjed-droid.github.io/spconform/reference/conformal_quantile.md).

- calibration:

  Calibration strategy: `"split"` (default), `"cv+"` (K-fold CV+,
  recommended for small samples and short sliding windows), or
  `"jackknife+"` (leave-one-out CV+). CV+/jackknife+ use every
  observation for both fitting and calibration, avoiding the instability
  of a tiny calibration set. CV+ folds are deterministic spatial blocks
  (recursive median splits of the coordinates, plus standardised time
  when `t_train` is supplied), not random folds, so neighbouring points
  are not split across fitting and calibration; this reduces the
  optimistic residuals random folds give under spatial dependence, at
  the cost of harder (more extrapolative) folds. Jackknife+ remains
  leave-one-out and therefore still leaks spatial neighbours into
  fitting; treat its intervals as optimistic under strong spatial
  dependence. The locally weighted CV+/jackknife+ combination is
  heuristic and does not inherit the distribution-free guarantee of
  plain CV+.

- nfolds:

  Number of folds for `calibration = "cv+"` (default 5). Ignored (not
  even validated) for split and jackknife+. Values above `n` are capped
  at `n` with a warning.

- scale_coords:

  Logical; if `TRUE`, standardise each coordinate column using the
  means/standard deviations of the fitting partition only for split
  calibration (all supplied training coordinates for CV+/jackknife+;
  query locations are never used) before computing distances and
  weights. This is an unsupervised (coordinates-only) use of the
  calibration locations. Recommended when coordinates mix units or
  scales (e.g. kilometres horizontally and metres vertically, or space
  with time/elevation). Default `FALSE` for backward compatibility. When
  `TRUE`, `bandwidth` is interpreted in standardised units.

- coord_weights:

  Optional positive numeric vector, one weight per coordinate column,
  multiplying the (possibly standardised) coordinates before distance
  computation. Larger values make that dimension matter more in the
  local weights.

## Value

An object of class `"spconform"` (or `"spconform_fit"` if `s0 = NULL`).

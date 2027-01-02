# Estimate Spatial Anisotropy Transformation Matrix

Evaluates directional semivariance across azimuth orientations and
constructs an affine transformation matrix to rotate and scale
coordinates, reducing spatial geometric anisotropy. Heuristic screen
only: semivariance is computed on absolute residuals in coarse 45-degree
direction bins and the p-value treats dependent pairs as independent, so
it is optimistic. At most 200 points (deterministic evenly spaced
subsample) are used, capping the pair count before any pair vectors are
built.

## Usage

``` r
estimate_anisotropic_transform(
  coords,
  residuals,
  p_threshold = 0.05,
  ratio_threshold = 1.25
)
```

## Arguments

- coords:

  Numeric matrix of 2D spatial coordinates (\\n \times 2\\).

- residuals:

  Numeric vector of prediction residuals or nonconformity scores.

- p_threshold:

  Significance threshold for declaring anisotropy (default 0.05).

- ratio_threshold:

  Minimum geometric anisotropy ratio to trigger transformation (default
  1.25).

## Value

A list with components:

- is_anisotropic:

  Logical; `TRUE` if significant anisotropy is detected.

- ratio:

  Geometric anisotropy ratio (\\\lambda \ge 1\\).

- principal_angle:

  Principal continuity direction in degrees (0, 45, 90, 135).

- transform_matrix:

  2x2 affine transformation matrix.

- p_value:

  P-value from directional ANOVA.

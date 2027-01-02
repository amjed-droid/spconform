# Select the Spatial Kernel Bandwidth by Spatial-Block Validation

Coverage of locally weighted conformal intervals is sensitive to the
kernel bandwidth under spatial heteroskedasticity. This helper evaluates
candidate bandwidths by holding out spatial blocks (clusters of nearby
locations), fitting with CV+ calibration on the remaining blocks, and
scoring held-out intervals by coverage and the Winkler interval score.

## Usage

``` r
select_bandwidth(
  s_train,
  y_train,
  pred_fun = NULL,
  method = c("trend", "idw", "gam", "mean"),
  coords = NULL,
  alpha = 0.1,
  candidates = NULL,
  n_blocks = 5,
  seed = NULL,
  scale_coords = FALSE,
  coord_weights = NULL
)
```

## Arguments

- s_train:

  Spatial coordinates of training observations, as in
  [`scp_fit`](https://amjed-droid.github.io/spconform/reference/scp_fit.md).

- y_train:

  Numeric response vector, or response column name in `s_train`. Factors
  are rejected, not converted to codes.

- pred_fun:

  Optional prediction function or built-in method name, as in
  [`scp_fit`](https://amjed-droid.github.io/spconform/reference/scp_fit.md).
  Coordinates only; no covariates.

- method:

  Built-in predictor when `pred_fun` is `NULL`. Supplying it together
  with `pred_fun` warns that it is ignored.

- coords:

  Coordinate column names for data-frame input.

- alpha:

  Miscoverage level. Default 0.1.

- candidates:

  Positive finite candidate bandwidths, in coordinate units
  (standardised units if `scale_coords = TRUE`). If `NULL`, candidates
  are multiples (0.5 to 64) of the median positive nearest-neighbour
  distance. A warning is issued if the selected bandwidth is at either
  end of the grid.

- n_blocks:

  Number of spatial blocks. Default 5.

- seed:

  Optional integer seed. `NULL` (default) uses the fixed internal seed
  42 for reproducibility. The user's RNG state is preserved.

- scale_coords:

  Logical; standardise coordinates before block construction and inside
  [`scp_fit`](https://amjed-droid.github.io/spconform/reference/scp_fit.md).

- coord_weights:

  Optional positive finite numeric vector with one entry per coordinate
  column, as in
  [`scp_fit`](https://amjed-droid.github.io/spconform/reference/scp_fit.md).

## Value

A data frame with one row per candidate: `bandwidth`, held-out
`coverage`, `mean_width`, and `winkler_score`. Attributes:
`best_bandwidth` (selected bandwidth), `nominal_coverage`,
`coverage_threshold`, and `seed` (the seed actually used). Selection
rule: among candidates whose coverage is at least the nominal level
minus one binomial standard error, \\\sqrt{\alpha(1-\alpha)/n}\\ (and at
least \\1/n\\), the one with the smallest Winkler score; if none
qualifies, the candidate whose coverage is closest to nominal, with ties
broken by the Winkler score normalised by the response scale, so the
rule does not depend on the units of `y_train`.

## Details

The comparison is paired and reproducible: the spatial blocks and the
internal CV+ folds are identical for every candidate. If `seed` is
`NULL`, a fixed internal seed (42) is used, so repeated calls on the
same data give the same result; the user's RNG state is preserved either
way.

Limitations, stated plainly: this helper has **no covariate support** –
`pred_fun` receives coordinates only, so the selected bandwidth is tuned
for a coordinate-only predictor and need not suit a final model that
uses covariates. Blocks come from a single k-means partition with no
buffer zone around held-out blocks, so measured coverage is closer to
interpolation than to extrapolation to a new region. The reported
coverage is the tuning criterion itself and is therefore optimistic as
an estimate of future coverage.

## Examples

``` r
set.seed(1)
s <- cbind(runif(120), runif(120))
y <- sin(3 * s[, 1]) + rnorm(120, sd = 0.2 + 0.5 * s[, 1])
select_bandwidth(s, y, alpha = 0.1)
#> Warning: Selected bandwidth (3.07883) is at the upper end of the candidate grid; the optimum may lie outside it. Consider supplying wider 'candidates'.
#>    bandwidth  coverage mean_width winkler_score
#> 1 0.02405333 0.4166667  0.7351910      5.918220
#> 2 0.04810666 0.5416667  0.9114338      5.299144
#> 3 0.09621332 0.7250000  1.3854889      4.273917
#> 4 0.19242663 0.7833333  1.6879214      3.361962
#> 5 0.38485327 0.8333333  1.9095549      3.162641
#> 6 0.76970654 0.8416667  2.0423102      3.255940
#> 7 1.53941308 0.8583333  2.1029382      3.328051
#> 8 3.07882616 0.8583333  2.1114007      3.323738
```

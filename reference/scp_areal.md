# Neighbourhood-Weighted Conformal Prediction for Areal (Lattice) Data

Constructs prediction intervals for areal units (e.g. counties, census
tracts, grid cells) with a leave-one-unit-out centre and
neighbourhood-weighted calibration scores. For target unit \\i\\, the
calibration score of unit \\j \ne i\\ comes from a model fitted
*excluding both \\i\\ and \\j\\* (double leave-out), so the target
response \\y_i\\ never enters its own calibration quantile. Scores are
weighted by graph (hop) distance to \\i\\ through the adjacency
structure. This is a localised, approximate procedure: the
graph-distance weights are proximity weights, not likelihood ratios, so
no exact weighted-exchangeability guarantee is claimed.

## Usage

``` r
scp_areal(
  y,
  X = NULL,
  adjacency = NULL,
  pred_fun = NULL,
  alpha = 0.1,
  decay = 1,
  data = NULL,
  response = NULL,
  contiguity = c("queen", "rook"),
  weighting = c("local", "exact")
)
```

## Arguments

- y:

  Numeric vector of observed responses, one per areal unit; a single
  character string naming a column of `data`; or an `sf`/data-frame
  object when `response` is specified. Supplying both a numeric `y` and
  `response` is an error (ambiguous input is never silently resolved).

- X:

  Optional numeric design matrix or data frame of covariates (one row
  per areal unit, all columns numeric and finite). With
  `pred_fun = NULL` it is used by an OLS trend plus the unweighted mean
  of direct neighbours' residuals. This is *not* kriging: no covariance
  model or variogram is fitted.

- adjacency:

  Optional adjacency representation: an `sf` polygon data frame, an
  `spdep` `"nb"` neighbor list, a `"listw"` spatial weights object, or a
  square adjacency matrix. If `NULL`, constructed from `data` or from
  `y` when `y` is an `sf` object. Row \\i\\ defines the neighbours of
  unit \\i\\; a non-symmetric adjacency is used as supplied, with a
  warning. Only the presence of an edge is used, not its weight.

- pred_fun:

  Optional prediction function with signature
  `function(y_train, X_train, idx_train, idx_target, adjacency)`
  returning a single finite numeric prediction. It is called \\n\\ times
  for the leave-one-out centres and up to \\n(n-1)\\ times for the
  double-leave-out calibration scores (the default neighbourhood-mean
  predictor uses a closed form and avoids the quadratic number of
  calls). If `NULL` (default), the neighbourhood mean is used, or OLS
  trend plus neighbour residual mean when `X` is supplied.

- alpha:

  Miscoverage level; intervals target \\1-\alpha\\ coverage. Default
  0.1.

- decay:

  Decay rate for neighbourhood weights \\\exp(-\mathrm{decay} \times
  \mathrm{hops})\\. Very large values effectively use only the nearest
  hop and warn.

- data:

  Optional spatial data frame (e.g. `sf` polygons) from which adjacency
  and/or the response column are taken.

- response:

  Optional single character string naming the response column in `data`
  (or in `y` when `y` is a data frame / `sf` object).

- contiguity:

  Contiguity criterion when constructing adjacency from polygons:
  `"queen"` (default) or `"rook"`. Supplying it when adjacency comes
  from a matrix/`nb`/`listw` warns that it is ignored.

- weighting:

  Only `"local"` is supported. `"exact"` is rejected with an error:
  graph-hop weights are not the likelihood ratios required for exact
  weighted exchangeability (breaking change in 0.2.1; earlier versions
  accepted it and overstated the guarantee).

## Value

An object of class `"spconform"` (areal variant) with components `pred`,
`lower`, `upper`, `qhat` (per-unit calibration quantile), `resid_abs`
(leave-one-out absolute residuals; note the calibration scores actually
used are the double-leave-out scores described above), `alpha`, `decay`,
`weighting`, `s0` (unit indices), `type` and `call`.

## Details

Supports simple feature (`sf`) polygons, `spdep` neighbor graphs
(`nb`/`listw`), or raw adjacency matrices.

## Examples

``` r
set.seed(1)
n <- 15
adj <- matrix(0, n, n)
for (i in 1:(n - 1)) { adj[i, i + 1] <- 1; adj[i + 1, i] <- 1 }
y <- cumsum(rnorm(n)) + rnorm(n, sd = 0.2)
out <- scp_areal(y, adjacency = adj, alpha = 0.2)
print(out)
#> <spconform> areal conformal prediction
#> Target coverage: 80.0%
#> Number of prediction points: 15
#>     pred  lower upper
#> 1 -0.446 -1.553 0.661
#> 2 -0.863 -2.620 0.895
#> 3  0.018 -0.502 0.537
#> 4 -0.162 -0.918 0.593
#> 5  0.245 -1.325 1.816
#> 6  0.617 -0.026 1.261
#> ... (9 more)
```

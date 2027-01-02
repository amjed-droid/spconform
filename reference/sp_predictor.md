# Built-in Spatial Point Predictors

Constructs point prediction functions for geostatistical data using
classical spatial methods: polynomial trend surfaces, Inverse Distance
Weighting (IDW), thin-plate splines (GAM), or a baseline mean.

## Usage

``` r
sp_predictor(method = c("trend", "idw", "gam", "mean"), p = 2, degree = 2, ...)
```

## Arguments

- method:

  Character string specifying the spatial predictor:

  `"trend"`

  :   (Default) Polynomial trend surface over *all* coordinate columns
      (not only the first two), fitted with
      [`lm.fit`](https://rdrr.io/r/stats/lmfit.html) on internally
      centred and scaled coordinates so that large coordinate units
      (e.g. UTM metres) do not destabilise the fit. If there are too few
      training points for the requested degree, the degree is reduced
      with a warning. Rank-deficient columns get coefficient zero; this
      is a convention, not a guarantee of sensible extrapolation.

  `"idw"`

  :   Inverse Distance Weighting interpolation (\\\sum w_i y_i / \sum
      w_i\\ where \\w_i = d_i^{-p}\\), computed with weights rescaled by
      the smallest distance so that very near or very far query points
      do not overflow or underflow to `NaN`. Exact (training mean) at
      coincident points.

  `"gam"`

  :   Thin-plate regression spline via
      [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) over all
      coordinate columns. If `mgcv` is unavailable or the GAM
      fit/prediction fails, a message is issued and the trend predictor
      is used instead; the fallback is never silent.

  `"mean"`

  :   Intercept-only baseline predicting the training mean.

- p:

  Positive finite power parameter for IDW (default 2). Supplying it for
  other methods warns that it is ignored.

- degree:

  Polynomial degree for `"trend"` (and for the GAM fallback): must be 1
  or 2. Supplying it for `"idw"` or `"mean"` warns that it is ignored.

- ...:

  Additional arguments passed to
  [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) when
  `method = "gam"` (for example `k` or `family`). For other methods,
  supplying `...` is an error rather than being silently ignored.

## Value

A function with signature `function(s_train, y_train, s_new)` that
returns a numeric vector of point predictions at `s_new`. A plain
numeric vector `s_new` whose length equals the number of coordinate
columns is treated as a single query point.

## Details

All predictors use coordinates only; none of them uses covariates.
Coordinates are validated on every call: training and new coordinates
must be numeric, finite, and have the same number of columns, and the
response must be a finite numeric vector matching the training rows.

## Examples

``` r
set.seed(42)
s_tr <- matrix(runif(40), ncol = 2)
y_tr <- sin(s_tr[, 1]) + rnorm(20, sd = 0.1)
s_te <- matrix(runif(10), ncol = 2)

p_trend <- sp_predictor("trend")
y_hat_trend <- p_trend(s_tr, y_tr, s_te)

p_idw <- sp_predictor("idw", p = 2)
y_hat_idw <- p_idw(s_tr, y_tr, s_te)
```

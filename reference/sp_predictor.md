# Built-in Spatial Point Predictors

Constructs standardized, model-agnostic point prediction functions for
geostatistical data using classical spatial methods including polynomial
trend surfaces, Inverse Distance Weighting (IDW), thin-plate splines
(GAM), or baseline mean models.

## Usage

``` r
sp_predictor(method = c("trend", "idw", "gam", "mean"), p = 2, degree = 2, ...)
```

## Arguments

- method:

  Character string specifying the spatial predictor:

  `"trend"`

  :   (Default) 2nd-degree spatial polynomial trend surface model (\\y
      \sim s_1 + s_2 + s_1^2 + s_2^2 + s_1 s_2\\) using
      [`lm.fit`](https://rdrr.io/r/stats/lmfit.html). Completely
      dependency-free, smooth, and robust to rank deficiency.

  `"idw"`

  :   Inverse Distance Weighting (IDW) interpolation (\\\sum w_i y_i /
      \sum w_i\\ where \\w_i = d_i^{-p}\\). Nonparametric, local, and
      exact at observed points.

  `"gam"`

  :   Spatial Thin Plate Regression Splines via
      `mgcv::gam(y ~ s(s1, s2, bs = "tp"))` if `mgcv` is available;
      falls back gracefully to `"trend"` otherwise.

  `"mean"`

  :   Intercept-only null baseline model predicting the global training
      mean.

- p:

  Numeric power parameter for Inverse Distance Weighting (default 2).

- degree:

  Integer polynomial degree for trend surfaces (default 2).

- ...:

  Additional arguments passed to underlying model fits.

## Value

A function with signature `function(s_train, y_train, s_new)` that
returns a numeric vector of point predictions at `s_new`.

## Examples

``` r
set.seed(42)
s_tr <- matrix(runif(40), ncol = 2)
y_tr <- sin(s_tr[, 1]) + rnorm(20, sd = 0.1)
s_te <- matrix(runif(10), ncol = 2)

# 1. Default Trend Surface Predictor
p_trend <- sp_predictor("trend")
y_hat_trend <- p_trend(s_tr, y_tr, s_te)

# 2. Inverse Distance Weighting Predictor
p_idw <- sp_predictor("idw", p = 2)
y_hat_idw <- p_idw(s_tr, y_tr, s_te)
```

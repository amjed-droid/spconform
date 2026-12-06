# Extract Predictions and Intervals from an spconform Object

Extracts point predictions or prediction interval bounds from a fitted
`spconform` object. If `newdata` is provided and the object contains a
fitted model, evaluates new prediction intervals.

## Usage

``` r
# S3 method for class 'spconform'
predict(object, newdata = NULL, interval = c("none", "prediction"), ...)
```

## Arguments

- object:

  An object of class `"spconform"`.

- newdata:

  Optional new spatial query locations.

- interval:

  Character string specifying the type of prediction intervals to
  extract: `"none"` (point predictions only) or `"prediction"` (matrix
  with fit, lwr, upr).

- ...:

  Further arguments passed to or from other methods.

## Value

If `interval = "none"`, a numeric vector of point predictions. If
`interval = "prediction"`, a numeric matrix with columns `fit`, `lwr`,
and `upr`.

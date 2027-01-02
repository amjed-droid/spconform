# Extract Predictions and Intervals from an spconform Object

Extracts point predictions or prediction interval bounds from an
`spconform` object. If `newdata` is provided and the object contains a
fitted model, evaluates predictions at the new locations.

## Usage

``` r
# S3 method for class 'spconform'
predict(object, newdata = NULL, interval = c("none", "prediction"), ...)
```

## Arguments

- object:

  An object of class `"spconform"`.

- newdata:

  Optional new spatial query locations. Requires the object to contain a
  fitted model (`object$fit`).

- interval:

  Type of output. The default is `"none"` (point predictions only) both
  with and without `newdata`, matching the usual `predict` convention.
  `"prediction"` returns interval bounds: a matrix with columns `fit`,
  `lwr`, `upr` without `newdata`, or an `"spconform_prediction"` object
  with `newdata` (see
  [`predict.spconform_fit`](https://amjed-droid.github.io/spconform/reference/predict.spconform_fit.md)).

- ...:

  Further arguments passed to `predict.spconform_fit` when `newdata` is
  supplied; must be empty otherwise.

## Value

A numeric vector of point predictions (`interval = "none"`), a
fit/lwr/upr matrix, or an `"spconform_prediction"` object
(`interval = "prediction"`).

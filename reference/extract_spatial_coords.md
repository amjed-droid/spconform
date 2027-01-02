# Extract Spatial Coordinates from Various R Spatial Formats

Standardizes spatial inputs from `sf`, `sp`, `data.frame`, or raw
`matrix` into a numeric coordinate matrix.

## Usage

``` r
extract_spatial_coords(x, coords = NULL, arg_name = "s")
```

## Arguments

- x:

  A matrix, data.frame, `sf` object, or `sp` object containing spatial
  coordinates.

- coords:

  Optional character vector of at least 2 distinct coordinate column
  names in `data.frame` (e.g. `c("x", "y")`, or three names for a third
  dimension).

- arg_name:

  Character string naming the argument being processed (for error
  messages).

## Value

A numeric matrix of spatial coordinates.

## Details

For a `data.frame`, coordinates are taken from `coords` if supplied,
otherwise from recognised column names (`x`/`lon`/`longitude`/`easting`
and `y`/`lat`/`latitude`/`northing`, case insensitive). If neither
applies this is an error: earlier versions silently used *every* column
as coordinates, which could pull the response column itself into
distances and weights (data leakage). Supply `coords` explicitly in that
case.

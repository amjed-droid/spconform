# Deterministic Spatial-Block Fold Assignment (internal)

Assigns observations to `k` spatially contiguous blocks by recursively
splitting the currently largest block at the median of its widest
coordinate dimension. Deterministic (no RNG), so CV+ folds do not depend
on seed or RNG state, and neighbouring points tend to share a fold
instead of leaking across fitting/calibration.

## Usage

``` r
spatial_block_folds(coords, k)
```

## Arguments

- coords:

  Numeric coordinate matrix (already scaled as desired).

- k:

  Number of blocks, between 2 and `nrow(coords)`.

## Value

Integer fold id per row, in `1..k`.

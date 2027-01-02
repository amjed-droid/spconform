# Areal (Lattice) Graph Distance Proximity Weights

Computes neighbourhood-based weights for areal (lattice) data based on
shortest-path graph distances.

## Usage

``` r
areal_neighbor_weights(i0, adjacency, decay = 1)
```

## Arguments

- i0:

  Integer index of the target (unobserved / held-out) areal unit.

- adjacency:

  A square adjacency matrix describing the neighbourhood structure of
  the areal units (e.g. a spatial contiguity matrix). Row/column `i0`
  corresponds to the target unit. Only the presence of an edge matters:
  non-zero entries are binarised, so supplied edge weights are *not*
  used as weights (weights come from graph-hop distance and `decay`
  only). Negative or missing entries are rejected. If the matrix is not
  symmetric it is symmetrised by union (an edge listed in either
  direction counts) with a warning, so transposing the input cannot
  silently change the result.

- decay:

  Numeric decay rate applied to graph distance (number of hops) from
  `i0`; larger values down-weight distant neighbours more aggressively.
  Defaults to 1.

## Value

A numeric vector of length `nrow(adjacency)` with weights based on graph
distance from `i0` (self-weight is 0, i.e. the target unit is excluded
from its own calibration set).

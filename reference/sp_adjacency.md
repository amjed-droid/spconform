# Construct Spatial Adjacency Matrix from Spatial Polygons or Neighbor Graphs

Constructs a binary contiguity adjacency matrix for areal conformal
prediction directly from simple feature (`sf`) polygons, `spdep`
neighbor lists (`nb`), spatial weights (`listw`), or an existing
adjacency matrix. Users do not need to manually construct or loop over
adjacency matrices.

## Usage

``` r
sp_adjacency(x, contiguity = c("queen", "rook"))
```

## Arguments

- x:

  An object containing spatial contiguity structure: an `sf` polygon or
  multipolygon data frame, an `spdep` `"nb"` neighbor list, a `"listw"`
  spatial weights object, or a square numeric matrix.

- contiguity:

  Type of contiguity graph for `sf` polygons: `"queen"` (default;
  features sharing any boundary point or vertex are neighbors) or
  `"rook"` (features must share a linear boundary edge).

## Value

A symmetric square binary numeric matrix (\\n \times n\\) where entry
\\(i, j) = 1\\ if unit \\i\\ and unit \\j\\ are spatial neighbors, and 0
otherwise. The diagonal is strictly zero. Asymmetric inputs are
symmetrised by union (an edge listed in either direction counts) with a
warning. For `listw` inputs only the neighbour structure is used; the
spatial weights themselves are discarded (with a warning), because areal
weights here come from graph-hop distance. Missing, non-finite, or
negative entries are rejected.

## Examples

``` r
# 1. From an spdep neighbor list (pure base R without spdep required)
nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb")
adj <- sp_adjacency(nb_mock)
print(adj)
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    1    0    1
#> [3,]    0    1    0

# 2. From an existing matrix
m <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), nrow = 3)
sp_adjacency(m)
#>      [,1] [,2] [,3]
#> [1,]    0    1    0
#> [2,]    1    0    1
#> [3,]    0    1    0
```

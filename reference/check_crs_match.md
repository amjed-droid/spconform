# Verify Coordinate Reference Systems Consistency

Emits an informative warning if both spatial objects carry coordinate
reference systems that do not match.

## Usage

``` r
check_crs_match(s1, s2, name1 = "s_train", name2 = "s0")
```

## Arguments

- s1:

  First spatial coordinates object or matrix.

- s2:

  Second spatial coordinates object or matrix.

- name1:

  Character label for s1.

- name2:

  Character label for s2.

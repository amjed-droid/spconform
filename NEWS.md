# spconform 0.2.1

* Correctness fixes from a full code review:
  - `scp_areal()` calibration scores are now double leave-out: the score
    for unit `j` used for target `i` comes from a model excluding both
    `i` and `j`, so the target response no longer leaks into its own
    calibration quantile. `weighting = "exact"` is now rejected in the
    areal path, because graph-hop weights are not likelihood ratios.
  - `auto_anisotropy` is estimated from the training part only, not from
    calibration residuals, and is downgraded to local weighting with a
    warning when combined with `weighting = "exact"`.
  - CV+ folds are now deterministic spatial blocks instead of random
    folds; jackknife+ neighbour leakage is documented explicitly.
  - `diagnose()` reports true nonconformity scores `|y - pred|`;
    interval half-widths are reported separately under their own name.
  - `boundary_diagnostics()` measures distance to convex-hull edges,
    not vertices, with a threshold of 10% of the hull diameter.
  - Removed the dead classification/count/multivariate branches of
    `coverage_report()` and their unproven "strictly proper" claims;
    the package has no constructors for those types.
  - A data frame without recognised coordinate names no longer falls
    back to using every column (including the response) as coordinates;
    `coords` is now required in that case.
  - `select_bandwidth()` is reproducible by default (fixed internal
    seed, identical folds across candidates), uses a scale-free
    selection criterion, and warns when the chosen bandwidth is at the
    edge of the candidate grid.
  - `sp_predictor()`: trend and GAM use all coordinate dimensions,
    `...` is passed to `mgcv::gam` (and rejected for other methods),
    GAM fallback to trend is announced, and IDW is numerically stable.
  - Unified missing-value policy in diagnostics: coverage, width and
    Winkler share the same evaluated rows; missing values are counted,
    never scored as failures. Diagnostic p-values now all carry the
    spatial-dependence caveat. `spatial_moran()` reports
    non-computable cases as such instead of a pass.
  - Stricter input validation throughout: non-finite values, factor
    responses, invalid `degree`/`p`/`seed`/`n_cores`, and ambiguous
    areal inputs are rejected with clear messages. Adjacency matrices
    are symmetrised with a warning, as documented.
  - `predict()` on an `spconform` object defaults to
    `interval = "none"` with and without `newdata`.

# spconform 0.2.0

* Direct Ingestion of Modern R Spatial Objects (`sf` & `sp`):
  - Direct `sf` object support: Core functions (`scp_geostatistical()`, `scp_areal()`, and `diagnose()`) now directly accept Simple Feature (`sf`) objects (points, polygons, and multipolygons) without requiring users to manually extract coordinate matrices via `as.matrix()` or centroids.
  - Native support for legacy `sp` objects (`SpatialPoints`, `SpatialPointsDataFrame`, and `SpatialPolygons`).
  - Flexible `data.frame` handling with explicit column specification (`coords = c("x", "y")`) or automatic discovery of standard coordinate names (`lon`/`lat`/`x`/`y`).
  - Automatic response column resolution when passed as a character column name string directly from the spatial data frame.
  - Built-in Coordinate Reference System (CRS) consistency checking (`check_crs_match()`) emitting actionable warnings on projection mismatches.

* Graph Adjacency from `spdep` (`nb` / `listw`) & Automated Contiguity:
  - Neighborhood graphs: `scp_areal()` directly accepts neighbor lists (`nb` class) and spatial weights (`listw` class) from the `spdep` package without requiring users to manually build adjacency matrices.
  - Direct `sf` polygon contiguity: `scp_areal()` can directly ingest `sf` polygon datasets via `data` or as the primary argument (e.g. `scp_areal(nc, response = "SID74")`), automatically deriving the spatial adjacency structure without nested loops.
  - New user-facing constructor `sp_adjacency()`: allows one-line creation of Queen and Rook binary contiguity matrices from `sf` polygons, `spdep::nb`, or `spdep::listw` objects.

* Built-in Spatial Predictors:
  - Optional `pred_fun`: `scp_geostatistical()` no longer requires a custom prediction function; `pred_fun` now defaults to `NULL`, running an automated spatial polynomial trend surface (`method = "trend"`).
  - New user-facing constructor `sp_predictor()`: constructs standardized spatial point predictors with one-word method selection:
    * `"trend"`: 2nd-degree spatial polynomial trend surface with rank-deficiency handling.
    * `"idw"`: Inverse Distance Weighting interpolation with exact matching at observed points.
    * `"gam"`: Spatial Thin Plate Regression Splines via `mgcv` (with graceful fallback to `"trend"`).
    * `"mean"`: Global training mean baseline.
  - Enhanced areal covariate integration: `scp_areal()` now automatically applies a spatial regression-kriging predictor (OLS trend + neighborhood residual smoothing) when covariates `X` are supplied and `pred_fun = NULL`.

* Decoupled S3 Model Fitting & Predict Workflow (`scp_fit` & `predict.spconform_fit`):
  - Model fitting decoupled from prediction: Introduced `scp_fit()` for fitting and calibrating conformal models without immediate query evaluation, adhering to idiomatic R modeling standards (`fit` -> `predict`).
  - Native S3 `predict.spconform_fit()` method: allows querying prediction intervals on-demand at arbitrary query locations (`newdata`) with instant evaluation at any confidence level `alpha` (e.g. 0.05, 0.10, 0.20) without refitting the model or recomputing nonconformity scores.
  - Seamless backward compatibility: calling `scp_geostatistical(s_train, y_train, s0 = NULL)` automatically returns a fitted `spconform_fit` model.
  - Dedicated S3 methods: added informative `print.spconform_fit()`, `summary.spconform_fit()`, and `print.spconform_prediction()` methods.

* Vectorized Block Distances & Parallel Processing:
  - Vectorized distance matrix computation: replaced point-by-point `for` loop kernel weighting with BLAS matrix distance expansion ($\|s_0 - s\|^2 = \|s_0\|^2 + \|s\|^2 - 2 s_0 s^T$).
  - Single-pass residual sorting: calibration scores $r_i$ are sorted once instead of being re-sorted for each query.
  - Memory-bounded batch chunking: introduced `batch_size = 2000` (user-configurable) to maintain a lean, constant memory footprint even on massive spatial grids ($50,000+$ locations).
  - Native multi-core parallel processing: added `parallel = TRUE` and `n_cores` parameters in `predict.spconform_fit()` and `scp_geostatistical()` to automatically distribute spatial query batches across CPU cores with defensive socket fallbacks.


* Bug Fixes & Statistical Enhancements:
  - `spatial_moran()` now uses the Cliff and Ord (1981) randomisation variance for Moran's I; previous versions used a simplified variance that could overstate significance.

# spconform 0.1.2

* Bug Fixes & Robustness:
  - Resolved single-query coordinate vector bug in `scp_geostatistical()`: 1D coordinate vectors passed as `s0` are now properly coerced to a 1-row coordinate matrix matching training dimensions.
  - Fixed graphics layout warning in `plot.spconform_diagnose()`: replaced uneven matrix dimension recycling with an explicit layout matrix when `n_panels = 3`, preventing duplicate panel drawing.
  - Added strict input validations in `scp_geostatistical()` and `scp_areal()` guarding against missing (`NA`) values in coordinates and responses.
  - Added length validation and `na.rm` support in `coverage_report()` to prevent silent vector recycling errors.

* Performance & Computational Efficiency:
  - Optimized default spatial bandwidth computation in `scp_geostatistical()`: bandwidth is now evaluated once prior to the query loop rather than recomputed per target location, yielding up to a 50x speedup on large query grids.
  - Added representative spatial subsampling for bandwidth evaluation when calibration size $N > 1000$, keeping memory footprint strictly bounded.
  - Added optional `k_neighbors` argument to `scp_geostatistical()` for localized $k$-NN calibration, defaulting to `NULL` for complete backward compatibility.

* Statistical Enhancements:
  - `coverage_report()` now evaluates and reports the strictly proper Winkler Interval Score (`winkler_score`) alongside empirical coverage and mean interval width.

# spconform 0.1.1

* Enhanced S3 generics and methods for `spconform` objects:
  - Added `predict.spconform()` to extract point predictions or prediction intervals (`fit`, `lwr`, `upr`).
  - Added `residuals.spconform()` to compute raw response residuals or absolute calibration scores.
  - Added `as.data.frame.spconform()` to coerce conformal objects into tidy data frames.
* Enhanced spatial diagnostics:
  - `diagnose()` now returns a classed `spconform_diagnose` object with dedicated `print.spconform_diagnose()` and `plot.spconform_diagnose()` methods.
  - Added Moran's $I$ test on prediction residuals and conformal hit/miss indicators.
* Documentation and code compliance:
  - Replaced all non-English code comments with English comments in `R/scp_areal.R` for full ASCII compliance.
  - Standardized all Rd help page titles to Title Case style.
  - Updated citation metadata to Mao, Martin, and Reich (JASA 2024).

# spconform 0.1.0

* Initial release of `spconform` on CRAN.
* Implemented locally weighted split conformal prediction for geostatistical (point-referenced) data (`scp_geostatistical()`).
* Implemented neighbourhood-weighted leave-one-out conformal prediction for areal (lattice) data (`scp_areal()`).
* Added kernel weighting utilities for spatial and spatio-temporal predictions (`spatial_kernel_weights()`, `areal_neighbor_weights()`).
* Implemented comprehensive spatial diagnostic tools and multi-panel visualization (`diagnose()`).
* Included S3 methods for printing, summarizing, and plotting conformal prediction intervals (`print()`, `summary()`, `plot()`, `coverage_report()`).

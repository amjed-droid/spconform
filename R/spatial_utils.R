#' Extract Spatial Coordinates from Various R Spatial Formats
#'
#' Standardizes spatial inputs from \code{sf}, \code{sp}, \code{data.frame},
#' or raw \code{matrix} into a two-column numeric coordinate matrix.
#'
#' @param x A matrix, data.frame, \code{sf} object, or \code{sp} object containing spatial coordinates.
#' @param coords Optional character vector of length 2 giving coordinate column names in \code{data.frame}.
#' @param arg_name Character string naming the argument being processed (for error messages).
#'
#' @return A numeric matrix of spatial coordinates with 2 columns.
#' @keywords internal
extract_spatial_coords <- function(x, coords = NULL, arg_name = "s") {
  if (is.null(x)) return(NULL)

  # 1. sf objects
  if (inherits(x, "sf")) {
    if (!requireNamespace("sf", quietly = TRUE)) {
      stop("Package 'sf' is required to process simple feature objects. Please install it.", call. = FALSE)
    }
    geom <- sf::st_geometry(x)
    g_types <- as.character(sf::st_geometry_type(geom))

    if (any(g_types %in% c("POLYGON", "MULTIPOLYGON"))) {
      message(sprintf("'%s' contains polygon geometries; using polygon centroids as spatial coordinates.", arg_name))
      suppressWarnings({
        coords_mat <- sf::st_coordinates(sf::st_centroid(geom))[, c("X", "Y"), drop = FALSE]
      })
    } else {
      coords_mat <- sf::st_coordinates(geom)[, c("X", "Y"), drop = FALSE]
    }
    attr(coords_mat, "crs") <- sf::st_crs(x)
    return(coords_mat)
  }

  # 2. sp Spatial objects
  if (inherits(x, "Spatial")) {
    if (!requireNamespace("sp", quietly = TRUE)) {
      stop("Package 'sp' is required to process Spatial objects. Please install it.", call. = FALSE)
    }
    coords_mat <- sp::coordinates(x)[, 1:2, drop = FALSE]
    attr(coords_mat, "crs") <- x@proj4string
    return(coords_mat)
  }

  # 3. data.frame / tibble
  if (is.data.frame(x)) {
    if (!is.null(coords)) {
      if (!all(coords %in% names(x))) {
        stop(sprintf("Specified 'coords' columns (%s) not found in '%s'.",
                     paste(coords, collapse = ", "), arg_name), call. = FALSE)
      }
      coords_mat <- as.matrix(x[, coords, drop = FALSE])
      mode(coords_mat) <- "numeric"
      return(coords_mat)
    } else {
      # Auto-detect common coordinate column names
      col_lower <- tolower(names(x))
      c_x <- which(col_lower %in% c("x", "lon", "longitude", "easting", "east", "x_coord"))
      c_y <- which(col_lower %in% c("y", "lat", "latitude", "northing", "north", "y_coord"))
      if (length(c_x) >= 1 && length(c_y) >= 1) {
        coords_mat <- as.matrix(x[, c(c_x[1], c_y[1]), drop = FALSE])
        mode(coords_mat) <- "numeric"
        return(coords_mat)
      } else {
        coords_mat <- as.matrix(x)
        mode(coords_mat) <- "numeric"
        return(coords_mat)
      }
    }
  }

  # 4. matrix or vector
  if (is.null(dim(x))) {
    coords_mat <- matrix(as.numeric(x), nrow = 1)
  } else {
    coords_mat <- as.matrix(x)
    mode(coords_mat) <- "numeric"
  }
  coords_mat
}

#' Verify Coordinate Reference Systems Consistency
#'
#' Emits an informative warning if both spatial objects carry coordinate reference systems that do not match.
#'
#' @param s1 First spatial coordinates object or matrix.
#' @param s2 Second spatial coordinates object or matrix.
#' @param name1 Character label for s1.
#' @param name2 Character label for s2.
#' @keywords internal
check_crs_match <- function(s1, s2, name1 = "s_train", name2 = "s0") {
  crs1 <- attr(s1, "crs")
  crs2 <- attr(s2, "crs")
  if (!is.null(crs1) && !is.null(crs2)) {
    if (requireNamespace("sf", quietly = TRUE) && inherits(crs1, "crs") && inherits(crs2, "crs")) {
      if (!is.na(crs1) && !is.na(crs2) && crs1 != crs2) {
        warning(sprintf("Coordinate Reference Systems (CRS) of '%s' and '%s' do not match. Distances may be computed across disparate spatial scales.",
                        name1, name2), call. = FALSE)
      }
    }
  }
}

#' Construct Spatial Adjacency Matrix from Spatial Polygons or Neighbor Graphs
#'
#' Constructs a binary contiguity adjacency matrix for areal conformal prediction
#' directly from simple feature (\code{sf}) polygons, \code{spdep} neighbor lists (\code{nb}),
#' spatial weights (\code{listw}), or an existing adjacency matrix. Users do not need to
#' manually construct or loop over adjacency matrices.
#'
#' @param x An object containing spatial contiguity structure: an \code{sf} polygon
#'   or multipolygon data frame, an \code{spdep} \code{"nb"} neighbor list, a
#'   \code{"listw"} spatial weights object, or a square numeric matrix.
#' @param contiguity Type of contiguity graph for \code{sf} polygons: \code{"queen"}
#'   (default; features sharing any boundary point or vertex are neighbors) or
#'   \code{"rook"} (features must share a linear boundary edge).
#'
#' @return A symmetric square binary numeric matrix (\eqn{n \times n}) where entry
#'   \eqn{(i, j) = 1} if unit \eqn{i} and unit \eqn{j} are spatial neighbors, and 0
#'   otherwise. The diagonal is strictly zero.
#'
#' @export
#' @examples
#' # 1. From an spdep neighbor list (pure base R without spdep required)
#' nb_mock <- structure(list(c(2L), c(1L, 3L), c(2L)), class = "nb")
#' adj <- sp_adjacency(nb_mock)
#' print(adj)
#'
#' # 2. From an existing matrix
#' m <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), nrow = 3)
#' sp_adjacency(m)
sp_adjacency <- function(x, contiguity = c("queen", "rook")) {
  contiguity <- match.arg(contiguity)

  # A. sf polygon object
  if (inherits(x, "sf")) {
    if (!requireNamespace("sf", quietly = TRUE)) {
      stop("Package 'sf' is required to compute spatial adjacency from sf objects. Please install it.", call. = FALSE)
    }
    geom <- sf::st_geometry(x)
    g_types <- as.character(sf::st_geometry_type(geom))
    if (!all(g_types %in% c("POLYGON", "MULTIPOLYGON"))) {
      stop("Spatial contiguity requires POLYGON or MULTIPOLYGON geometries in 'x'.", call. = FALSE)
    }
    if (contiguity == "queen") {
      adj_logical <- sf::st_touches(x, sparse = FALSE)
      adj <- adj_logical * 1
    } else {
      # Rook contiguity: linear boundary intersection via DE-9IM "F***1****"
      adj_logical <- sf::st_relate(x, pattern = "F***1****", sparse = FALSE)
      adj <- adj_logical * 1
    }
    diag(adj) <- 0
    return(adj)
  }

  # B. spdep listw object
  if (inherits(x, "listw")) {
    if (!is.null(x$neighbours)) {
      x <- x$neighbours
    } else {
      stop("Provided 'listw' object has no 'neighbours' component.", call. = FALSE)
    }
  }

  # C. spdep nb object (Pure Base-R parsing)
  if (inherits(x, "nb") || (is.list(x) && !is.data.frame(x))) {
    n <- length(x)
    adj <- matrix(0, n, n)
    for (i in seq_len(n)) {
      nbrs <- x[[i]]
      nbrs <- nbrs[nbrs > 0 & nbrs <= n]
      if (length(nbrs) > 0) {
        adj[i, nbrs] <- 1
      }
    }
    diag(adj) <- 0
    reg_id <- attr(x, "region.id")
    if (!is.null(reg_id) && length(reg_id) == n) {
      rownames(adj) <- colnames(adj) <- as.character(reg_id)
    }
    return(adj)
  }

  # D. Existing square matrix
  if (is.matrix(x)) {
    n <- nrow(x)
    if (n != ncol(x)) stop("'adjacency' matrix must be square.", call. = FALSE)
    if (any(x < 0, na.rm = TRUE)) stop("'adjacency' must not contain negative values.", call. = FALSE)
    adj <- (x != 0) * 1
    diag(adj) <- 0
    return(adj)
  }

  stop("Unsupported object type for 'sp_adjacency'. Provide an sf polygon object, spdep 'nb' list, or adjacency matrix.", call. = FALSE)
}

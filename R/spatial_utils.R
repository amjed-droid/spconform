#' Extract Spatial Coordinates from Various R Spatial Formats
#'
#' Standardizes spatial inputs from \code{sf}, \code{sp}, \code{data.frame},
#' or raw \code{matrix} into a numeric coordinate matrix.
#'
#' For a \code{data.frame}, coordinates are taken from \code{coords}
#' if supplied, otherwise from recognised column names
#' (\code{x}/\code{lon}/\code{longitude}/\code{easting} and
#' \code{y}/\code{lat}/\code{latitude}/\code{northing}, case
#' insensitive). If neither applies this is an error: earlier versions
#' silently used \emph{every} column as coordinates, which could pull
#' the response column itself into distances and weights (data
#' leakage). Supply \code{coords} explicitly in that case.
#'
#' @param x A matrix, data.frame, \code{sf} object, or \code{sp} object containing spatial coordinates.
#' @param coords Optional character vector of at least 2 distinct
#'   coordinate column names in \code{data.frame} (e.g.
#'   \code{c("x", "y")}, or three names for a third dimension).
#' @param arg_name Character string naming the argument being processed (for error messages).
#'
#' @return A numeric matrix of spatial coordinates.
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
      all_coords <- sf::st_coordinates(geom)
      if (nrow(all_coords) != length(geom)) {
        stop(sprintf(
          paste0("'%s' geometries do not give one coordinate pair per ",
                 "row (e.g. MULTIPOINT); supply one point per observation."),
          arg_name), call. = FALSE)
      }
      if (any(c("Z", "M") %in% colnames(all_coords))) {
        warning(sprintf(
          "'%s' has Z/M dimensions; only X and Y are used.", arg_name),
          call. = FALSE)
      }
      coords_mat <- all_coords[, c("X", "Y"), drop = FALSE]
    }
    attr(coords_mat, "crs") <- sf::st_crs(x)
    return(coords_mat)
  }

  # 2. sp Spatial objects
  if (inherits(x, "Spatial")) {
    if (!requireNamespace("sp", quietly = TRUE)) {
      stop("Package 'sp' is required to process Spatial objects. Please install it.", call. = FALSE)
    }
    sp_coords <- sp::coordinates(x)
    if (ncol(sp_coords) > 2L) {
      warning(sprintf(
        "'%s' has more than 2 coordinate columns; only the first two are used.",
        arg_name), call. = FALSE)
    }
    coords_mat <- sp_coords[, 1:2, drop = FALSE]
    attr(coords_mat, "crs") <- x@proj4string
    return(coords_mat)
  }

  # 3. data.frame / tibble
  if (is.data.frame(x)) {
    if (!is.null(coords)) {
      if (!is.character(coords) || length(coords) < 2L ||
          anyNA(coords) || anyDuplicated(coords)) {
        stop(paste0("'coords' must be a character vector of at least 2 ",
                    "distinct coordinate column names."), call. = FALSE)
      }
      if (!all(coords %in% names(x))) {
        stop(sprintf("Specified 'coords' columns (%s) not found in '%s'.",
                     paste(coords, collapse = ", "), arg_name), call. = FALSE)
      }
      sel <- x[, coords, drop = FALSE]
    } else {
      # Auto-detect common coordinate column names. Never fall back to
      # "all columns": that can silently include the response itself.
      col_lower <- tolower(names(x))
      c_x <- which(col_lower %in% c("x", "lon", "longitude", "easting", "east", "x_coord"))
      c_y <- which(col_lower %in% c("y", "lat", "latitude", "northing", "north", "y_coord"))
      if (length(c_x) < 1L || length(c_y) < 1L) {
        stop(sprintf(
          paste0("Cannot identify coordinate columns in '%s' (columns: %s). ",
                 "Supply 'coords' naming the coordinate columns, e.g. ",
                 "coords = c(\"x\", \"y\")."),
          arg_name, paste(names(x), collapse = ", ")), call. = FALSE)
      }
      sel <- x[, c(c_x[1], c_y[1]), drop = FALSE]
    }
    if (!all(vapply(sel, is.numeric, logical(1)))) {
      stop(sprintf("Coordinate columns in '%s' must be numeric.", arg_name),
           call. = FALSE)
    }
    return(as.matrix(sel))
  }

  # 4. matrix or vector
  if (!is.numeric(x)) {
    stop(sprintf(
      "'%s' must be a numeric matrix, data.frame, sf, or sp object.",
      arg_name), call. = FALSE)
  }
  if (is.null(dim(x))) {
    if (length(x) < 1L) {
      stop(sprintf("'%s' must not be empty.", arg_name), call. = FALSE)
    }
    coords_mat <- matrix(as.numeric(x), nrow = 1)
  } else {
    coords_mat <- as.matrix(x)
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
#'   otherwise. The diagonal is strictly zero. Asymmetric inputs are
#'   symmetrised by union (an edge listed in either direction counts)
#'   with a warning. For \code{listw} inputs only the neighbour
#'   structure is used; the spatial weights themselves are discarded
#'   (with a warning), because areal weights here come from graph-hop
#'   distance. Missing, non-finite, or negative entries are rejected.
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
    adj <- pmax(adj, t(adj))
    diag(adj) <- 0
    return(adj)
  }

  # B. spdep listw object
  if (inherits(x, "listw")) {
    if (!is.null(x$neighbours)) {
      if (!is.null(x$weights)) {
        warning(paste0("'listw' spatial weights are not used; only the ",
                       "neighbour structure is kept (areal weights come ",
                       "from graph-hop distance)."), call. = FALSE)
      }
      x <- x$neighbours
    } else {
      stop("Provided 'listw' object has no 'neighbours' component.", call. = FALSE)
    }
  }

  # C. spdep nb object (Pure Base-R parsing)
  if (inherits(x, "nb") || (is.list(x) && !is.data.frame(x))) {
    n <- length(x)
    if (n < 1L) stop("Neighbour list 'x' must not be empty.", call. = FALSE)
    adj <- matrix(0, n, n)
    for (i in seq_len(n)) {
      nbrs <- x[[i]]
      # spdep encodes "no neighbours" as a single 0; allow that, but
      # reject missing, fractional, or out-of-range indices instead of
      # silently dropping or truncating them.
      if (!is.numeric(nbrs) || anyNA(nbrs) || any(!is.finite(nbrs)) ||
          any(nbrs != floor(nbrs)) || any(nbrs < 0) || any(nbrs > n)) {
        stop(sprintf(
          "Neighbour indices for unit %d must be integers in [0, %d].",
          i, n), call. = FALSE)
      }
      nbrs <- nbrs[nbrs > 0]
      if (length(nbrs) > 0) {
        adj[i, nbrs] <- 1
      }
    }
    diag(adj) <- 0
    if (!isTRUE(all.equal(adj, t(adj), check.attributes = FALSE))) {
      warning(paste0("Neighbour structure is not symmetric; symmetrising ",
                     "by union (an edge listed in either direction counts)."),
              call. = FALSE)
      adj <- pmax(adj, t(adj))
      diag(adj) <- 0
    }
    reg_id <- attr(x, "region.id")
    if (!is.null(reg_id) && length(reg_id) == n) {
      rownames(adj) <- colnames(adj) <- as.character(reg_id)
    }
    return(adj)
  }

  # D. Existing square matrix
  if (is.matrix(x)) {
    if (!is.numeric(x)) {
      stop("'adjacency' matrix must be numeric.", call. = FALSE)
    }
    n <- nrow(x)
    if (n < 1L || n != ncol(x)) {
      stop("'adjacency' matrix must be square.", call. = FALSE)
    }
    if (anyNA(x) || any(!is.finite(x))) {
      stop("'adjacency' must not contain missing or non-finite values.",
           call. = FALSE)
    }
    if (any(x < 0)) {
      stop("'adjacency' must not contain negative values.", call. = FALSE)
    }
    adj <- (x != 0) * 1
    diag(adj) <- 0
    if (!isTRUE(all.equal(adj, t(adj), check.attributes = FALSE))) {
      warning(paste0("'adjacency' is not symmetric; symmetrising by union ",
                     "(an edge listed in either direction counts)."),
              call. = FALSE)
      adj <- pmax(adj, t(adj))
      diag(adj) <- 0
    }
    if (!is.null(rownames(x)) && !is.null(colnames(x))) {
      rownames(adj) <- rownames(x)
      colnames(adj) <- colnames(x)
    }
    return(adj)
  }

  stop("Unsupported object type for 'sp_adjacency'. Provide an sf polygon object, spdep 'nb' list, or adjacency matrix.", call. = FALSE)
}

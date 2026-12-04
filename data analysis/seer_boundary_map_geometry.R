# Keep the line and point intersections separate so each can have its own layer.
seer_boundary_geometry <- function(county_map, edges) {
  counties <- sf::st_geometry(county_map)
  lines <- vector("list", nrow(edges))
  points <- vector("list", nrow(edges))
  for (edge in seq_len(nrow(edges))) {
    shared <- suppressWarnings(sf::st_intersection(
      sf::st_boundary(counties[edges[edge, 1L]]),
      sf::st_boundary(counties[edges[edge, 2L]])
    ))
    shared <- shared[!sf::st_is_empty(shared)]
    dimension <- sf::st_dimension(shared)
    if (any(dimension == 1L)) {
      lines[[edge]] <- sf::st_union(shared[dimension == 1L])[[1L]]
    } else if (any(dimension == 0L)) {
      points[[edge]] <- sf::st_union(shared[dimension == 0L])[[1L]]
    }
  }
  as_edges <- function(geometries) {
    indices <- which(lengths(geometries) > 0L)
    sf::st_sf(
      edge_index = indices,
      geometry = sf::st_sfc(geometries[indices], crs = sf::st_crs(county_map))
    )
  }
  result <- list(lines = as_edges(lines), points = as_edges(points))
  missing <- nrow(edges) - nrow(result$lines) - nrow(result$points)
  if (missing > 0L) {
    warning("No line or point geometry was found for ", missing, " neighboring county pair(s).")
  }
  result
}

# Keep single contacts at their shared point and separate coincident markers
# within a panel. The SEER map coordinates are longitude and latitude in degrees.
seer_boundary_points <- function(points, panel = NULL) {
  if (!nrow(points)) return(points)
  points <- suppressWarnings(sf::st_cast(points, "POINT"))
  xy <- sf::st_coordinates(points)
  group <- interaction(xy[, 1L], xy[, 2L], if (is.null(panel)) 1L else points[[panel]])
  xy[, 1L] <- xy[, 1L] + ave(xy[, 1L], group, FUN = function(x) {
    0.36 * (seq_along(x) - mean(seq_along(x)))
  })
  sf::st_geometry(points) <- sf::st_sfc(
    lapply(seq_len(nrow(xy)), function(i) sf::st_point(xy[i, 1:2])),
    crs = sf::st_crs(points)
  )
  points
}

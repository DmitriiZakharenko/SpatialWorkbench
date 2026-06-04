# ============================================================================
# spatial_utils.R — Neighbourhood graphs and simple geometry helpers
# ============================================================================
# Kept intentionally small: advanced Moran / LISA / SVG scans were removed
# from the app UI to reduce fragile optional-dependency paths.

#' Build a spatial neighbourhood graph (queen contiguity or k-nearest neighbours)
#'
#' @param coords   data.frame with x, y columns
#' @param method   "knn" or "queen" (distance threshold)
#' @param k        Number of nearest neighbours (for knn)
#' @param d_thresh Distance threshold in pixel units (for queen)
#' @return An `nb` object (spdep)
build_spatial_graph <- function(coords, method = "knn", k = 6, d_thresh = NULL) {
  if (!requireNamespace("spdep", quietly = TRUE)) {
    stop("Package 'spdep' is required for spatial neighbourhood graphs.", call. = FALSE)
  }

  xy <- as.matrix(coords[, c("x", "y")])

  if (method == "knn") {
    nb <- spdep::knn2nb(spdep::knearneigh(xy, k = k))
  } else {
    if (is.null(d_thresh)) {
      nn_dist <- apply(xy, 1, function(p) {
        dists   <- sqrt(rowSums(sweep(xy, 2, p)^2))
        sort(dists)[2]
      })
      d_thresh <- 1.5 * stats::median(nn_dist, na.rm = TRUE)
    }
    nb <- spdep::dnearneigh(xy, d1 = 0, d2 = d_thresh)
  }

  nb
}

#' Compute pairwise spot distances (dense matrix; guarded for large n)
#'
#' @param coords  data.frame with x, y columns
#' @param max_d   Maximum distance to store (NULL = all)
#' @param max_n_full Override max spots for full matrix (default: `APP_CONFIG$max_spots_full_dist`)
#' @return Numeric matrix
spot_distances <- function(coords, max_d = NULL, max_n_full = NULL) {
  n <- nrow(coords)
  max_n <- max_n_full %||% APP_CONFIG$max_spots_full_dist %||% 5000L
  if (n > max_n) {
    stop(
      "spot_distances: full distance matrix is not computed for n > ", max_n,
      " spots (would require ~", format(n * n * 8 / 1e9, digits = 2), " GB). ",
      "Use k-neighbour methods instead.",
      call. = FALSE
    )
  }
  xy  <- as.matrix(coords[, c("x", "y")])
  d   <- as.matrix(stats::dist(xy))
  if (!is.null(max_d)) {
    d[d > max_d] <- 0
    d <- Matrix::Matrix(d, sparse = TRUE)
  }
  d
}

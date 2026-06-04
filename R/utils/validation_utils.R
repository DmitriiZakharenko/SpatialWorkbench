# ============================================================================
# validation_utils.R — Shared checks for analysis prerequisites
# ============================================================================

#' Return TRUE if object has spatial coordinates
#' @param obj Internal spatial list
#' @noRd
has_spatial_coords <- function(obj) {
  !is.null(obj) && !is.null(obj$coords) && nrow(obj$coords) > 0
}

#' Validate coords for spatial modules; returns character error or NULL
#' @noRd
validate_coords <- function(obj, notify = TRUE) {
  if (is.null(obj)) {
    msg <- "No dataset loaded."
    if (notify) shiny::showNotification(msg, type = "error")
    return(msg)
  }
  if (!has_spatial_coords(obj)) {
    msg <- "Spatial coordinates are required. Upload tissue_positions CSV or load a dataset with embedded coordinates."
    if (notify) shiny::showNotification(msg, type = "warning", duration = 8)
    return(msg)
  }
  NULL
}

#' Ensure cluster assignments exist (metadata column or reactive)
#' @noRd
validate_clusters <- function(obj, notify = TRUE) {
  err <- validate_coords(obj, notify = FALSE)
  if (!is.null(err)) return(err)
  if (!"cluster" %in% names(obj$metadata)) {
    msg <- "No cluster column in metadata. Run clustering first."
    if (notify) shiny::showNotification(msg, type = "warning")
    return(msg)
  }
  NULL
}

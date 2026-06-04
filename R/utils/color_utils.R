# ============================================================================
# color_utils.R — Colour palette helpers for spatial visualizations
# ============================================================================

#' Build a continuous colour scale for gene expression
#'
#' @param palette Name of the palette (matches APP_CONFIG$continuous_palettes)
#' @param n       Number of discrete steps (for legend breaks)
#' @param reverse Reverse direction?
#' @return A named list with `colors` (character vector) and `plotly_scale`
make_continuous_scale <- function(palette = "Viridis", n = 256, reverse = FALSE) {

  pal_fn <- switch(
    palette,
    "Viridis"  = function(n) viridis::viridis(n),
    "Magma"    = function(n) viridis::magma(n),
    "Plasma"   = function(n) viridis::plasma(n),
    "Inferno"  = function(n) viridis::inferno(n),
    "Cividis"  = function(n) viridis::cividis(n),
    "RdBu"     = function(n) grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(n),
    "RdYlBu"   = function(n) grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdYlBu")))(n),
    "PuOr"     = function(n) grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "PuOr")))(n),
    "PRGn"     = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(11, "PRGn"))(n),
    "Spectral" = function(n) grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "Spectral")))(n),
    "Blues"    = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Blues"))(n),
    "Reds"     = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Reds"))(n),
    "Greens"   = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Greens"))(n),
    "YlOrRd"   = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "YlOrRd"))(n),
    "BuPu"     = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "BuPu"))(n),
    "Greys"    = function(n) grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Greys"))(n),
    function(n) viridis::viridis(n)  # default fallback
  )

  cols <- pal_fn(n)
  if (reverse) cols <- rev(cols)

  # Build plotly-compatible colorscale (list of [position, colour] pairs)
  positions <- seq(0, 1, length.out = n)
  plotly_scale <- mapply(
    function(p, c) list(p, c),
    positions, cols,
    SIMPLIFY = FALSE
  )

  list(colors = cols, plotly_scale = plotly_scale)
}

#' Build a discrete colour palette for categorical variables (clusters, cell types…)
#'
#' @param n       Number of categories
#' @param palette Named palette or "Custom"
#' @return Named character vector of hex colour codes
make_discrete_palette <- function(n, palette = "Set2") {
  if (palette == "Tableau10") {
    base <- c(
      "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
      "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"
    )
    return(rep_len(base, n))
  }

  if (palette %in% rownames(RColorBrewer::brewer.pal.info)) {
    max_n <- RColorBrewer::brewer.pal.info[palette, "maxcolors"]
    if (n <= max_n) {
      return(RColorBrewer::brewer.pal(max(3, n), palette)[seq_len(n)])
    } else {
      return(grDevices::colorRampPalette(
        RColorBrewer::brewer.pal(max_n, palette)
      )(n))
    }
  }

  # Generic fallback using hcl palettes
  grDevices::hcl.colors(n, palette = "Dark 3")
}

#' Map a numeric vector to hex colours using a continuous palette
#'
#' @param x       Numeric vector
#' @param palette Palette name
#' @param na_col  Colour to use for NA values
#' @return Character vector of hex colours, same length as x
map_to_colors <- function(x, palette = "Viridis", na_col = "#CCCCCC") {
  scale <- make_continuous_scale(palette, n = 256)
  rng   <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) {
    idx <- rep(128L, length(x))
  } else {
    idx <- as.integer((x - rng[1]) / diff(rng) * 255) + 1L
    idx <- pmax(1L, pmin(256L, idx))
  }
  out        <- scale$colors[idx]
  out[is.na(x)] <- na_col
  out
}

#' Create a colour-bar legend as an HTML snippet for display in sidebars
#'
#' @param palette Palette name
#' @param lo      Low-end label
#' @param hi      High-end label
#' @return An htmltools::tags object
colorbar_legend_html <- function(palette = "Viridis", lo = "Low", hi = "High") {
  cols  <- make_continuous_scale(palette, n = 100)$colors
  stops <- paste(sprintf("%s %.0f%%", cols, seq(0, 100, length.out = 100)), collapse = ", ")

  htmltools::tags$div(
    class = "colorbar-legend d-flex align-items-center gap-2 my-2",
    htmltools::tags$span(class = "text-muted small", lo),
    htmltools::tags$div(
      style = glue::glue(
        "background: linear-gradient(to right, {stops});",
        "height: 12px; flex: 1; border-radius: 4px;"
      )
    ),
    htmltools::tags$span(class = "text-muted small", hi)
  )
}

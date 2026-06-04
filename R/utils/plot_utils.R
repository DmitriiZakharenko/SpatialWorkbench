# ============================================================================
# plot_utils.R — Publication-quality ggplot2 and plotly helpers
# ============================================================================

#' Base ggplot2 theme for all spatial transcriptomics figures
#'
#' @param base_size  Base font size
#' @param legend_pos Legend position
#' @return ggplot2 theme object
theme_spatial <- function(base_size = 12, legend_pos = "right") {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      # Text
      plot.title       = ggplot2::element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle    = ggplot2::element_text(colour = "#555555", size = base_size - 1, hjust = 0),
      plot.caption     = ggplot2::element_text(colour = "#888888", size = base_size - 3, hjust = 1),
      axis.title       = ggplot2::element_text(size = base_size - 1, face = "bold"),
      axis.text        = ggplot2::element_text(size = base_size - 2),
      strip.text       = ggplot2::element_text(face = "bold", size = base_size - 1),
      # Legend
      legend.position  = legend_pos,
      legend.title     = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.text      = ggplot2::element_text(size = base_size - 2),
      legend.key.size  = ggplot2::unit(0.9, "lines"),
      # Grid / panel
      panel.grid.major = ggplot2::element_line(colour = "#EEEEEE"),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border     = ggplot2::element_blank(),
      # Margins
      plot.margin      = ggplot2::margin(10, 14, 8, 10)
    )
}

#' Subsample spatial points for faster rendering (deterministic seed)
#'
#' @param coords data.frame with rownames (barcodes)
#' @param values Named vector aligned to \code{rownames(coords)}
#' @keywords internal
downsample_spatial_points <- function(coords, values, max_n, seed = 42L) {
  n <- nrow(coords)
  if (n <= max_n) {
    return(list(coords = coords, values = values, downsampled = FALSE, n_original = n))
  }
  set.seed(as.integer(seed))
  keep <- sample.int(n, max_n)
  rn <- rownames(coords)[keep]
  coords_sub <- coords[keep, , drop = FALSE]
  rownames(coords_sub) <- rn
  if (is.null(names(values))) {
    vals_sub <- unname(values)[keep]
    names(vals_sub) <- rn
  } else {
    vals_sub <- values[rn]
  }
  list(coords = coords_sub, values = vals_sub, downsampled = TRUE, n_original = n)
}

#' Spatial scatter plot of gene expression or metadata over tissue coordinates
#'
#' @param coords    data.frame with x, y (and optionally barcode)
#' @param values    Named numeric vector matching coord rownames
#' @param title     Plot title
#' @param value_lab Colour-bar label
#' @param palette   Colour palette name (from APP_CONFIG$continuous_palettes)
#' @param pt_size   Point size
#' @param pt_alpha  Point alpha
#' @param reverse   Reverse colour scale?
#' @param coord_flip  Flip x/y axes (some platforms use row/col orientations)
#' @return ggplot object
plot_spatial_expression <- function(
    coords,
    values,
    title      = NULL,
    value_lab  = "Expression",
    palette    = "Viridis",
    pt_size    = 1.5,
    pt_alpha   = 0.85,
    reverse    = FALSE,
    coord_flip = FALSE
) {
  df <- coords
  df$barcode <- rownames(df)
  df$value <- values[rownames(df)]

  colors <- make_continuous_scale(palette, n = 256, reverse = reverse)$colors

  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, colour = value, key = barcode)) +
    ggplot2::geom_point(size = pt_size, alpha = pt_alpha, shape = 16) +
    ggplot2::scale_colour_gradientn(
      colours  = colors,
      name     = value_lab,
      na.value = "#CCCCCC"
    ) +
    ggplot2::labs(title = title) +
    ggplot2::coord_fixed() +
    theme_spatial() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text  = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )

  if (coord_flip) p <- p + ggplot2::scale_y_reverse()

  p
}

#' Spatial scatter plot of categorical labels (clusters, cell types)
#'
#' @param coords    data.frame with x, y
#' @param labels    Named character/factor vector of group labels
#' @param title     Plot title
#' @param palette   Discrete palette name
#' @param pt_size   Point size
#' @param pt_alpha  Point alpha
#' @return ggplot object
plot_spatial_categories <- function(
    coords,
    labels,
    title    = NULL,
    palette  = "Set2",
    pt_size  = 1.5,
    pt_alpha = 0.85
) {
  df         <- coords
  df$barcode <- rownames(df)
  df$label   <- as.character(labels[rownames(df)])
  lvls       <- sort(unique(df$label))
  df$label   <- factor(df$label, levels = lvls)
  cols       <- make_discrete_palette(length(lvls), palette)
  names(cols) <- lvls

  ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, colour = label, key = barcode)) +
    ggplot2::geom_point(size = pt_size, alpha = pt_alpha, shape = 16) +
    ggplot2::scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    ggplot2::labs(title = title) +
    ggplot2::coord_fixed() +
    theme_spatial() +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 3, alpha = 1),
      ncol = 1
    )) +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text  = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}

#' Multi-gene facet grid (up to 6 genes side-by-side)
#'
#' @param coords  data.frame with x, y
#' @param expr_df data.frame: rows = spots, columns = genes
#' @param palette Colour palette
#' @param ncol    Number of facet columns
#' @return patchwork ggplot object
plot_multi_gene_grid <- function(coords, expr_df, palette = "Viridis", ncol = 3) {
  genes <- colnames(expr_df)
  if (length(genes) > APP_CONFIG$max_genes_multiplot) {
    genes <- genes[seq_len(APP_CONFIG$max_genes_multiplot)]
    warning(glue::glue("Only first {APP_CONFIG$max_genes_multiplot} genes shown."))
  }

  plots <- lapply(genes, function(g) {
    vals <- expr_df[[g]]
    names(vals) <- rownames(expr_df)
    plot_spatial_expression(
      coords    = coords,
      values    = vals,
      title     = g,
      value_lab = "log(norm)",
      palette   = palette,
      pt_size   = 0.9
    )
  })

  patchwork::wrap_plots(plots, ncol = ncol) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "right")
}

#' Violin + jitter plot for gene expression per group
#'
#' @param expr_vec  Named numeric vector of expression values
#' @param groups    Named character vector of group labels
#' @param gene_name Gene label for y-axis
#' @param palette   Discrete palette name
#' @return ggplot object
plot_violin <- function(expr_vec, groups, gene_name = "Gene", palette = "Set2") {
  # groups may be a named or unnamed vector; align by position if names absent
  grp_vec <- if (!is.null(names(groups))) {
    as.character(groups[names(expr_vec)])
  } else {
    as.character(groups)
  }
  grp_vec[is.na(grp_vec)] <- "Unknown"

  lvls <- sort(unique(grp_vec))
  cols <- make_discrete_palette(length(lvls), palette)
  names(cols) <- lvls

  # factor is required for ggplotly's geom_violin converter
  df <- data.frame(
    expr  = as.numeric(expr_vec),
    group = factor(grp_vec, levels = lvls)
  )

  ggplot2::ggplot(df, ggplot2::aes(x = group, y = expr, fill = group)) +
    ggplot2::geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
    ggplot2::geom_jitter(width = 0.15, size = 0.4, alpha = 0.3, colour = "#333333") +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::labs(x = NULL, y = glue::glue("log(norm) {gene_name}")) +
    theme_spatial()
}

#' UMAP / tSNE embedding scatter coloured by expression or metadata
#'
#' @param embedding  data.frame with UMAP_1, UMAP_2 (or similar)
#' @param colour_by  Named numeric or character vector (one value per cell)
#' @param is_discrete  Whether colour_by is categorical
#' @param title      Plot title
#' @param palette    Palette name
#' @return ggplot object
plot_embedding <- function(
    embedding,
    colour_by,
    is_discrete = FALSE,
    title       = "UMAP",
    palette     = "Viridis"
) {
  dims <- colnames(embedding)[1:2]
  df   <- embedding[, 1:2]
  colnames(df) <- c("dim1", "dim2")
  df$colour <- colour_by[rownames(df)]

  if (is_discrete) {
    lvls <- sort(unique(df$colour))
    cols <- make_discrete_palette(length(lvls), palette)
    names(cols) <- lvls
    aes_map <- ggplot2::aes(x = dim1, y = dim2, colour = factor(colour))
    scale   <- ggplot2::scale_colour_manual(values = cols, name = NULL)
  } else {
    aes_map <- ggplot2::aes(x = dim1, y = dim2, colour = as.numeric(colour))
    colors  <- make_continuous_scale(palette, 256)$colors
    scale   <- ggplot2::scale_colour_gradientn(colours = colors, name = NULL, na.value = "#CCCCCC")
  }

  ggplot2::ggplot(df, aes_map) +
    ggplot2::geom_point(size = 0.6, alpha = 0.7, shape = 16) +
    scale +
    ggplot2::labs(title = title, x = dims[1], y = dims[2]) +
    ggplot2::coord_fixed() +
    theme_spatial()
}

#' Volcano plot for differential expression results
#'
#' @param de_df  data.frame with columns: gene, log2FC, p_adj (and optionally avg_expr)
#' @param fc_cutoff   Fold-change cutoff (absolute log2FC)
#' @param p_cutoff    Adjusted p-value cutoff
#' @param top_n       Number of top genes to label
#' @return ggplot object
plot_volcano <- function(de_df, fc_cutoff = 1, p_cutoff = 0.05, top_n = 20) {
  df         <- de_df
  df$neg_log_p <- -log10(pmax(df$p_adj, 1e-300))
  df$status    <- dplyr::case_when(
    df$p_adj < p_cutoff & df$log2FC >  fc_cutoff ~ "Up",
    df$p_adj < p_cutoff & df$log2FC < -fc_cutoff ~ "Down",
    TRUE ~ "NS"
  )

  col_map <- c("Up" = "#E74C3C", "Down" = "#2C7BB6", "NS" = "#CCCCCC")

  top_genes <- dplyr::bind_rows(
    dplyr::slice_max(df[df$status == "Up",  ], order_by = neg_log_p, n = top_n %/% 2),
    dplyr::slice_max(df[df$status == "Down",], order_by = neg_log_p, n = top_n %/% 2)
  )

  ggplot2::ggplot(df, ggplot2::aes(x = log2FC, y = neg_log_p, colour = status)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.6) +
    ggplot2::scale_colour_manual(values = col_map, name = NULL) +
    ggplot2::geom_vline(xintercept = c(-fc_cutoff, fc_cutoff), linetype = "dashed", colour = "#999999") +
    ggplot2::geom_hline(yintercept = -log10(p_cutoff),          linetype = "dashed", colour = "#999999") +
    ggrepel::geom_text_repel(
      data         = top_genes,
      ggplot2::aes(label = gene),
      size         = 3,
      max.overlaps = 30,
      box.padding  = 0.3
    ) +
    ggplot2::labs(
      x     = expression(log[2]~"Fold Change"),
      y     = expression(-log[10]~"(adjusted p)"),
      title = "Differential Expression"
    ) +
    theme_spatial()
}

#' Heatmap of top DE genes across clusters using ComplexHeatmap or ggplot2 fallback
#'
#' @param expr_mat  Matrix (genes × spots) of normalised expression
#' @param clusters  Named character vector of cluster assignments per spot
#' @param genes     Genes to include (rows)
#' @param palette   Colour palette
#' @return ggplot object (tile heatmap)
plot_expression_heatmap <- function(expr_mat, clusters, genes, palette = "Viridis") {
  # Pseudo-bulk: average per cluster
  cts <- sort(unique(clusters))
  pb  <- sapply(cts, function(ct) {
    spots <- names(clusters)[clusters == ct]
    spots <- intersect(spots, colnames(expr_mat))
    if (length(spots) == 0) return(rep(NA_real_, length(genes)))
    Matrix::rowMeans(expr_mat[genes, spots, drop = FALSE])
  })
  colnames(pb) <- cts

  # Z-score across clusters per gene
  pb_z <- t(scale(t(pb)))

  df_long <- reshape2::melt(pb_z, varnames = c("gene", "cluster"), value.name = "z")

  colors <- make_continuous_scale(palette, 256)$colors

  ggplot2::ggplot(df_long, ggplot2::aes(x = factor(cluster), y = gene, fill = z)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradientn(colours = colors, name = "Z-score", na.value = "#CCCCCC") +
    ggplot2::labs(x = "Cluster", y = NULL, title = "Expression Heatmap") +
    theme_spatial() +
    ggplot2::theme(
      axis.text.y     = ggplot2::element_text(size = 8),
      panel.grid      = ggplot2::element_blank(),
      legend.position = "right"
    )
}

#' Convert a ggplot2 figure to an interactive plotly object
#'
#' @param p    ggplot object
#' @param tooltip  Aesthetic to use for hover tooltip
#' @param source Optional Shiny `event_data(..., source = )` id (e.g. same as `plotlyOutput` id)
#' @return plotly object
#' Build a RasterLayer or RasterBrick for leaflet::addRasterImage from a PNG/JPEG file.
#' Reading via \code{png}/\code{jpeg} avoids \code{raster::brick(file)} failures on RGB PNGs
#' (e.g. "Don't know how to get path data from object of class RasterBrick" in some stacks).
#' @param path File path to image
#' @return RasterLayer, RasterBrick, or NULL if unsupported
histology_brick_for_leaflet <- function(path) {
  if (!file.exists(path)) return(NULL)
  ext <- tolower(tools::file_ext(path))
  crs_ch <- "+proj=longlat +datum=WGS84"
  flip_rows <- function(m) m[nrow(m):1, , drop = FALSE]

  if (ext == "png" && requireNamespace("png", quietly = TRUE)) {
    arr <- png::readPNG(path, native = FALSE)
    d <- dim(arr)
    if (length(d) == 2L) {
      m <- flip_rows(arr)
      return(raster::raster(m, xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch))
    }
    if (length(d) == 3L && d[3L] >= 3L) {
      r1 <- raster::raster(flip_rows(arr[, , 1]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      r2 <- raster::raster(flip_rows(arr[, , 2]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      r3 <- raster::raster(flip_rows(arr[, , 3]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      return(raster::brick(r1, r2, r3))
    }
  }
  if (ext %in% c("jpg", "jpeg") && requireNamespace("jpeg", quietly = TRUE)) {
    arr <- jpeg::readJPEG(path, native = FALSE)
    d <- dim(arr)
    if (length(d) == 2L) {
      return(raster::raster(flip_rows(arr), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch))
    }
    if (length(d) == 3L && d[3L] >= 3L) {
      r1 <- raster::raster(flip_rows(arr[, , 1]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      r2 <- raster::raster(flip_rows(arr[, , 2]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      r3 <- raster::raster(flip_rows(arr[, , 3]), xmn = 0, xmx = 1, ymn = 0, ymx = 1, crs = crs_ch)
      return(raster::brick(r1, r2, r3))
    }
  }
  NULL
}

gg_to_plotly <- function(p, tooltip = "all", source = NULL) {
  ly <- if (is.null(source)) {
    plotly::ggplotly(p, tooltip = tooltip)
  } else {
    plotly::ggplotly(p, tooltip = tooltip, source = source)
  }
  ly |>
    plotly::layout(
      font    = list(family = "Inter, sans-serif"),
      margin  = list(l = 50, r = 30, b = 50, t = 50),
      hoverlabel = list(
        bgcolor   = "white",
        font      = list(family = "Inter", size = 12),
        bordercolor = "#CCCCCC"
      )
    ) |>
    plotly::config(
      displaylogo      = FALSE,
      modeBarButtonsToRemove = c("sendDataToCloud", "autoScale2d", "resetScale2d"),
      toImageButtonOptions = list(format = "svg", scale = 2)
    )
}

# ============================================================================
# bioc_loaders.R — Seurat / SpatialExperiment converters (Bioconductor)
# Not bundled on shinyapps.io; sourced locally when this file is present.
# ============================================================================

#' Convert a Seurat object (v4 or v5) to internal format
seurat_to_internal <- function(seu) {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("SeuratObject package required.", call. = FALSE)
  }

  assays <- tryCatch(SeuratObject::Assays(seu), error = function(e) character(0))
  if (length(assays) == 0) {
    stop("Seurat object has no assays.", call. = FALSE)
  }

  default_assay <- tryCatch(SeuratObject::DefaultAssay(seu), error = function(e) assays[1])
  if (!default_assay %in% assays) {
    stop(
      "DefaultAssay('", default_assay, "') is not among Assays: ",
      paste(assays, collapse = ", "),
      ". Set a valid DefaultAssay() before export.",
      call. = FALSE
    )
  }

  counts <- tryCatch(
    SeuratObject::GetAssayData(seu, assay = default_assay, layer = "counts"),
    error = function(e) {
      tryCatch(
        SeuratObject::GetAssayData(seu, assay = default_assay, slot = "counts"),
        error = function(e2) {
          stop(
            "Could not read counts from Seurat (tried layer='counts' and slot='counts'): ",
            conditionMessage(e2),
            call. = FALSE
          )
        }
      )
    }
  )

  if (length(counts) == 0) {
    stop("Seurat counts matrix is empty for assay '", default_assay, "'.", call. = FALSE)
  }
  if (ncol(counts) != ncol(seu)) {
    stop(
      "Counts columns (", ncol(counts), ") != ncol(seu) (", ncol(seu),
      "). Merged or multi-layer objects may need JoinLayers() or assay subsetting.",
      call. = FALSE
    )
  }
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    stop("Seurat counts matrix must have rownames (genes) and colnames (cells).", call. = FALSE)
  }

  meta <- seu@meta.data

  coords <- tryCatch({
    imgs <- SeuratObject::Images(seu)
    if (length(imgs) == 0) return(NULL)
    img_name <- imgs[1]
    pos <- seu@images[[img_name]]@coordinates
    data.frame(
      barcode   = rownames(pos),
      x         = pos[, "imagecol"],
      y         = pos[, "imagerow"],
      row.names = rownames(pos)
    )
  }, error = function(e) NULL)

  embeddings <- list()
  for (dr in names(seu@reductions)) {
    emb <- seu@reductions[[dr]]@cell.embeddings
    embeddings[[dr]] <- emb
  }

  list(
    counts       = counts,
    metadata     = meta,
    genes        = data.frame(gene_name = rownames(counts), row.names = rownames(counts)),
    coords       = coords,
    embeddings   = embeddings,
    images       = list(),
    tech         = "Seurat",
    source       = "RDS/Seurat",
    seurat_assay = default_assay
  )
}

#' Convert a SpatialExperiment object to internal format
spe_to_internal <- function(spe) {
  if (!requireNamespace("SpatialExperiment", quietly = TRUE)) {
    stop("SpatialExperiment required.", call. = FALSE)
  }
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("SummarizedExperiment required.", call. = FALSE)
  }
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("SingleCellExperiment required.", call. = FALSE)
  }

  counts <- SummarizedExperiment::assay(spe, "counts")
  meta   <- as.data.frame(SummarizedExperiment::colData(spe))
  sp_loc <- SpatialExperiment::spatialCoords(spe)

  coords <- data.frame(
    barcode   = colnames(spe),
    x         = sp_loc[, 1],
    y         = sp_loc[, 2],
    row.names = colnames(spe)
  )

  list(
    counts   = counts,
    metadata = meta,
    genes    = data.frame(gene_name = rownames(spe), row.names = rownames(spe)),
    coords   = coords,
    images   = list(),
    tech     = "SpatialExperiment",
    source   = "RDS/SPE"
  )
}

# ============================================================================
# data_utils.R — Data loading, parsing, and validation helpers
# ============================================================================

#' Validate an uploaded file and return a structured error/info list
#'
#' @param path   File path (from shiny fileInput)
#' @param name   Original filename
#' @param size   File size in bytes
#' @return List with `valid` (logical), `format` (string), `message` (string)
validate_upload <- function(path, name, size) {
  ext <- tolower(tools::file_ext(name))

  allowed <- c("h5", "h5ad", "rds", "loom", "csv", "tsv", "mtx", "zarr")
  if (!ext %in% allowed) {
    return(list(
      valid   = FALSE,
      format  = ext,
      message = glue::glue("Unsupported file type '.{ext}'. Accepted: {paste(allowed, collapse=', ')}")
    ))
  }

  max_bytes <- APP_CONFIG$max_upload_mb * 1024^2
  if (size > max_bytes) {
    return(list(
      valid   = FALSE,
      format  = ext,
      message = glue::glue(
        "File size ({round(size/1024^2, 1)} MB) exceeds the {APP_CONFIG$max_upload_mb} MB limit."
      )
    ))
  }

  list(valid = TRUE, format = ext, message = "File accepted.")
}

#' Load a spatial transcriptomics object from a file path
#'
#' Supports: .rds (Seurat v5 / SpatialExperiment), .h5 (10x HDF5),
#'           .h5ad (AnnData via anndata package), .csv/.tsv, .mtx
#'
#' @param path   Path to input file
#' @param format File extension (lowercase, no dot)
#' @param ...    Additional arguments passed to format-specific loaders
#' @return A normalised `SpatialData` list (see `normalise_spatial_object`)
load_spatial_object <- function(path, format, ...) {
  obj <- switch(
    format,

    "rds" = {
      raw <- readRDS(path)
      if (inherits(raw, c("Seurat", "SeuratObject"))) {
        if (!exists("seurat_to_internal", mode = "function", inherits = FALSE)) {
          stop(
            "Seurat .rds upload requires Bioconductor (SeuratObject), available locally only. ",
            "On shinyapps.io use Demo .h5 or upload CSV/MTX with coordinates.",
            call. = FALSE
          )
        }
        seurat_to_internal(raw)
      } else if (inherits(raw, "SpatialExperiment")) {
        if (!exists("spe_to_internal", mode = "function", inherits = FALSE)) {
          stop(
            "SpatialExperiment .rds requires Bioconductor, available locally only. ",
            "On shinyapps.io use Demo .h5 or upload CSV/MTX with coordinates.",
            call. = FALSE
          )
        }
        spe_to_internal(raw)
      } else {
        stop("RDS file must contain a Seurat or SpatialExperiment object.")
      }
    },

    "h5" = load_10x_h5(path, ...),

    "h5ad" = {
      if (!requireNamespace("anndata", quietly = TRUE)) {
        stop("Package 'anndata' is required to load .h5ad files. Install via: install.packages('anndata')")
      }
      ad <- anndata::read_h5ad(path)
      anndata_to_internal(ad)
    },

    "csv"  = load_matrix_file(path, sep = ","),
    "tsv"  = load_matrix_file(path, sep = "\t"),

    "mtx"  = load_mtx_dir(path, ...),

    stop(glue::glue("Loader not implemented for format: {format}"))
  )

  obj
}

#' Load a 10x Genomics HDF5 feature-barcode matrix
#'
#' @param path  Path to .h5 file
#' @param ... ignored
#' @return Normalised internal list
load_10x_h5 <- function(path, ...) {
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Package 'hdf5r' is required to load .h5 files.")
  }

  h5 <- hdf5r::H5File$new(path, mode = "r")
  on.exit(h5$close_all())

  # Support both v2 (matrix/) and v3 (filtered_feature_bc_matrix/) layouts
  root_key <- if ("matrix" %in% names(h5)) "matrix" else "filtered_feature_bc_matrix"
  if (!root_key %in% names(h5)) stop("Could not find count matrix in HDF5 file.")

  grp       <- h5[[root_key]]
  barcodes  <- grp[["barcodes"]][]
  features  <- grp[["features"]][["name"]][]
  data      <- grp[["data"]][]
  indices   <- grp[["indices"]][]
  indptr    <- grp[["indptr"]][]
  shape     <- grp[["shape"]][]

  if (any(duplicated(features))) {
    features <- make.unique(features, sep = "_dup")
  }

  counts <- Matrix::sparseMatrix(
    i    = indices + 1L,
    p    = indptr,
    x    = as.numeric(data),
    dims = shape,
    dimnames = list(features, barcodes)
  )

  list(
    counts   = counts,
    metadata = data.frame(barcode = barcodes, row.names = barcodes),
    genes    = data.frame(gene_name = features, row.names = features),
    coords   = NULL,
    images   = list(),
    tech     = "10x Visium",
    source   = "HDF5"
  )
}

#' Load a dense count matrix from CSV or TSV
load_matrix_file <- function(path, sep = ",") {
  mat <- data.table::fread(path, sep = sep, header = TRUE)
  rn  <- mat[[1]]
  mat <- mat[, -1, with = FALSE]
  mat <- as.matrix(mat)
  rownames(mat) <- rn

  counts <- Matrix::Matrix(mat, sparse = TRUE)

  list(
    counts   = counts,
    metadata = data.frame(barcode = colnames(counts), row.names = colnames(counts)),
    genes    = data.frame(gene_name = rownames(counts), row.names = rownames(counts)),
    coords   = NULL,
    images   = list(),
    tech     = "Unknown",
    source   = "Matrix"
  )
}

#' Load 10x MEX (Market Exchange Format) directory
#'
#' @param path  Path to directory containing matrix.mtx.gz, barcodes.tsv.gz, features.tsv.gz
load_mtx_dir <- function(path, ...) {
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Package 'Matrix' required.")

  mtx_file  <- list.files(path, pattern = "matrix\\.mtx", full.names = TRUE, recursive = TRUE)[1]
  bc_file   <- list.files(path, pattern = "barcodes\\.tsv", full.names = TRUE, recursive = TRUE)[1]
  feat_file <- list.files(path, pattern = "features\\.tsv|genes\\.tsv", full.names = TRUE, recursive = TRUE)[1]

  if (any(is.na(c(mtx_file, bc_file, feat_file)))) {
    stop("MEX directory must contain matrix.mtx(.gz), barcodes.tsv(.gz), and features.tsv(.gz).")
  }

  counts    <- Matrix::readMM(mtx_file)
  barcodes  <- readLines(bc_file)
  features  <- read.table(feat_file, sep = "\t", header = FALSE, stringsAsFactors = FALSE)$V2

  dimnames(counts) <- list(features, barcodes)

  list(
    counts   = Matrix::Matrix(counts, sparse = TRUE),
    metadata = data.frame(barcode = barcodes, row.names = barcodes),
    genes    = data.frame(gene_name = features, row.names = features),
    coords   = NULL,
    images   = list(),
    tech     = "10x Visium",
    source   = "MEX"
  )
}

# Seurat / SPE converters live in bioc_loaders.R (local + full install only).

# ── Coordinate helpers ─────────────────────────────────────────────────────────

#' Load spatial barcode coordinates from a Space Ranger output CSV
#'
#' @param path Path to tissue_positions_list.csv or tissue_positions.csv
#' @return data.frame with columns: barcode, x, y, in_tissue
load_visium_positions <- function(path) {
  # Handle both legacy (no header) and modern (with header) formats
  header_line <- readLines(path, n = 1)
  has_header  <- grepl("barcode", header_line, ignore.case = TRUE)

  df <- utils::read.csv(path, header = has_header, stringsAsFactors = FALSE)

  if (!has_header) {
    colnames(df) <- c("barcode", "in_tissue", "array_row", "array_col", "imagerow", "imagecol")
  }

  df <- df[df$in_tissue == 1, ]

  data.frame(
    barcode   = df$barcode,
    x         = df$imagecol,
    y         = df$imagerow,
    array_row = df$array_row,
    array_col = df$array_col,
    row.names = df$barcode,
    stringsAsFactors = FALSE
  )
}

# ── Gene expression helpers ────────────────────────────────────────────────────

#' Retrieve normalised (log1p) expression for one or more genes
#'
#' @param obj     Internal spatial object
#' @param genes   Character vector of gene names
#' @param norm    Normalisation: "log1p", "raw", "zscore"
#' @return data.frame with barcode rows and one column per gene
get_gene_expression <- function(obj, genes, norm = "log1p") {
  genes   <- intersect(genes, rownames(obj$counts))
  if (length(genes) == 0) return(NULL)

  mat     <- obj$counts[genes, , drop = FALSE]

  if (norm == "log1p") {
    cs  <- Matrix::colSums(obj$counts)
    sf  <- median(cs) / cs
    mat <- Matrix::t(Matrix::t(mat) * sf)
    mat <- log1p(mat)
  } else if (norm == "zscore") {
    mat <- t(scale(t(as.matrix(mat))))
  }

  df <- as.data.frame(t(as.matrix(mat)))
  colnames(df) <- genes
  rownames(df) <- colnames(mat)
  df
}

#' Pick mitochondrial gene regex from species key or auto-detect
#'
#' @param species One of \code{auto}, \code{human}, \code{mouse}, keys in \code{APP_CONFIG$mt_gene_patterns}
#' @param gene_names Character vector of gene symbols
#' @return List with pattern, species_used, n_mt_genes
resolve_mt_pattern <- function(species = "auto", gene_names) {
  keys <- names(APP_CONFIG$mt_gene_patterns)
  if (!species %in% c("auto", keys)) {
    species <- "auto"
  }
  if (species != "auto") {
    pat <- APP_CONFIG$mt_gene_patterns[[species]]
    n <- sum(grepl(pat, gene_names, perl = TRUE))
    return(list(pattern = pat, species_used = species, n_mt_genes = n))
  }
  best_n <- -1L
  best_nm <- "human"
  for (nm in keys) {
    if (nm == "custom") next
    pat <- APP_CONFIG$mt_gene_patterns[[nm]]
    n <- sum(grepl(pat, gene_names, perl = TRUE))
    if (n > best_n) {
      best_n <- n
      best_nm <- nm
    }
  }
  list(
    pattern = APP_CONFIG$mt_gene_patterns[[best_nm]],
    species_used = best_nm,
    n_mt_genes = best_n
  )
}

#' Compute per-spot library size, log-library size, and mitochondrial fraction
#'
#' @param obj Spatial object list
#' @param species \code{auto} or a key from \code{APP_CONFIG$mt_gene_patterns}
#' @param mt_pattern Optional explicit regex (overrides species)
#' @return data.frame; attribute \code{mt_qc_info} lists pattern used and gene count
compute_qc_metrics <- function(obj, species = NULL, mt_pattern = NULL) {
  counts  <- obj$counts
  cs      <- Matrix::colSums(counts)
  genes_n <- Matrix::colSums(counts > 0)
  gn      <- rownames(counts)

  if (is.null(species)) {
    species <- obj$qc_species %||% APP_CONFIG$qc_species_default
  }

  if (is.null(mt_pattern)) {
    mt_info <- resolve_mt_pattern(species, gn)
    mt_pattern <- mt_info$pattern
  } else {
    mt_info <- list(
      pattern = mt_pattern,
      species_used = "custom",
      n_mt_genes = sum(grepl(mt_pattern, gn, perl = TRUE))
    )
  }

  mt_genes   <- grepl(mt_pattern, gn, perl = TRUE)
  mt_counts  <- Matrix::colSums(counts[mt_genes, , drop = FALSE])
  mt_frac    <- mt_counts / pmax(cs, 1)

  qc <- data.frame(
    barcode      = colnames(counts),
    total_counts = as.numeric(cs),
    log_counts   = log1p(as.numeric(cs)),
    n_genes      = as.numeric(genes_n),
    mt_fraction  = as.numeric(mt_frac),
    row.names    = colnames(counts),
    stringsAsFactors = FALSE
  )
  attr(qc, "mt_qc_info") <- mt_info
  qc
}

#' Summarise object metadata for the dashboard stat cards
object_summary <- function(obj) {
  list(
    n_spots    = ncol(obj$counts),
    n_genes    = nrow(obj$counts),
    has_coords = !is.null(obj$coords),
    has_images = length(obj$images) > 0,
    tech       = obj$tech %||% "Unknown",
    source     = obj$source %||% "Unknown"
  )
}

# ── Null-coalesce operator ─────────────────────────────────────────────────────
`%||%` <- function(x, y) if (!is.null(x)) x else y

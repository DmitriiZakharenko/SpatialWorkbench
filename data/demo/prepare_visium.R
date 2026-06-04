#!/usr/bin/env Rscript
# ============================================================================
# prepare_visium.R — Package a downloaded 10x Visium directory into a single
#                    SpatialWorkbench-ready .rds file.
#
# Usage:
#   Rscript data/demo/prepare_visium.R <path_to_visium_dir>
#
# Example:
#   Rscript data/demo/prepare_visium.R ~/Downloads/visium_mouse_brain
#
# Expected directory contents:
#   <dir>/
#     *_filtered_feature_bc_matrix.h5   (count matrix)
#     spatial/
#       tissue_positions_list.csv        (or tissue_positions.csv)
#       tissue_lowres_image.png
#       scalefactors_json.json
#
# Output:
#   data/demo/mouse_brain_visium.rds     (~150 MB)
# ============================================================================

# ── Argument handling ──────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  cat("Usage: Rscript data/demo/prepare_visium.R <path_to_visium_dir>\n")
  cat("Example: Rscript data/demo/prepare_visium.R ~/Downloads/visium_mouse_brain\n")
  quit(status = 1)
}

visium_dir <- normalizePath(args[1], mustWork = FALSE)
if (!dir.exists(visium_dir)) {
  stop("Directory not found: ", visium_dir,
       "\nRun the download step first:\n",
       "  mkdir -p ~/Downloads/visium_mouse_brain\n",
       "  cd ~/Downloads/visium_mouse_brain\n",
       "  curl -O https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_filtered_feature_bc_matrix.h5\n",
       "  curl -O https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_spatial.tar.gz\n",
       "  tar -xzf V1_Adult_Mouse_Brain_spatial.tar.gz\n")
}

cat("=== SpatialWorkbench: Preparing Visium dataset ===\n")
cat("Source directory:", visium_dir, "\n\n")

# ── Locate files ───────────────────────────────────────────────────────────────
h5_file <- list.files(visium_dir, pattern = "\\.h5$", full.names = TRUE,
                      recursive = FALSE)[1]
if (is.na(h5_file)) {
  stop("No .h5 file found in: ", visium_dir)
}
cat("HDF5 matrix:  ", basename(h5_file), "\n")

spatial_dir <- file.path(visium_dir, "spatial")
if (!dir.exists(spatial_dir)) {
  stop("Expected 'spatial/' subdirectory not found. ",
       "Did you untar the spatial archive?\n",
       "  tar -xzf *_spatial.tar.gz -C ", visium_dir)
}

# Support both legacy (no header) and current (with header) position files
pos_file <- Filter(file.exists, c(
  file.path(spatial_dir, "tissue_positions_list.csv"),
  file.path(spatial_dir, "tissue_positions.csv")
))[1]
if (is.na(pos_file)) {
  stop("Tissue positions CSV not found in: ", spatial_dir)
}
cat("Positions:    ", basename(pos_file), "\n")

image_file <- file.path(spatial_dir, "tissue_lowres_image.png")
has_image <- file.exists(image_file)
cat("Low-res image:", if (has_image) "found" else "NOT FOUND (skipping)", "\n\n")

# ── Load dependencies ──────────────────────────────────────────────────────────
for (pkg in c("hdf5r", "Matrix")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package '", pkg, "' is not installed.\n",
         "Install it with: install.packages('", pkg, "')")
  }
}

# ── Step 1: Read count matrix ──────────────────────────────────────────────────
cat("Step 1/4  Reading HDF5 count matrix...\n")

h5    <- hdf5r::H5File$new(h5_file, mode = "r")
on.exit(h5$close_all(), add = TRUE)

root_key <- if ("matrix" %in% names(h5)) "matrix" else "filtered_feature_bc_matrix"
grp      <- h5[[root_key]]

barcodes <- grp[["barcodes"]][]
features <- grp[["features"]][["name"]][]
data_vec <- grp[["data"]][]
indices  <- grp[["indices"]][]
indptr   <- grp[["indptr"]][]
shape    <- grp[["shape"]][]

# Deduplicate gene names (common in 10x feature files)
n_dup <- sum(duplicated(features))
if (n_dup > 0) {
  cat("  Note:", n_dup, "duplicate gene names found — making unique with suffix\n")
  features <- make.unique(features, sep = "_dup")
}

counts <- Matrix::sparseMatrix(
  i    = indices + 1L,
  p    = indptr,
  x    = as.numeric(data_vec),
  dims = shape,
  dimnames = list(features, barcodes)
)
cat("  Matrix:", nrow(counts), "genes x", ncol(counts), "barcodes\n")

# ── Step 2: Read spatial coordinates ──────────────────────────────────────────
cat("Step 2/4  Reading tissue positions...\n")

header_line <- readLines(pos_file, n = 1)
has_header  <- grepl("barcode|in_tissue", header_line, ignore.case = TRUE)
pos_df      <- utils::read.csv(pos_file, header = has_header, stringsAsFactors = FALSE)

if (!has_header) {
  colnames(pos_df) <- c("barcode", "in_tissue", "array_row", "array_col",
                        "imagerow", "imagecol")
}

# Keep only tissue-covered spots
pos_df <- pos_df[pos_df$in_tissue == 1, ]

coords <- data.frame(
  barcode   = pos_df$barcode,
  x         = pos_df$imagecol,
  y         = pos_df$imagerow,
  array_row = pos_df$array_row,
  array_col = pos_df$array_col,
  row.names = pos_df$barcode,
  stringsAsFactors = FALSE
)

# Align barcodes between matrix and positions
common <- intersect(colnames(counts), rownames(coords))
counts <- counts[, common]
coords <- coords[common, ]
cat("  Tissue spots retained:", nrow(coords), "\n")

# ── Step 3: Compute QC metrics ─────────────────────────────────────────────────
cat("Step 3/4  Computing QC metrics...\n")

col_sums   <- Matrix::colSums(counts)
gene_counts <- Matrix::colSums(counts > 0)
mt_genes   <- grepl("^[Mm][Tt]-", rownames(counts))
mt_counts  <- Matrix::colSums(counts[mt_genes, , drop = FALSE])
mt_frac    <- as.numeric(mt_counts) / pmax(as.numeric(col_sums), 1)

metadata <- data.frame(
  barcode      = colnames(counts),
  total_counts = as.numeric(col_sums),
  log_counts   = log1p(as.numeric(col_sums)),
  n_genes      = as.numeric(gene_counts),
  mt_fraction  = mt_frac,
  array_row    = coords$array_row,
  array_col    = coords$array_col,
  row.names    = colnames(counts),
  stringsAsFactors = FALSE
)

cat("  Median total counts:", round(median(metadata$total_counts)), "\n")
cat("  Median genes/spot:  ", round(median(metadata$n_genes)), "\n")
cat("  Median MT fraction: ", round(median(metadata$mt_fraction), 3), "\n")

# ── Step 4: Assemble and save ──────────────────────────────────────────────────
cat("Step 4/4  Saving RDS...\n")

obj <- list(
  counts   = counts,
  metadata = metadata,
  genes    = data.frame(
    gene_name = rownames(counts),
    row.names = rownames(counts),
    stringsAsFactors = FALSE
  ),
  coords   = coords,
  embeddings = list(),
  images   = if (has_image) list(lowres = image_file) else list(),
  qc       = metadata,
  tech     = "10x Visium",
  source   = "HDF5",
  name     = "Mouse Brain (V1 Coronal)"
)

out_dir  <- file.path("data", "demo")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "mouse_brain_visium.rds")

saveRDS(obj, out_file, compress = "xz")

size_mb <- round(file.size(out_file) / 1024^2, 1)
cat("\n=== Done ===\n")
cat("Saved:", out_file, paste0("(", size_mb, " MB)\n"))
cat("Spots:", ncol(obj$counts), "| Genes:", nrow(obj$counts), "\n")
cat("\nUpload", out_file, "in the app's Data → Upload tab.\n")
cat("\nSuggested genes to visualise:\n")
cat("  Ttr    — choroid plexus (very spatially restricted)\n")
cat("  Mbp    — myelin / white matter tracts\n")
cat("  Snap25 — pan-neuronal\n")
cat("  Gfap   — astrocytes\n")
cat("  Hpca   — hippocampus\n")

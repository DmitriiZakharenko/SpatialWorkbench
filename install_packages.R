#!/usr/bin/env Rscript
# ============================================================================
# install_packages.R — Install all required and optional dependencies
# Run once before launching the app: Rscript install_packages.R
# ============================================================================

message("=== SpatialWorkbench dependency installer ===\n")

# ── CRAN packages ─────────────────────────────────────────────────────────────

cran_pkgs <- c(
  # Core Shiny ecosystem
  "shiny",
  "bslib",
  "bsicons",
  "shinyjs",
  "shinycssloaders",
  "waiter",

  # Visualisation
  "plotly",
  "leaflet",
  "leaflet.extras",
  "ggplot2",
  "png",
  "patchwork",
  "viridis",
  "RColorBrewer",
  "scico",
  "ggrepel",
  "scales",
  "reshape2",

  # Data tables
  "DT",

  # Data manipulation
  "dplyr",
  "tidyr",
  "purrr",
  "stringr",
  "rlang",
  "glue",

  # Sparse matrices
  "Matrix",

  # Caching
  "memoise",
  "cachem",

  # File I/O
  "hdf5r",
  "jsonlite",
  "yaml",
  "data.table",
  "zip",

  # Report generation
  "rmarkdown",
  "knitr",

  # Clustering (Louvain graph) + neighbourhood helpers
  "spdep",
  "igraph",

  # Embeddings
  "uwot",
  "Rtsne",

  # Misc
  "htmltools",
  "rprojroot"
)

# ── Bioconductor packages ─────────────────────────────────────────────────────

bioc_pkgs <- c(
  "SpatialExperiment",
  "SingleCellExperiment",
  "SummarizedExperiment",
  "BiocParallel",
  "sparseMatrixStats",
  "MatrixGenerics"
)

# ── Optional packages ─────────────────────────────────────────────────────────

optional_pkgs <- list(
  cran = c(
    "anndata",       # h5ad file support
    "reticulate"     # Python integration
  ),
  bioc = c(
    "Seurat"         # Note: Seurat ≥ 5 has specific install instructions
  )
)

# ── Installer ─────────────────────────────────────────────────────────────────

install_cran <- function(pkgs) {
  missing_pkgs <- pkgs[!pkgs %in% rownames(utils::installed.packages())]
  if (length(missing_pkgs) == 0) {
    message("All CRAN packages already installed.")
    return(invisible(NULL))
  }
  message(glue::glue("Installing {length(missing_pkgs)} CRAN packages: {paste(missing_pkgs, collapse=', ')}"))
  utils::install.packages(missing_pkgs, repos = "https://cloud.r-project.org", quiet = FALSE)
}

install_bioc <- function(pkgs) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    utils::install.packages("BiocManager", repos = "https://cloud.r-project.org")
  }
  missing_pkgs <- pkgs[!pkgs %in% rownames(utils::installed.packages())]
  if (length(missing_pkgs) == 0) {
    message("All Bioconductor packages already installed.")
    return(invisible(NULL))
  }
  message(glue::glue("Installing {length(missing_pkgs)} Bioconductor packages: {paste(missing_pkgs, collapse=', ')}"))
  BiocManager::install(missing_pkgs, ask = FALSE, update = FALSE)
}

# Install glue first (needed for messages above)
if (!requireNamespace("glue", quietly = TRUE)) {
  utils::install.packages("glue", repos = "https://cloud.r-project.org")
}
library(glue)

message("--- Required CRAN packages ---")
install_cran(cran_pkgs)

message("\n--- Required Bioconductor packages ---")
install_bioc(bioc_pkgs)

message("\n--- Optional CRAN packages ---")
install_cran(optional_pkgs$cran)

message("\n--- Optional Bioconductor packages ---")
install_bioc(optional_pkgs$bioc)

# ── Seurat v5 (special install) ────────────────────────────────────────────────

if (!requireNamespace("Seurat", quietly = TRUE)) {
  message("\n--- Installing Seurat v5 ---")
  utils::install.packages("Seurat", repos = "https://cloud.r-project.org")
}

# ── Verify installation ────────────────────────────────────────────────────────

message("\n=== Verification ===")
all_pkgs <- c(cran_pkgs, bioc_pkgs)
status   <- sapply(all_pkgs, function(p) {
  installed <- requireNamespace(p, quietly = TRUE)
  if (installed) {
    ver <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "?")
    glue::glue("✓ {p} ({ver})")
  } else {
    glue::glue("✗ {p} NOT INSTALLED")
  }
})

message(paste(status, collapse = "\n"))

n_missing <- sum(grepl("✗", status))
if (n_missing == 0) {
  message("\n✓ All required packages installed successfully!")
} else {
  message(glue::glue("\n⚠ {n_missing} package(s) failed to install. Check errors above."))
}

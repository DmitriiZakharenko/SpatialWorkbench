# ============================================================================
# global.R — Package loading, module sourcing, cache init
# ============================================================================

# ── Core packages ──────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(bsicons)
  library(shinyjs)
  library(shinycssloaders)
  library(waiter)
  library(plotly)
  library(leaflet)
  library(leaflet.extras)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(RColorBrewer)
  library(scico)
  library(DT)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(rlang)
  library(Matrix)
  library(memoise)
  library(cachem)
  library(jsonlite)
  library(yaml)
  library(ggrepel)
  library(scales)
  library(glue)
  library(htmltools)
  library(reshape2)
})

# ── Optional heavy-weight packages (graceful fail) ─────────────────────────────
quietly_load <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(glue::glue("[SpatialWorkbench] Optional package '{pkg}' not installed - some features disabled."))
    return(FALSE)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  TRUE
}

# Seurat / SpatialExperiment: loaded on demand in data_utils.R (RDS upload only).
# Not attached here — keeps shinyapps.io deploy off the Bioconductor stack.
has_spdep        <- quietly_load("spdep")
has_igraph       <- quietly_load("igraph")
has_uwot         <- quietly_load("uwot")
has_rtsne        <- quietly_load("Rtsne")
has_hdf5r        <- quietly_load("hdf5r")
has_zip          <- quietly_load("zip")
has_data_table   <- quietly_load("data.table")

# Bioconductor converters (not deployed to shinyapps.io)
bioc_loader <- file.path("R", "utils", "bioc_loaders.R")
if (file.exists(bioc_loader)) {
  source(bioc_loader, local = FALSE)
}

# ── Source application modules and utilities ───────────────────────────────────
source_dir <- function(path) {
  files <- list.files(path, pattern = "\\.R$", full.names = TRUE)
  for (f in files) source(f, local = FALSE)
}

# Order matters: config → utils → modules
source(file.path("R", "config.R"))
source_dir(file.path("R", "utils"))
source_dir(file.path("R", "modules"))

# ── Global disk cache ──────────────────────────────────────────────────────────
APP_CACHE <- init_app_cache()

# ── Upload size limit ──────────────────────────────────────────────────────────
options(shiny.maxRequestSize = APP_CONFIG$max_upload_mb * 1024^2)

# ── Misc options ───────────────────────────────────────────────────────────────
options(
  warn      = 0,
  scipen    = 999,
  dplyr.summarise.inform = FALSE
)

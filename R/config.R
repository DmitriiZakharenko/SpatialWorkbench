# ============================================================================
# config.R — Application-wide constants, theme, and runtime configuration
# ============================================================================
#
# Legacy env aliases: SPATIALSCOPE_* still read if SPATIALWORKBENCH_* unset.

# ── Environment helpers ───────────────────────────────────────────────────────
.env_dir <- function(primary, legacy, default_fn) {
  v <- Sys.getenv(primary, "")
  if (nzchar(v)) return(v)
  v <- Sys.getenv(legacy, "")
  if (nzchar(v)) return(v)
  default_fn()
}

.env_int <- function(primary, legacy, default) {
  v <- Sys.getenv(primary, "")
  if (nzchar(v)) return(as.integer(v))
  v <- Sys.getenv(legacy, "")
  if (nzchar(v)) return(as.integer(v))
  default
}

APP_CONFIG <- list(

  # ── Identity ────────────────────────────────────────────────────────────────
  name        = "SpatialWorkbench",
  version     = "0.1.0",
  tagline     = "Modular Shiny workflow for exploratory spatial transcriptomics",
  contact     = "dmitrii.zakharenko@uniklinik-freiburg.de",

  # ── Data limits ─────────────────────────────────────────────────────────────
  max_upload_mb        = NULL,  # set after list (env-aware)
  max_genes_multiplot  = 6,
  max_samples          = 20,
  downsample_threshold = 50000,

  # Spatial plot: above this spot count, recommend downsample unless user disables
  plot_downsample_threshold = 15000L,
  plot_downsample_max_points = 12000L,

  # ── Cache ───────────────────────────────────────────────────────────────────
  cache_dir            = NULL,  # set after list
  cache_max_size_mb    = 512,
  cache_max_age_hours  = 4,

  # ── Async / parallel ────────────────────────────────────────────────────────
  # Used as a thread hint for uwot::umap (see Clustering module)
  n_workers            = max(1L, parallel::detectCores() - 1L),

  # ── Visualization defaults ──────────────────────────────────────────────────
  default_point_size   = 1.5,
  default_point_alpha  = 0.85,
  default_colorscale   = "viridis",
  plot_dpi             = 300,
  plot_width_in        = 8,
  plot_height_in       = 6,

  # Max spots for full pairwise distance matrix (spot_distances)
  max_spots_full_dist  = 5000L,

  # ── QC: mitochondrial / ribosomal gene patterns ────────────────────────────
  # Keys: human, mouse, zebrafish, fly, rat — used when qc_species is set
  qc_species_default   = "auto",
  mt_gene_patterns = list(
    human     = "^(MT-|mt-)",
    mouse     = "^(mt-|Mt-)",
    rat       = "^(Mt-)",
    zebrafish = "^(mt\\.|MT-)",
    fly       = "^(mt:|MT-)",
    custom    = "^(MT-|mt-)"
  ),

  # ── Demo datasets ───────────────────────────────────────────────────────────
  demo_datasets = list(
    mouse_brain_visium = list(
      label       = "Mouse Brain (10x Visium)",
      description = "Adult mouse brain coronal section — 3,000 spots, ~33k genes",
      url         = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_filtered_feature_bc_matrix.h5",
      image_url   = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_image.tif",
      positions_url = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain/V1_Adult_Mouse_Brain_spatial.tar.gz",
      species     = "Mus musculus",
      tissue      = "Brain",
      technology  = "10x Visium",
      license     = "CC BY 4.0",
      publication = "10x Genomics (public dataset)"
    ),
    human_breast_visium = list(
      label       = "Human Breast Cancer (10x Visium)",
      description = "Human invasive breast carcinoma — 3,813 spots, ~33k genes",
      url         = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Breast_Cancer_Block_A_Section_1/V1_Breast_Cancer_Block_A_Section_1_filtered_feature_bc_matrix.h5",
      species     = "Homo sapiens",
      tissue      = "Breast",
      technology  = "10x Visium",
      license     = "CC BY 4.0",
      publication = "10x Genomics (public dataset)"
    )
  ),

  # ── Accepted file extensions ─────────────────────────────────────────────────
  accepted_formats = c(
    ".h5", ".h5ad", ".rds", ".loom", ".csv", ".tsv", ".mtx", ".zarr"
  ),

  # ── Available colour palettes ────────────────────────────────────────────────
  continuous_palettes = c(
    "Viridis", "Magma", "Plasma", "Inferno", "Cividis",
    "RdBu", "RdYlBu", "PuOr", "PRGn", "Spectral",
    "Blues", "Reds", "Greens", "YlOrRd", "BuPu",
    "Greys"
  ),

  discrete_palettes = c(
    "Set1", "Set2", "Set3", "Paired",
    "Dark2", "Accent",
    "Tableau10", "Custom"
  ),

  clustering_methods = c("Louvain", "k-means"),

  de_methods = c(
    "Wilcoxon" = "wilcox",
    "t-test"   = "t"
  )
)

APP_CONFIG$max_upload_mb <- .env_int(
  "SPATIALWORKBENCH_MAX_UPLOAD_MB", "SPATIALSCOPE_MAX_UPLOAD_MB", 2000L
)
APP_CONFIG$cache_dir <- .env_dir(
  "SPATIALWORKBENCH_CACHE_DIR",
  "SPATIALSCOPE_CACHE_DIR",
  function() file.path(tempdir(), "spatialworkbench_cache")
)

# ── bslib Bootstrap 5 theme ────────────────────────────────────────────────────
APP_THEME <- bslib::bs_theme(
  version       = 5,
  bootswatch    = "flatly",
  primary       = "#2C7BB6",
  secondary     = "#5A6C7A",
  success       = "#27AE60",
  info          = "#17A2B8",
  warning       = "#F39C12",
  danger        = "#E74C3C",
  base_font     = bslib::font_google("Inter", wght = c(300, 400, 500, 600)),
  heading_font  = bslib::font_google("Inter", wght = c(600, 700)),
  code_font     = bslib::font_google("JetBrains Mono"),
  `enable-rounded` = TRUE,
  `enable-shadows` = TRUE
) |>
  bslib::bs_add_rules("
    .navbar-brand { font-weight: 700; letter-spacing: -0.3px; }
    .sidebar-panel { border-right: 1px solid var(--bs-border-color); }
    .card { box-shadow: 0 2px 8px rgba(0,0,0,.07); border: none; }
    .card-header { font-weight: 600; border-bottom: 1px solid var(--bs-border-color-translucent); }
    .nav-pills .nav-link.active { background-color: var(--bs-primary); }
    .badge-gene { font-size: .75rem; }
    .plot-container { min-height: 450px; }
    .loading-overlay { z-index: 9999; }
    .stat-card-value { font-size: 2rem; font-weight: 700; line-height: 1; }
    .stat-card-label { font-size: .8rem; color: var(--bs-secondary); text-transform: uppercase; letter-spacing: .05em; }
  ")

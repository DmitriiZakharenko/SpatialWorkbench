# ============================================================================
# app.R — SpatialWorkbench: main Shiny application entry point
# ============================================================================

source("global.R")

# ── Shared application state (passed between modules) ─────────────────────────
# Using a shared reactiveValues object so modules can communicate without
# creating circular dependencies through return values alone.
app_state_factory <- function() {
  reactiveValues(
    active_obj = NULL,
    selections = NULL
  )
}

# ══════════════════════════════════════════════════════════════════════════════
# UI
# ══════════════════════════════════════════════════════════════════════════════

ui <- bslib::page_navbar(
  title = tagList(
    tags$img(src = "img/logo.svg", height = "28px", class = "me-2",
             onerror = "this.style.display='none'"),
    APP_CONFIG$name
  ),
  id             = "main_nav",
  theme          = APP_THEME,
  lang           = "en",
  fillable       = TRUE,
  navbar_options = bslib::navbar_options(collapsible = TRUE),

  # ── Header: global dependencies (must not be nav children in bslib ≥ 0.9) ─
  header = tagList(
    waiter::useWaiter(),
    shinyjs::useShinyjs(),
    tags$head(
      tags$link(rel = "stylesheet", href = "css/custom.css"),
      tags$script(src = "js/custom.js"),
      tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
      tags$title(APP_CONFIG$name)
    )
  ),

  # ── Nav: Data Manager ─────────────────────────────────────────────────────
  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("database"), " Data"),
    value = "data",
    dataManagerUI("data_mgr")
  ),

  # ── Nav: Spatial Visualization ────────────────────────────────────────────
  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("map"), " Spatial"),
    value = "spatial",
    spatialVizUI("spatial_viz")
  ),

  # ── Nav: Gene Expression ──────────────────────────────────────────────────
  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("bar-chart-line"), " Expression"),
    value = "expression",
    geneExprUI("gene_expr")
  ),

  # ── Nav: Clustering ───────────────────────────────────────────────────────
  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("collection"), " Clustering"),
    value = "clustering",
    clusteringUI("clustering")
  ),

  # ── Nav: Differential Expression ─────────────────────────────────────────
  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("activity"), " Diff. Expr."),
    value = "de",
    diffExprUI("diff_expr")
  ),

  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("download"), " Export"),
    value = "export",
    exportUI("export")
  ),

  # ── Nav spacer + About ────────────────────────────────────────────────────
  bslib::nav_spacer(),

  bslib::nav_panel(
    title = tagList(bsicons::bs_icon("info-circle"), " About"),
    value = "about",
    aboutUI("about")
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# Server
# ══════════════════════════════════════════════════════════════════════════════

server <- function(input, output, session) {

  # ── Shared state ────────────────────────────────────────────────────────────
  app_state <- app_state_factory()

  # ── Startup splash ────────────────────────────────────────────────────────
  waiter::waiter_show(
    html  = tagList(
      tags$div(
        style = "text-align:center; padding: 2rem;",
        tags$h2(APP_CONFIG$name, style = "color:white; font-weight:700;"),
        tags$p(APP_CONFIG$tagline, style = "color:rgba(255,255,255,.8);"),
        waiter::spin_ring()
      )
    ),
    color = "#2C7BB6"
  )

  # ── Module instantiation ─────────────────────────────────────────────────
  data_mgr     <- dataManagerServer("data_mgr",     app_state  = app_state)
  spatial_viz  <- spatialVizServer( "spatial_viz",  data_manager = data_mgr)
  gene_expr    <- geneExprServer(   "gene_expr",    data_manager = data_mgr)
  clustering   <- clusteringServer( "clustering",   data_manager = data_mgr)
  diff_expr    <- diffExprServer(   "diff_expr",    data_manager = data_mgr, clustering = clustering)
  export_mod   <- exportServer("export", data_manager = data_mgr)
  aboutServer("about")

  # ── Dismiss splash once all modules are wired ─────────────────────────────
  waiter::waiter_hide()

  # ── Cross-module: propagate selected spots (reserved for future filters) ───
  observe({
    sel <- spatial_viz$selected_spots()
    app_state$selections <- sel
  })

  # Cluster labels are written via data_mgr$patch_active() inside clusteringServer.

  # ── Session cleanup ───────────────────────────────────────────────────────
}

# ══════════════════════════════════════════════════════════════════════════════
# Launch
# ══════════════════════════════════════════════════════════════════════════════

shinyApp(ui = ui, server = server)

# ============================================================================
# mod_spatial_viz.R — Interactive spatial map (leaflet + plotly)
# ============================================================================

# ── UI ─────────────────────────────────────────────────────────────────────────

spatialVizUI <- function(id) {
  ns <- NS(id)

  bslib::layout_sidebar(
    fillable = TRUE,

    # ── Control sidebar ────────────────────────────────────────────────────────
    sidebar = bslib::sidebar(
      width  = 310,
      open   = TRUE,
      title  = "Visualization Controls",

      # Layer selection
      bslib::accordion(
        open = c("expr", "display"),

        bslib::accordion_panel(
          "Gene / Feature",
          id    = "expr",
          icon  = bsicons::bs_icon("bar-chart-line"),

          radioButtons(
            ns("colour_mode"),
            label   = "Colour by",
            choices = c("Gene Expression" = "gene",
                        "Metadata"        = "meta",
                        "Cluster"         = "cluster",
                        "Cell Type"       = "celltype"),
            inline = FALSE
          ),

          conditionalPanel(
            condition = sprintf("input['%s'] === 'gene'", ns("colour_mode")),
            selectizeInput(
              ns("selected_gene"),
              label      = "Gene",
              choices    = NULL,
              options    = list(
                placeholder      = "Type gene name…",
                maxItems         = 1,
                highlight        = TRUE,
                loadThrottle     = 300
              )
            ),
            radioButtons(
              ns("norm_method"),
              label   = "Normalisation",
              choices = c("log1p" = "log1p", "Raw counts" = "raw", "Z-score" = "zscore"),
              inline  = TRUE
            )
          ),

          conditionalPanel(
            condition = sprintf("input['%s'] === 'meta'", ns("colour_mode")),
            selectInput(
              ns("meta_col"),
              label   = "Metadata column",
              choices = NULL
            )
          )
        ),

        bslib::accordion_panel(
          "Display",
          id   = "display",
          icon = bsicons::bs_icon("palette"),

          selectInput(
            ns("palette"),
            label   = "Colour palette",
            choices = APP_CONFIG$continuous_palettes,
            selected = APP_CONFIG$default_colorscale
          ),
          checkboxInput(ns("reverse_pal"), "Reverse palette", value = FALSE),
          sliderInput(ns("pt_size"),  "Point size",  min = 0.3, max = 5, value = 1.5, step = 0.1),
          sliderInput(ns("pt_alpha"), "Transparency", min = 0.1, max = 1, value = 0.85, step = 0.05),
          checkboxInput(ns("show_image"), "Show histology image", value = TRUE),
          checkboxInput(ns("coord_flip"), "Flip y-axis", value = TRUE),
          checkboxInput(
            ns("use_downsample"),
            "Downsample points in map (recommended >15k spots)",
            value = TRUE
          )
        ),

        bslib::accordion_panel(
          "Region Selection",
          id   = "region",
          icon = bsicons::bs_icon("bounding-box"),

          p(class = "text-muted small",
            "On the ", strong("Interactive"), " (Plotly) map, use the toolbar: ",
            strong("Box Select"), " or ", strong("Lasso Select"), ", then drag on the plot. ",
            "The ", strong("Selection / Context"), " card summarises only the highlighted spots (not on the Tile/Leaflet view)."),
          actionButton(
            ns("clear_selection"),
            label = tagList(bsicons::bs_icon("x-circle"), " Clear Selection"),
            class = "btn-outline-secondary btn-sm w-100"
          ),
          hr(),
          uiOutput(ns("selection_info"))
        ),

        bslib::accordion_panel(
          "Export",
          id   = "export_panel",
          icon = bsicons::bs_icon("download"),

          selectInput(
            ns("export_format"),
            "Format",
            choices  = c("SVG" = "svg", "PNG (300 dpi)" = "png", "PDF" = "pdf"),
            selected = "svg"
          ),
          numericInput(ns("export_width"),  "Width (in)",  value = 8, min = 3, max = 20),
          numericInput(ns("export_height"), "Height (in)", value = 6, min = 3, max = 20),
          downloadButton(ns("download_plot"), "Download Plot", class = "btn-primary btn-sm w-100 mt-1")
        )
      )
    ),

    # ── Main plot area ────────────────────────────────────────────────────────
    bslib::layout_columns(
      col_widths = c(8, 4),

      bslib::card(
        full_screen = TRUE,
        bslib::card_header(
          class = "d-flex justify-content-between align-items-center",
          uiOutput(ns("plot_title")),
          div(
            class = "d-flex gap-2",
            actionButton(ns("btn_plotly"),
                         tagList(bsicons::bs_icon("graph-up"), " Interactive"),
                         class = "btn-outline-primary btn-sm"),
            actionButton(ns("btn_leaflet"),
                         tagList(bsicons::bs_icon("map"), " Tile View"),
                         class = "btn-outline-secondary btn-sm")
          )
        ),
        bslib::card_body(
          class = "p-0",
          uiOutput(ns("main_plot_ui"))
        )
      ),

      bslib::card(
        full_screen = TRUE,
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("zoom-in"), "Selection / Context"
        ),
        bslib::card_body(
          uiOutput(ns("context_panel"))
        )
      )
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

spatialVizServer <- function(id, data_manager) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ── Derived data ───────────────────────────────────────────────────────────
    obj <- reactive({ data_manager$active_obj() })

    # Populate gene selectize
    observe({
      o <- obj()
      req(o)
      updateSelectizeInput(
        session, "selected_gene",
        choices  = rownames(o$counts),
        server   = TRUE
      )
    })

    # Populate metadata column dropdown
    observe({
      o <- obj()
      req(o)
      updateSelectInput(
        session, "meta_col",
        choices = colnames(o$metadata)
      )
    })

    # ── Compute colour values ──────────────────────────────────────────────────
    colour_values <- reactive({
      o    <- obj()
      req(o, o$coords)

      mode <- input$colour_mode

      if (mode == "gene") {
        req(input$selected_gene)
        expr <- get_gene_expression(o, input$selected_gene, norm = input$norm_method)
        if (is.null(expr)) return(NULL)
        vals <- expr[[input$selected_gene]]
        names(vals) <- rownames(expr)
        list(values = vals, type = "continuous", label = input$selected_gene)

      } else if (mode == "meta") {
        req(input$meta_col)
        col  <- o$metadata[[input$meta_col]]
        names(col) <- rownames(o$metadata)
        is_num     <- is.numeric(col)
        list(values = col, type = if (is_num) "continuous" else "discrete",
             label = input$meta_col)

      } else if (mode == "cluster") {
        req("cluster" %in% colnames(o$metadata))
        col  <- as.character(o$metadata$cluster)
        names(col) <- rownames(o$metadata)
        list(values = col, type = "discrete", label = "Cluster")

      } else if (mode == "celltype") {
        ct_col <- grep("cell.?type|celltype|annotation", colnames(o$metadata),
                       ignore.case = TRUE, value = TRUE)[1]
        req(!is.na(ct_col))
        col <- as.character(o$metadata[[ct_col]])
        names(col) <- rownames(o$metadata)
        list(values = col, type = "discrete", label = ct_col)
      }
    })

    # ── View mode toggle ───────────────────────────────────────────────────────
    view_mode <- reactiveVal("plotly")

    observeEvent(input$btn_plotly,  view_mode("plotly"))
    observeEvent(input$btn_leaflet, view_mode("leaflet"))

    # ── Plot title ─────────────────────────────────────────────────────────────
    output$plot_title <- renderUI({
      cv <- colour_values()
      o  <- obj()
      if (is.null(cv) || is.null(o)) {
        return(span(class = "fw-bold", "Spatial Map"))
      }
      tagList(
        span(class = "fw-bold", cv$label),
        tags$small(
          class = "text-muted ms-2",
          glue::glue("{o$name %||% ''} | {ncol(o$counts)} spots")
        )
      )
    })

    # ── Main plot UI dispatcher ────────────────────────────────────────────────
    output$main_plot_ui <- renderUI({
      if (is.null(obj())) {
        return(div(
          class = "text-center text-muted py-5 mt-4",
          bsicons::bs_icon("map", size = "3rem"),
          h5("No data loaded", class = "mt-3"),
          p("Load a dataset from the Data Manager tab.")
        ))
      }

      if (view_mode() == "plotly") {
        plotly::plotlyOutput(ns("plotly_map"), height = "550px") |>
          shinycssloaders::withSpinner(type = 6, color = "#2C7BB6")
      } else {
        leaflet::leafletOutput(ns("leaflet_map"), height = "550px") |>
          shinycssloaders::withSpinner(type = 6, color = "#2C7BB6")
      }
    })

    # ── Interactive plotly scatter ─────────────────────────────────────────────
    output$plotly_map <- plotly::renderPlotly({
      o  <- obj()
      cv <- colour_values()
      req(o, o$coords, cv)

      coords  <- o$coords
      matched <- intersect(rownames(coords), names(cv$values))
      coords  <- coords[matched, , drop = FALSE]
      vals    <- cv$values[matched]

      thr <- APP_CONFIG$plot_downsample_threshold %||% 15000L
      max_pt <- APP_CONFIG$plot_downsample_max_points %||% 12000L
      if (isTRUE(input$use_downsample) && nrow(coords) > thr) {
        ds <- downsample_spatial_points(coords, vals, max_n = max_pt, seed = 42L)
        coords <- ds$coords
        vals   <- ds$values
      }

      if (input$coord_flip) coords$y <- max(coords$y) - coords$y + min(coords$y)

      if (cv$type == "continuous") {
        p <- plot_spatial_expression(
          coords    = coords,
          values    = vals,
          title     = NULL,
          value_lab = cv$label,
          palette   = input$palette,
          pt_size   = input$pt_size,
          pt_alpha  = input$pt_alpha,
          reverse   = input$reverse_pal
        )
      } else {
        p <- plot_spatial_categories(
          coords   = coords,
          labels   = vals,
          title    = NULL,
          pt_size  = input$pt_size,
          pt_alpha = input$pt_alpha
        )
      }

      gg_to_plotly(p, source = ns("plotly_map")) |>
        plotly::layout(dragmode = "lasso") |>
        plotly::event_register("plotly_selected")
    })

    # ── Leaflet tile map (histology background) ────────────────────────────────
    output$leaflet_map <- leaflet::renderLeaflet({
      o  <- obj()
      cv <- colour_values()
      req(o, o$coords)

      coords  <- o$coords
      vals    <- if (!is.null(cv)) cv$values[rownames(coords)] else rep(1, nrow(coords))
      names(vals) <- rownames(coords)

      thr <- APP_CONFIG$plot_downsample_threshold %||% 15000L
      max_pt <- APP_CONFIG$plot_downsample_max_points %||% 12000L
      if (isTRUE(input$use_downsample) && nrow(coords) > thr) {
        ds <- downsample_spatial_points(coords, vals, max_n = max_pt, seed = 42L)
        coords <- ds$coords
        vals   <- ds$values
      }

      colors <- if (!is.null(cv) && cv$type == "continuous") {
        map_to_colors(as.numeric(vals), palette = input$palette)
      } else {
        lvls <- sort(unique(vals))
        pal  <- make_discrete_palette(length(lvls))
        names(pal) <- lvls
        pal[as.character(vals)]
      }

      # Convert image coords to [0,1] lat/lng space
      x_range <- range(coords$x, na.rm = TRUE)
      y_range <- range(coords$y, na.rm = TRUE)
      lng     <-  (coords$x - x_range[1]) / diff(x_range)
      lat     <- -(coords$y - y_range[1]) / diff(y_range) + 1

      map <- leaflet::leaflet() |>
        leaflet::addProviderTiles(leaflet::providers$CartoDB.PositronNoLabels) |>
        leaflet::setView(lng = 0.5, lat = 0.5, zoom = 10)

      # Add histology image overlay if available.
      # raster::brick() loads RGB PNGs; we must set extent + CRS manually so
      # leaflet's projectRasterForLeaflet() doesn't receive NA and error out.
      if (input$show_image && length(o$images) > 0) {
        img_path <- o$images[[1]]
        if (file.exists(img_path)) {
          tryCatch({
            r <- histology_brick_for_leaflet(img_path)
            if (is.null(r)) {
              r <- raster::brick(img_path)
              raster::extent(r) <- raster::extent(0, 1, 0, 1)
              raster::crs(r)    <- "+proj=longlat +datum=WGS84"
            }
            map <- map |> leaflet::addRasterImage(r, opacity = 0.6)
          }, error = function(e) {
            message("[SpatialWorkbench] image overlay skipped: ", conditionMessage(e))
          })
        }
      }

      map |>
        leaflet::addCircleMarkers(
          lng        = lng,
          lat        = lat,
          radius     = input$pt_size * 3,
          color      = colors,
          fillColor  = colors,
          fillOpacity = input$pt_alpha,
          stroke     = FALSE,
          popup      = paste0(
            "<b>", rownames(coords), "</b>",
            if (!is.null(cv)) paste0("<br>", cv$label, ": ", round(as.numeric(vals), 3)) else ""
          )
        ) |>
        leaflet::addScaleBar(position = "bottomleft")
    })

    # ── Region selection handler ───────────────────────────────────────────────
    selected_spots <- reactiveVal(character(0))

    observeEvent(plotly::event_data("plotly_selected", source = ns("plotly_map")), {
      ed <- plotly::event_data("plotly_selected", source = ns("plotly_map"))
      if (is.null(ed) || nrow(ed) < 1) {
        return(invisible(NULL))
      }
      o <- obj()
      req(o, o$coords)

      # Prefer plotly `key` (barcode) from ggplot aes — avoids float mismatch on x/y join
      if ("key" %in% names(ed)) {
        keys <- unique(stats::na.omit(as.character(ed$key)))
        keys <- keys[nzchar(keys)]
        if (length(keys)) {
          selected_spots(keys)
          return(invisible(NULL))
        }
      }

      coords <- o$coords[, c("x", "y"), drop = FALSE]
      if (isTRUE(input$coord_flip)) {
        coords$y <- max(coords$y) - coords$y + min(coords$y)
      }
      edxy <- as.data.frame(ed[, c("x", "y"), drop = FALSE])
      edxy$x <- round(as.numeric(edxy$x), 6)
      edxy$y <- round(as.numeric(edxy$y), 6)
      cr <- coords
      cr$x <- round(as.numeric(cr$x), 6)
      cr$y <- round(as.numeric(cr$y), 6)
      cr$.barcode <- rownames(coords)
      sel <- dplyr::inner_join(edxy, cr, by = c("x", "y"))
      if (nrow(sel)) {
        selected_spots(unique(sel$.barcode))
      }
    }, ignoreNULL = TRUE, ignoreInit = TRUE)

    observeEvent(input$clear_selection, { selected_spots(character(0)) })

    output$selection_info <- renderUI({
      sp  <- selected_spots()
      if (length(sp) == 0) {
        return(p(class = "text-muted small", "No region selected."))
      }
      tagList(
        span(class = "badge bg-primary", glue::glue("{length(sp)} spots selected")),
        hr(),
        p(class = "small text-muted",
          "Selected spots are propagated to the Gene Expression, DE, and Export modules.")
      )
    })

    # ── Context panel (stats for full tissue or for plotly lasso selection only) ─
    output$context_panel <- renderUI({
      o  <- obj()
      cv <- colour_values()
      sp <- selected_spots()
      if (is.null(o) || is.null(cv)) return(NULL)

      v <- cv$values
      if (length(sp) > 0) {
        if (is.null(names(v))) {
          rn <- rownames(o$coords)
          if (length(v) == length(rn)) names(v) <- rn
        }
        if (!is.null(names(v))) {
          v <- v[intersect(names(v), sp)]
        }
      }

      scope_hdr <- if (length(sp) == 0) {
        p(class = "small text-muted mb-2",
          glue::glue("Statistics: full tissue ({ncol(o$counts)} spots)"))
      } else {
        p(class = "small text-muted mb-2",
          glue::glue("Statistics: selected region ({length(sp)} spots; {length(v)} with values)"))
      }

      if (length(sp) > 0 && length(v) == 0) {
        return(tagList(
          scope_hdr,
          p(class = "text-warning small",
            "Could not match the current colour layer to the selection (check barcodes / names).")
        ))
      }

      if (cv$type == "continuous") {
        vals <- as.numeric(v)
        vals <- vals[is.finite(vals)]
        if (length(vals) == 0) {
          return(tagList(scope_hdr, p(class = "text-muted small", "No numeric values to summarise.")))
        }
        tagList(
          scope_hdr,
          colorbar_legend_html(input$palette, "Low", "High"),
          hr(),
          tags$table(
            class = "table table-sm table-borderless",
            tags$tr(
              tags$th("Min"),    tags$td(round(min(vals, na.rm = TRUE), 3)),
              tags$th("Median"), tags$td(round(stats::median(vals, na.rm = TRUE), 3))
            ),
            tags$tr(
              tags$th("Max"),    tags$td(round(max(vals, na.rm = TRUE), 3)),
              tags$th("Mean"),   tags$td(round(mean(vals, na.rm = TRUE), 3))
            ),
            tags$tr(
              tags$th("Expressed"),
              tags$td(
                glue::glue("{sum(vals > 0, na.rm = TRUE)} ({round(100 * mean(vals > 0, na.rm = TRUE), 1)}%)")
              )
            )
          )
        )
      } else {
        if (length(v) == 0) {
          return(tagList(scope_hdr, p(class = "text-muted small", "No categories in selection.")))
        }
        lvls   <- sort(unique(v))
        cols   <- make_discrete_palette(length(lvls))
        counts <- table(v)
        tagList(
          scope_hdr,
          h6("Categories"),
          div(
            class = "d-flex flex-wrap gap-1 mb-2",
            lapply(seq_along(lvls), function(i) {
              tags$span(
                class = "badge",
                style = glue::glue("background-color:{cols[i]};color:white"),
                glue::glue("{lvls[i]} (n={counts[as.character(lvls[i])]})")
              )
            })
          )
        )
      }
    })

    # ── Download handler ───────────────────────────────────────────────────────
    output$download_plot <- downloadHandler(
      filename = function() {
        cv  <- colour_values()
        lbl <- if (!is.null(cv)) cv$label else "spatial"
        glue::glue("spatial_{lbl}.{input$export_format}")
      },
      content = function(file) {
        o  <- obj()
        cv <- colour_values()
        req(o, o$coords, cv)

        p <- if (cv$type == "continuous") {
          plot_spatial_expression(
            o$coords, cv$values,
            value_lab = cv$label,
            palette   = input$palette,
            pt_size   = input$pt_size
          )
        } else {
          plot_spatial_categories(o$coords, cv$values, pt_size = input$pt_size)
        }

        fmt <- input$export_format
        if (fmt == "png") {
          ggplot2::ggsave(file, p,
            width = input$export_width, height = input$export_height,
            dpi = APP_CONFIG$plot_dpi, units = "in"
          )
        } else if (fmt == "svg") {
          ggplot2::ggsave(file, p, device = "svg",
            width = input$export_width, height = input$export_height, units = "in"
          )
        } else {
          ggplot2::ggsave(file, p, device = "pdf",
            width = input$export_width, height = input$export_height, units = "in"
          )
        }
      }
    )

    # ── Return selected spots for downstream modules ───────────────────────────
    list(selected_spots = selected_spots)
  })
}

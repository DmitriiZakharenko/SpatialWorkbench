# ============================================================================
# mod_data_manager.R — Dataset upload, loading, and multi-sample management
# ============================================================================

# ── UI ─────────────────────────────────────────────────────────────────────────

dataManagerUI <- function(id) {
  ns <- NS(id)

  tagList(
    # ── Header stat cards ──────────────────────────────────────────────────────
    uiOutput(ns("stat_cards")),

    bslib::layout_columns(
      col_widths = c(5, 7),

      # Left: Load / Upload
      bslib::card(
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("database-fill-up"), "Load Data"
        ),
        bslib::card_body(
          bslib::navset_pill(
            id = ns("load_tabs"),

            # Tab 1: Upload file
            bslib::nav_panel(
              title = tagList(bsicons::bs_icon("upload"), " Upload"),
              value = "upload",
              br(),
              fileInput(
                ns("file_upload"),
                label       = "Select a spatial dataset file",
                accept      = APP_CONFIG$accepted_formats,
                placeholder = "No file selected",
                buttonLabel = tagList(bsicons::bs_icon("folder2-open"), " Browse")
              ),

              conditionalPanel(
                condition = sprintf("input['%s'] == 'h5' || input['%s'] == null", ns("file_type_hint"), ns("file_type_hint")),
                fileInput(
                  ns("positions_upload"),
                  label       = "Spatial coordinates (optional)",
                  accept      = c(".csv", ".tsv"),
                  placeholder = "tissue_positions.csv",
                  buttonLabel = tagList(bsicons::bs_icon("geo"), " Browse")
                ),
                fileInput(
                  ns("image_upload"),
                  label       = "Histology image (optional)",
                  accept      = c(".png", ".jpg", ".jpeg", ".tif", ".tiff"),
                  placeholder = "tissue_lowres_image.png",
                  buttonLabel = tagList(bsicons::bs_icon("image"), " Browse")
                )
              ),

              selectInput(
                ns("qc_species"),
                "MT genes for QC (mitochondrial fraction)",
                choices = c(
                  "Auto-detect" = "auto",
                  "Human"       = "human",
                  "Mouse"       = "mouse",
                  "Rat"         = "rat",
                  "Zebrafish"   = "zebrafish",
                  "Fly"         = "fly"
                ),
                selected = "auto"
              ),

              hr(),
              actionButton(
                ns("load_upload"),
                label  = tagList(bsicons::bs_icon("play-fill"), " Load Dataset"),
                class  = "btn-primary w-100"
              )
            ),

            # Tab 2: Demo datasets
            bslib::nav_panel(
              title = tagList(bsicons::bs_icon("collection"), " Demo"),
              value = "demo",
              br(),
              selectInput(
                ns("demo_choice"),
                label   = "Select a demo dataset",
                choices = setNames(
                  names(APP_CONFIG$demo_datasets),
                  sapply(APP_CONFIG$demo_datasets, `[[`, "label")
                ),
                selectize = FALSE
              ),
              uiOutput(ns("demo_info_box")),
              br(),
              actionButton(
                ns("load_demo"),
                label = tagList(bsicons::bs_icon("play-fill"), " Load Demo"),
                class = "btn-success w-100"
              )
            ),

            # Tab 3: Multi-sample
            bslib::nav_panel(
              title = tagList(bsicons::bs_icon("layers"), " Samples"),
              value = "samples",
              br(),
              uiOutput(ns("sample_table_ui")),
              br(),
              actionButton(
                ns("remove_sample"),
                label = tagList(bsicons::bs_icon("trash3"), " Remove Selected"),
                class = "btn-outline-danger btn-sm"
              )
            )
          )
        )
      ),

      # Right: Metadata and QC preview
      bslib::card(
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("clipboard-data"), "Dataset Preview"
        ),
        bslib::card_body(
          conditionalPanel(
            condition = sprintf("output['%s']", ns("has_data")),
            bslib::navset_tab(
              bslib::nav_panel(
                "Metadata",
                DT::dataTableOutput(ns("metadata_table"), height = "350px")
              ),
              bslib::nav_panel(
                "QC Metrics",
                plotly::plotlyOutput(ns("qc_plot"), height = "350px")
              ),
              bslib::nav_panel(
                "Gene Stats",
                plotly::plotlyOutput(ns("gene_dist_plot"), height = "350px")
              )
            )
          ),
          conditionalPanel(
            condition = sprintf("!output['%s']", ns("has_data")),
            div(
              class = "text-center text-muted py-5",
              bsicons::bs_icon("inbox", size = "3rem"),
              h5("No dataset loaded", class = "mt-3"),
              p("Upload a file or load a demo dataset to get started.")
            )
          )
        )
      )
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

dataManagerServer <- function(id, app_state) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    # ── Reactive: dataset list (supports multi-sample) ─────────────────────────
    datasets    <- reactiveVal(list())
    active_idx  <- reactiveVal(1L)

    # Convenience: current active dataset
    active_obj <- reactive({
      ds <- datasets()
      if (length(ds) == 0) return(NULL)
      ds[[active_idx()]]
    })

    # ── Load from upload ───────────────────────────────────────────────────────
    observeEvent(input$load_upload, {
      req(input$file_upload)
      f <- input$file_upload

      validation <- validate_upload(f$datapath, f$name, f$size)
      if (!validation$valid) {
        showNotification(validation$message, type = "error", duration = 8)
        return()
      }

      waiter::waiter_show(
        html = tagList(
          waiter::spin_ring(),
          h4("Loading dataset…", class = "mt-3 text-white")
        ),
        color = "rgba(44,123,182,.9)"
      )

      tryCatch({
        obj <- load_spatial_object(f$datapath, validation$format)

        # Attach positions if provided
        if (!is.null(input$positions_upload)) {
          pf <- input$positions_upload
          obj$coords <- load_visium_positions(pf$datapath)
        }

        # Attach image if provided
        if (!is.null(input$image_upload)) {
          obj$images[["hires"]] <- input$image_upload$datapath
        }

        obj$name <- tools::file_path_sans_ext(f$name)
        obj$qc_species <- input$qc_species %||% "auto"
        obj$qc   <- compute_qc_metrics(obj, species = obj$qc_species)
        mtinf <- attr(obj$qc, "mt_qc_info")
        if (!is.null(mtinf) && mtinf$n_mt_genes < 5L) {
          showNotification(
            paste0(
              "Few mitochondrial genes matched (", mtinf$n_mt_genes,
              ") using pattern for '", mtinf$species_used,
              "'. MT fraction may be unreliable — try another MT setting."
            ),
            type = "warning", duration = 10
          )
        }

        ds         <- datasets()
        ds[[length(ds) + 1]] <- obj
        datasets(ds)
        active_idx(length(ds))

        app_state$active_obj <- active_obj

        showNotification(
          glue::glue("Loaded '{obj$name}' — {ncol(obj$counts)} spots × {nrow(obj$counts)} genes"),
          type = "message", duration = 5
        )
      }, error = function(e) {
        showNotification(conditionMessage(e), type = "error", duration = 10)
      }, finally = {
        waiter::waiter_hide()
      })
    })

    # ── Load demo dataset ──────────────────────────────────────────────────────
    observeEvent(input$load_demo, {
      key  <- input$demo_choice
      meta <- APP_CONFIG$demo_datasets[[key]]

      showNotification(
        glue::glue("Downloading '{meta$label}'…"),
        id       = "demo_download",
        type     = "message",
        duration = NA
      )

      tryCatch({
        tmp <- tempfile(fileext = ".h5")
        utils::download.file(meta$url, tmp, quiet = TRUE, mode = "wb")
        obj      <- load_spatial_object(tmp, "h5")
        obj$name <- meta$label
        obj$tech <- meta$technology %||% "10x Visium"
        obj$qc_species <- input$qc_species %||% "auto"
        obj$qc   <- compute_qc_metrics(obj, species = obj$qc_species)

        # Download and attach spatial coordinates from the positions archive
        if (!is.null(meta$positions_url)) {
          tryCatch({
            tmp_tar <- tempfile(fileext = ".tar.gz")
            utils::download.file(meta$positions_url, tmp_tar, quiet = TRUE, mode = "wb")
            tmp_spatial <- tempfile()
            dir.create(tmp_spatial)
            utils::untar(tmp_tar, exdir = tmp_spatial)

            pos_file <- list.files(
              tmp_spatial,
              pattern   = "tissue_positions",
              recursive = TRUE,
              full.names = TRUE
            )[1]

            if (!is.na(pos_file)) {
              obj$coords <- load_visium_positions(pos_file)
              # Align to spots present in count matrix
              common     <- intersect(colnames(obj$counts), rownames(obj$coords))
              obj$coords <- obj$coords[common, ]
            }

            # Attach low-res image if present
            img_file <- list.files(
              tmp_spatial,
              pattern    = "tissue_lowres_image\\.png",
              recursive  = TRUE,
              full.names = TRUE
            )[1]
            if (!is.na(img_file)) obj$images[["lowres"]] <- img_file

          }, error = function(e_pos) {
            message("Could not load spatial positions: ", conditionMessage(e_pos))
          })
        }

        ds <- datasets()
        ds[[length(ds) + 1]] <- obj
        datasets(ds)
        active_idx(length(ds))

        removeNotification("demo_download")
        showNotification(
          glue::glue("Demo loaded: {obj$name} — {ncol(obj$counts)} spots"),
          type = "message", duration = 5
        )
      }, error = function(e) {
        removeNotification("demo_download")
        showNotification(
          glue::glue("Failed to download demo: {conditionMessage(e)}"),
          type = "error", duration = 10
        )
      })
    })

    # ── Demo info box ──────────────────────────────────────────────────────────
    output$demo_info_box <- renderUI({
      key  <- input$demo_choice
      meta <- APP_CONFIG$demo_datasets[[key]]
      if (is.null(meta)) return(NULL)

      bslib::card(
        class = "bg-light border-0 mt-2",
        bslib::card_body(
          class = "py-2 px-3",
          tags$small(
            tags$b(meta$label), tags$br(),
            meta$description, tags$br(),
            tags$span(class = "badge bg-info text-dark me-1", meta$technology),
            tags$span(class = "badge bg-secondary me-1",       meta$species),
            tags$span(class = "badge bg-success",              meta$license)
          )
        )
      )
    })

    # ── Summary stat cards ─────────────────────────────────────────────────────
    output$stat_cards <- renderUI({
      obj <- active_obj()
      if (is.null(obj)) {
        return(bslib::layout_columns(
          col_widths = c(3, 3, 3, 3),
          stat_card("-", "Spots",   "geo-alt-fill",   "primary"),
          stat_card("-", "Genes",   "bar-chart-fill",  "success"),
          stat_card("-", "Samples", "layers-fill",     "info"),
          stat_card("-", "Tech",    "cpu-fill",        "warning")
        ))
      }

      bslib::layout_columns(
        col_widths = c(3, 3, 3, 3),
        stat_card(format(ncol(obj$counts), big.mark = ","), "Spots",
                  "geo-alt-fill",  "primary"),
        stat_card(format(nrow(obj$counts), big.mark = ","), "Genes",
                  "bar-chart-fill", "success"),
        stat_card(length(datasets()),                        "Samples",
                  "layers-fill",    "info"),
        stat_card(obj$tech %||% "?",                         "Technology",
                  "cpu-fill",       "warning")
      )
    })

    # ── Metadata table ─────────────────────────────────────────────────────────
    output$metadata_table <- DT::renderDataTable({
      obj <- active_obj()
      req(obj)
      DT::datatable(
        head(obj$metadata, 500),
        options = list(
          pageLength = 10, scrollX = TRUE, scrollY = "280px",
          dom        = "ftip",
          columnDefs = list(list(className = "dt-center", targets = "_all"))
        ),
        class  = "table-sm table-striped",
        rownames = TRUE
      )
    })

    # ── QC plot ────────────────────────────────────────────────────────────────
    output$qc_plot <- plotly::renderPlotly({
      obj <- active_obj()
      req(obj, obj$qc)

      qc <- obj$qc
      p  <- ggplot2::ggplot(qc, ggplot2::aes(x = log_counts, y = n_genes, colour = mt_fraction)) +
        ggplot2::geom_point(size = 1, alpha = 0.6) +
        ggplot2::scale_colour_gradientn(
          colours = make_continuous_scale("Plasma", 256)$colors,
          name    = "MT fraction"
        ) +
        ggplot2::labs(x = "log(total counts)", y = "Genes detected", title = "QC Scatter") +
        theme_spatial()

      gg_to_plotly(p)
    })

    # ── Gene distribution plot ─────────────────────────────────────────────────
    output$gene_dist_plot <- plotly::renderPlotly({
      obj <- active_obj()
      req(obj)

      means   <- log1p(Matrix::rowMeans(obj$counts))
      df      <- data.frame(log_mean = means)

      p <- ggplot2::ggplot(df, ggplot2::aes(x = log_mean)) +
        ggplot2::geom_histogram(bins = 60, fill = "#2C7BB6", colour = "white", linewidth = 0.2) +
        ggplot2::labs(x = "log1p(mean expression)", y = "Number of genes",
                      title = "Gene Expression Distribution") +
        theme_spatial()

      gg_to_plotly(p)
    })

    # ── Sample management table ────────────────────────────────────────────────
    output$sample_table_ui <- renderUI({
      ds <- datasets()
      if (length(ds) == 0) {
        return(p(class = "text-muted small", "No samples loaded yet."))
      }
      tbl <- data.frame(
        `#`      = seq_along(ds),
        Name     = sapply(ds, function(d) d$name %||% "Unnamed"),
        Spots    = sapply(ds, function(d) ncol(d$counts)),
        Genes    = sapply(ds, function(d) nrow(d$counts)),
        Tech     = sapply(ds, function(d) d$tech %||% "?"),
        Active   = seq_along(ds) == active_idx(),
        check.names = FALSE
      )
      DT::renderDataTable(
        DT::datatable(tbl,
          selection = "single", rownames = FALSE,
          options   = list(pageLength = 5, dom = "tp")
        )
      )
    })

    # ── Expose has_data flag ───────────────────────────────────────────────────
    output$has_data <- reactive(!is.null(active_obj()))
    outputOptions(output, "has_data", suspendWhenHidden = FALSE)

    # ── Mutate active dataset in place (required for cross-module persistence) ─
    patch_active <- function(fn) {
      ds <- shiny::isolate(datasets())
      i  <- shiny::isolate(active_idx())
      if (length(ds) == 0L || i < 1L || i > length(ds)) {
        return(invisible(NULL))
      }
      cur <- ds[[i]]
      ds[[i]] <- fn(cur)
      datasets(ds)
      invisible(NULL)
    }

    replace_active <- function(new_obj) {
      ds <- shiny::isolate(datasets())
      i  <- shiny::isolate(active_idx())
      if (length(ds) == 0L) return(invisible(NULL))
      ds[[i]] <- new_obj
      datasets(ds)
      invisible(NULL)
    }

    # ── Return active object upwards ───────────────────────────────────────────
    list(
      active_obj   = active_obj,
      datasets     = datasets,
      patch_active = patch_active,
      replace_active = replace_active
    )
  })
}

# ── Helper: small stat card widget ────────────────────────────────────────────
stat_card <- function(value, label, icon_name, colour = "primary") {
  bslib::card(
    class = "text-center border-0",
    bslib::card_body(
      class = "py-3",
      div(class = glue::glue("text-{colour} mb-1"), bsicons::bs_icon(icon_name, size = "1.4rem")),
      div(class = "stat-card-value", value),
      div(class = "stat-card-label text-muted", label)
    )
  )
}

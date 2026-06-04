# ============================================================================
# mod_export.R — Simple exports: tables, internal RDS, static figures
# ============================================================================

exportUI <- function(id) {
  ns <- NS(id)

  bslib::layout_columns(
    col_widths = c(4, 8),

    bslib::card(
      bslib::card_header(
        class = "d-flex align-items-center gap-2",
        bsicons::bs_icon("gear-fill"), "Figure settings"
      ),
      bslib::card_body(
        p(class = "text-muted small",
          "Used for the quick spatial/QC/cluster downloads below."),
        selectInput(
          ns("fig_format"),
          "Format",
          choices = c("SVG" = "svg", "PNG" = "png", "PDF" = "pdf"),
          selected = "pdf"
        ),
        numericInput(ns("fig_width"),  "Width (in)",  value = 8, min = 2, max = 20, step = 0.5),
        numericInput(ns("fig_height"), "Height (in)", value = 6, min = 2, max = 20, step = 0.5),
        numericInput(ns("fig_dpi"),    "DPI (PNG)",   value = 300, min = 72, max = 600, step = 50)
      )
    ),

    bslib::card(
      bslib::card_header(
        class = "d-flex align-items-center gap-2",
        bsicons::bs_icon("download"), "Downloads"
      ),
      bslib::card_body(
        h6("Data (CSV / RDS)"),
        p(class = "text-muted small",
          "Exports use the app’s internal list format (counts, metadata, coordinates). Count matrix is capped to 5000 genes for CSV size."),
        div(
          class = "d-flex flex-wrap gap-2 mb-3",
          downloadButton(ns("dl_meta"),   "Metadata (.csv)", class = "btn-sm btn-outline-primary"),
          downloadButton(ns("dl_coords"), "Coordinates (.csv)", class = "btn-sm btn-outline-primary"),
          downloadButton(ns("dl_counts"), "Counts subset (.csv)", class = "btn-sm btn-outline-primary"),
          downloadButton(ns("dl_rds"),    "Full object (.rds)", class = "btn-sm btn-outline-secondary")
        ),
        hr(),
        h6("Quick figures"),
        uiOutput(ns("quick_export_buttons"))
      )
    )
  )
}

exportServer <- function(id, data_manager) {
  moduleServer(id, function(input, output, session) {
    obj <- reactive({ data_manager$active_obj() })

    output$dl_meta <- downloadHandler(
      filename = function() "metadata.csv",
      content  = function(file) {
        o <- obj()
        shiny::req(o)
        utils::write.csv(o$metadata, file, row.names = TRUE)
      }
    )

    output$dl_coords <- downloadHandler(
      filename = function() "coordinates.csv",
      content  = function(file) {
        o <- obj()
        shiny::req(o, o$coords)
        utils::write.csv(o$coords, file, row.names = TRUE)
      }
    )

    output$dl_counts <- downloadHandler(
      filename = function() "counts_top_genes.csv",
      content  = function(file) {
        o <- obj()
        shiny::req(o)
        n_g <- min(5000L, nrow(o$counts))
        mat <- as.matrix(o$counts[seq_len(n_g), , drop = FALSE])
        utils::write.csv(mat, file)
      }
    )

    output$dl_rds <- downloadHandler(
      filename = function() glue::glue("spatialworkbench_{format(Sys.Date(), '%Y%m%d')}.rds"),
      content  = function(file) {
        o <- obj()
        shiny::req(o)
        saveRDS(o, file)
      }
    )

    output$quick_export_buttons <- renderUI({
      o <- obj()
      if (is.null(o)) {
        return(p(class = "text-muted small", "Load a dataset to enable figure exports."))
      }

      tagList(
        div(
          class = "d-flex flex-wrap gap-2",
          downloadButton(ns("dl_spatial_map"), "Tissue overview", class = "btn-sm btn-outline-primary"),
          downloadButton(ns("dl_qc_plot"),     "QC scatter",      class = "btn-sm btn-outline-secondary"),
          downloadButton(ns("dl_cluster_map"), "Clusters (if any)", class = "btn-sm btn-outline-success"),
          downloadButton(ns("dl_gene_list"),  "Gene names (.txt)", class = "btn-sm btn-outline-dark")
        )
      )
    })

    output$dl_spatial_map <- downloadHandler(
      filename = function() glue::glue("spatial_overview.{input$fig_format}"),
      content  = function(file) {
        o <- obj()
        shiny::req(o, o$coords)
        p <- plot_spatial_categories(
          o$coords,
          stats::setNames(rep("spot", nrow(o$coords)), rownames(o$coords)),
          title = o$name %||% "Spots"
        )
        save_plot(p, file, input)
      }
    )

    output$dl_qc_plot <- downloadHandler(
      filename = function() glue::glue("qc_plot.{input$fig_format}"),
      content  = function(file) {
        o <- obj()
        shiny::req(o, o$qc)
        p <- ggplot2::ggplot(o$qc, ggplot2::aes(x = log_counts, y = n_genes)) +
          ggplot2::geom_point(size = 0.8, alpha = 0.6) +
          ggplot2::labs(title = "QC metrics") +
          theme_spatial()
        save_plot(p, file, input)
      }
    )

    output$dl_cluster_map <- downloadHandler(
      filename = function() glue::glue("clusters.{input$fig_format}"),
      content  = function(file) {
        o <- obj()
        shiny::req(o, o$coords)
        if (!"cluster" %in% colnames(o$metadata)) {
          showNotification("No cluster column in metadata. Run clustering first.", type = "warning")
          return()
        }
        labels  <- as.character(o$metadata$cluster)
        names(labels) <- rownames(o$metadata)
        matched <- intersect(rownames(o$coords), names(labels))
        shiny::req(length(matched) > 0)
        p <- plot_spatial_categories(o$coords[matched, , drop = FALSE], labels[matched], title = "Clusters")
        save_plot(p, file, input)
      }
    )

    output$dl_gene_list <- downloadHandler(
      filename = function() "gene_list.txt",
      content  = function(file) {
        o <- obj()
        shiny::req(o)
        writeLines(rownames(o$counts), file)
      }
    )
  })
}

save_plot <- function(p, file, input) {
  fmt <- input$fig_format
  if (fmt == "png") {
    ggplot2::ggsave(file, p, width = input$fig_width, height = input$fig_height,
                    dpi = input$fig_dpi, units = "in")
  } else if (fmt == "svg") {
    ggplot2::ggsave(file, p, device = "svg", width = input$fig_width,
                    height = input$fig_height, units = "in")
  } else {
    ggplot2::ggsave(file, p, device = "pdf", width = input$fig_width,
                    height = input$fig_height, units = "in")
  }
}

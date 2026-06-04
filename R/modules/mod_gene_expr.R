# ============================================================================
# mod_gene_expr.R — Multi-gene spatial expression (single focused view)
# ============================================================================

geneExprUI <- function(id) {
  ns <- NS(id)

  bslib::layout_sidebar(
    fillable = TRUE,

    sidebar = bslib::sidebar(
      width = 300,
      title = "Gene controls",

      selectizeInput(
        ns("genes"),
        label   = "Genes (up to 6)",
        choices = NULL,
        multiple = TRUE,
        options  = list(
          maxItems    = 6,
          placeholder = "Type gene names…",
          plugins     = list("remove_button")
        )
      ),

      radioButtons(
        ns("norm"),
        label   = "Normalisation",
        choices = c("log1p" = "log1p", "Raw" = "raw", "Z-score" = "zscore"),
        inline  = TRUE
      ),

      hr(),

      downloadButton(
        ns("dl_multigene_pdf"),
        "Download figure (PDF)",
        class = "btn-sm btn-outline-primary w-100"
      ),

      p(class = "text-muted small mt-2",
        "Shows spatial maps for the selected genes. Use the Spatial tab for single-gene maps, selection, and histology.")
    ),

    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Multi-gene spatial maps"),
      bslib::card_body(
        plotly::plotlyOutput(ns("multigene_map"), height = "600px") |>
          shinycssloaders::withSpinner(type = 6, color = "#2C7BB6")
      )
    )
  )
}

geneExprServer <- function(id, data_manager) {
  moduleServer(id, function(input, output, session) {
    obj <- reactive({ data_manager$active_obj() })

    observe({
      o <- obj()
      shiny::req(o)
      updateSelectizeInput(session, "genes", choices = rownames(o$counts), server = TRUE)
    })

    expr_data <- reactive({
      o <- obj()
      shiny::req(o, length(input$genes) > 0)
      key <- cache_key("expr", o$name %||% "", input$genes, input$norm)
      with_cache(key, function() {
        get_gene_expression(o, input$genes, norm = input$norm)
      })
    })

    output$multigene_map <- plotly::renderPlotly({
      o <- obj()
      shiny::validate(
        shiny::need(!is.null(o) && !is.null(o$coords), "Load a dataset with coordinates."),
        shiny::need(length(input$genes) > 0, "Select at least one gene in the sidebar.")
      )
      edf <- expr_data()
      shiny::validate(shiny::need(!is.null(edf), "Could not read expression for the selected genes."))

      coords <- o$coords[intersect(rownames(o$coords), rownames(edf)), , drop = FALSE]
      edf    <- edf[rownames(coords), , drop = FALSE]

      genes <- colnames(edf)
      if (length(genes) == 1) {
        p <- plot_spatial_expression(
          coords, edf[[genes[1]]],
          value_lab = genes[1], palette = "Viridis",
          pt_size   = APP_CONFIG$default_point_size
        )
        return(gg_to_plotly(p))
      }

      n     <- length(genes)
      ncols <- min(3L, n)
      nrows <- ceiling(n / ncols)
      plots <- vector("list", n)

      for (i in seq_along(genes)) {
        vals <- edf[[genes[i]]]
        names(vals) <- rownames(edf)
        p <- plot_spatial_expression(
          coords, vals, title = genes[i], value_lab = "expr",
          pt_size = 0.8
        )
        plots[[i]] <- plotly::ggplotly(p, tooltip = "colour")
      }

      plotly::subplot(plots, nrows = nrows, shareX = FALSE, shareY = FALSE,
                      titleX = FALSE, titleY = FALSE)
    })

    output$dl_multigene_pdf <- downloadHandler(
      filename = function() "multigene_spatial.pdf",
      content  = function(file) {
        o <- obj()
        shiny::req(o, o$coords, length(input$genes) > 0)
        edf <- expr_data()
        shiny::req(edf)
        coords <- o$coords[intersect(rownames(o$coords), rownames(edf)), , drop = FALSE]
        edf    <- edf[rownames(coords), , drop = FALSE]
        genes  <- colnames(edf)
        if (length(genes) == 1) {
          p <- plot_spatial_expression(
            coords, edf[[genes[1]]],
            value_lab = genes[1], palette = "Viridis",
            pt_size   = APP_CONFIG$default_point_size
          )
          ggplot2::ggsave(file, p, width = 7, height = 6, device = "pdf")
          return(invisible(NULL))
        }
        plots <- lapply(genes, function(g) {
          vals <- edf[[g]]
          names(vals) <- rownames(edf)
          plot_spatial_expression(coords, vals, title = g, value_lab = "expr", pt_size = 0.7)
        })
        combined <- patchwork::wrap_plots(plots, ncol = min(3L, length(genes)))
        ggplot2::ggsave(file, combined, width = 10, height = 8, device = "pdf", limitsize = FALSE)
      }
    )
  })
}

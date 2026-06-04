# ============================================================================
# mod_about.R — About page: references, credits, and system information
# ============================================================================

aboutUI <- function(id) {
  ns <- NS(id)

  bslib::layout_columns(
    col_widths = c(7, 5),

    bslib::card(
      bslib::card_header(
        class = "d-flex align-items-center gap-2",
        bsicons::bs_icon("info-circle-fill"), "About SpatialWorkbench"
      ),
      bslib::card_body(
        h4("SpatialWorkbench v0.1.0"),
        p(class = "mb-2",
          tags$a(href = "https://dmitriizakharenko.shinyapps.io/spatialworkbench/",
                 target = "_blank", "Live app (shinyapps.io)"),
          " · ",
          tags$a(href = "https://github.com/dmitriizakharenko/SpatialWorkbench",
                 target = "_blank", "Source (GitHub)")
        ),
        p(class = "lead",
          "Shiny front-end for exploring spatial transcriptomics samples in the browser."),
        hr(),

        h5("Primary data targets"),
        div(
          class = "d-flex flex-wrap gap-1 mb-3",
          tags$span(class = "badge bg-success", "10x Visium (best tested)"),
          tags$span(class = "badge bg-secondary", "Seurat / SPE RDS (local)"),
          tags$span(class = "badge bg-secondary", "CSV / MTX / h5ad (optional)")
        ),
        p(class = "small text-muted",
          "Molecule-resolution platforms (Xenium, MERFISH, …) are not first-class here; see FEATURE_MATRIX.md."),

        h5("Shipped analysis (see docs/FEATURE_MATRIX.md)"),
        tags$ul(
          tags$li("Data loading, QC, multi-sample switching"),
          tags$li("Spatial maps: Plotly + optional Leaflet/histology; lasso selection on Plotly"),
          tags$li("Multi-gene spatial expression (up to 6 genes)"),
          tags$li("PCA, UMAP or t-SNE; Louvain or k-means on the embedding (needs igraph + spdep for Louvain)"),
          tags$li("Heuristic cluster marker table"),
          tags$li("Differential expression: Wilcoxon or t-test between metadata groups"),
          tags$li("Export: metadata, coordinates, counts subset, RDS, quick figures")
        ),

        hr(),
        h5("Key References"),
        tags$ol(
          class = "small",
          tags$li(
            "Ståhl, P.L. et al. (2016). ",
            tags$em("Visualization and analysis of gene expression in tissue sections by spatial transcriptomics."),
            " Science, 353(6294), 78–82. DOI: 10.1126/science.aaf2403"
          ),
          tags$li(
            "Hao, Y. et al. (2024). ",
            tags$em("Dictionary learning for integrative, multimodal and scalable single-cell analysis."),
            " Nature Biotechnology. DOI: 10.1038/s41587-023-01767-y  [Seurat v5]"
          ),
          tags$li(
            "Dries, R. et al. (2021). ",
            tags$em("Giotto: a toolbox for integrative analysis and visualization of spatial expression data."),
            " Genome Biology, 22, 78. DOI: 10.1186/s13059-021-02286-2"
          ),
          tags$li(
            "Palla, G. et al. (2022). ",
            tags$em("Squidpy: a scalable framework for spatial omics analysis."),
            " Nature Methods, 19, 171–178. DOI: 10.1038/s41592-021-01358-2"
          ),
          tags$li(
            "Keller, M.S. et al. (2021). ",
            tags$em("Vitessce: a framework for integrative visualization and exploration of high-dimensional biomolecular data."),
            " OSF Preprints. DOI: 10.31219/osf.io/y8thv"
          ),
          tags$li(
            "Moses, L. & Pachter, L. (2022). ",
            tags$em("Museum of spatial transcriptomics."),
            " Nature Methods, 19, 534–546. DOI: 10.1038/s41592-022-01409-2"
          ),
          tags$li(
            "Lohoff, T. et al. (2022). ",
            tags$em("Integration of spatial and single-cell transcriptomic data elucidates mouse organogenesis."),
            " Nature Biotechnology, 40, 74–85. DOI: 10.1038/s41587-021-01006-2"
          ),
          tags$li(
            "Vandereyken, K. et al. (2023). ",
            tags$em("Methods and applications for single-cell and spatial multi-omics."),
            " Nature Reviews Genetics, 24, 494–515. DOI: 10.1038/s41576-023-00580-2"
          ),
          tags$li(
            "Tanevski, J. et al. (2022). ",
            tags$em("Explainable multiview framework for dissecting spatial relationships from highly multiplexed data."),
            " Genome Biology, 23, 97. DOI: 10.1186/s13059-022-02663-5  [LIANA+]"
          )
        )
      )
    ),

    tagList(
      bslib::card(
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("hdd-stack"), "System Information"
        ),
        bslib::card_body(
          uiOutput(ns("sys_info"))
        )
      ),

      bslib::card(
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("database"), "Cache"
        ),
        bslib::card_body(
          uiOutput(ns("cache_info")),
          hr(),
          actionButton(ns("flush_cache"), "Clear Cache",
                       class = "btn-outline-danger btn-sm",
                       icon  = bsicons::bs_icon("trash3"))
        )
      ),

      bslib::card(
        bslib::card_header(
          class = "d-flex align-items-center gap-2",
          bsicons::bs_icon("boxes"), "R Packages"
        ),
        bslib::card_body(
          DT::dataTableOutput(ns("pkg_table"), height = "200px")
        )
      )
    )
  )
}

aboutServer <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    output$sys_info <- renderUI({
      tags$table(
        class = "table table-sm table-borderless mb-0",
        tags$tr(tags$th("R version"), tags$td(R.version.string)),
        tags$tr(tags$th("Platform"),  tags$td(R.version$platform)),
        tags$tr(tags$th("CPU cores"), tags$td(parallel::detectCores())),
        tags$tr(tags$th("Workers"),   tags$td(APP_CONFIG$n_workers)),
        tags$tr(tags$th("OS"),        tags$td(Sys.info()[["sysname"]]))
      )
    })

    output$cache_info <- renderUI({
      stats <- cache_stats()
      tags$table(
        class = "table table-sm table-borderless mb-0",
        tags$tr(tags$th("Cached objects"), tags$td(stats$n_keys)),
        tags$tr(tags$th("Cache size"),     tags$td(glue::glue("{stats$size_mb} / {stats$max_mb} MB")))
      )
    })

    observeEvent(input$flush_cache, {
      flush_cache()
      showNotification("Cache cleared.", type = "message", duration = 3)
    })

    output$pkg_table <- DT::renderDataTable({
      pkgs <- c("shiny", "bslib", "plotly", "leaflet", "ggplot2", "patchwork",
                "Seurat", "SpatialExperiment", "spdep", "igraph",
                "memoise", "cachem", "DT", "dplyr")
      versions <- sapply(pkgs, function(p) {
        tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
      })
      df <- data.frame(Package = pkgs, Version = versions, row.names = NULL)
      DT::datatable(df, options = list(pageLength = 10, dom = "t"), rownames = FALSE,
                    class = "table-sm")
    })
  })
}

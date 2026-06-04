# ============================================================================
# mod_clustering.R — PCA, embedding (UMAP/t-SNE), and clustering on embeddings
# ============================================================================

# ── UI ─────────────────────────────────────────────────────────────────────────

clusteringUI <- function(id) {
  ns <- NS(id)

  bslib::layout_sidebar(
    fillable = TRUE,

    sidebar = bslib::sidebar(
      width = 300,
      title = "Clustering Controls",

      bslib::accordion(
        open = "pca",

        bslib::accordion_panel(
          "1. Dimensionality Reduction",
          id   = "pca",
          icon = bsicons::bs_icon("graph-up"),

          numericInput(ns("n_hvgs"),  "# Highly variable genes", value = 2000, min = 200, max = 10000, step = 100),
          numericInput(ns("n_pcs"),   "# PCs",                   value = 30,   min = 5,   max = 100,   step = 5),
          actionButton(ns("run_pca"), "Run PCA", class = "btn-outline-primary btn-sm w-100")
        ),

        bslib::accordion_panel(
          "2. Embedding",
          id   = "embed",
          icon = bsicons::bs_icon("diagram-3"),

          selectInput(
            ns("embed_method"),
            "Method",
            choices  = c("UMAP", "tSNE"),
            selected = "UMAP"
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] === 'UMAP'", ns("embed_method")),
            numericInput(ns("umap_n_neighbors"), "n_neighbors", value = 30, min = 5, max = 100),
            numericInput(ns("umap_min_dist"),    "min_dist",    value = 0.3, min = 0.01, max = 1, step = 0.05)
          ),
          conditionalPanel(
            condition = sprintf("input['%s'] === 'tSNE'", ns("embed_method")),
            numericInput(ns("tsne_perplexity"), "Perplexity", value = 30, min = 5, max = 100)
          ),
          actionButton(ns("run_embed"), "Run Embedding", class = "btn-outline-primary btn-sm w-100")
        ),

        bslib::accordion_panel(
          "3. Clustering",
          id   = "clust",
          icon = bsicons::bs_icon("collection"),

          selectInput(
            ns("clust_method"),
            "Method",
            choices = APP_CONFIG$clustering_methods
          ),
          sliderInput(ns("resolution"), "Resolution", min = 0.1, max = 2, value = 0.5, step = 0.05),
          actionButton(ns("run_clust"), "Run Clustering", class = "btn-primary btn-sm w-100")
        )
      )
    ),

    bslib::navset_card_tab(
      full_screen = TRUE,

      bslib::nav_panel(
        "Embedding",
        bslib::card_body(
          bslib::layout_columns(
            col_widths = c(6, 6),
            div(
              h6("Colour by expression"),
              selectizeInput(ns("embed_gene"), NULL, choices = NULL, options = list(placeholder = "Gene name…")),
              plotly::plotlyOutput(ns("embed_expr"), height = "420px") |>
                shinycssloaders::withSpinner(type = 6)
            ),
            div(
              h6("Colour by cluster"),
              plotly::plotlyOutput(ns("embed_cluster"), height = "420px") |>
                shinycssloaders::withSpinner(type = 6)
            )
          )
        )
      ),

      bslib::nav_panel(
        "Spatial Clusters",
        bslib::card_body(
          bslib::layout_columns(
            col_widths = c(7, 5),
            plotly::plotlyOutput(ns("spatial_cluster_map"), height = "480px") |>
              shinycssloaders::withSpinner(type = 6),
            div(
              h6("Cluster composition"),
              plotly::plotlyOutput(ns("cluster_bar"), height = "220px"),
              hr(),
              h6("Cluster markers (top 5)"),
              DT::dataTableOutput(ns("marker_table"), height = "200px")
            )
          )
        )
      ),

      bslib::nav_panel(
        "Elbow Plot",
        bslib::card_body(
          plotly::plotlyOutput(ns("elbow_plot"), height = "420px")
        )
      )
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

clusteringServer <- function(id, data_manager) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    patch_active <- data_manager$patch_active

    obj <- reactive({ data_manager$active_obj() })

    # ── Internal state ─────────────────────────────────────────────────────────
    pca_result    <- reactiveVal(NULL)
    embed_result  <- reactiveVal(NULL)
    cluster_assignments <- reactiveVal(NULL)
    marker_genes        <- reactiveVal(NULL)

    # ── Populate gene selector ─────────────────────────────────────────────────
    observe({
      o <- obj(); req(o)
      updateSelectizeInput(session, "embed_gene", choices = rownames(o$counts), server = TRUE)
    })

    # ── PCA ────────────────────────────────────────────────────────────────────
    observeEvent(input$run_pca, {
      o <- obj(); req(o)

      withProgress(message = "Computing PCA…", value = 0.1, {
        counts <- o$counts

        # Select highly variable genes (sparse-aware when possible)
        means <- Matrix::rowMeans(counts)
        varcs <- apply(as.matrix(counts), 1L, stats::var)
        names(varcs) <- rownames(counts)
        top_hvg <- names(sort(varcs / (means + 1), decreasing = TRUE))[seq_len(input$n_hvgs)]

        incProgress(0.3, detail = "Normalising…")
        sub <- counts[top_hvg, ]
        cs  <- Matrix::colSums(counts)
        sf  <- median(cs) / cs
        nrm <- log1p(Matrix::t(Matrix::t(sub) * sf))

        incProgress(0.3, detail = "Running PCA…")
        pca <- stats::prcomp(t(as.matrix(nrm)), center = TRUE, scale. = FALSE,
                             rank. = min(input$n_pcs, nrow(nrm) - 1, ncol(nrm) - 1))
        pca_result(pca)
      })

      showNotification("PCA complete.", type = "message", duration = 3)
    })

    # ── Elbow plot ─────────────────────────────────────────────────────────────
    output$elbow_plot <- plotly::renderPlotly({
      pca <- pca_result(); req(pca)

      var_exp <- (pca$sdev^2) / sum(pca$sdev^2) * 100
      df      <- data.frame(PC = seq_along(var_exp), var_pct = var_exp)

      p <- ggplot2::ggplot(df[seq_len(min(50, nrow(df))), ],
                           ggplot2::aes(x = PC, y = var_pct)) +
        ggplot2::geom_line(colour = "#2C7BB6") +
        ggplot2::geom_point(colour = "#2C7BB6", size = 2) +
        ggplot2::labs(x = "Principal Component", y = "Variance explained (%)",
                      title = "PCA Elbow Plot") +
        theme_spatial()

      gg_to_plotly(p)
    })

    # ── Embedding ──────────────────────────────────────────────────────────────
    observeEvent(input$run_embed, {
      pca <- pca_result()
      o   <- obj()
      if (is.null(pca)) {
        showNotification("Run PCA first.", type = "warning"); return()
      }

      withProgress(message = glue::glue("Computing {input$embed_method}…"), value = 0.2, {
        pcs   <- pca$x[, seq_len(min(input$n_pcs, ncol(pca$x)))]

        if (input$embed_method == "UMAP") {
          if (!requireNamespace("uwot", quietly = TRUE)) {
            showNotification("Package 'uwot' required for UMAP.", type = "error")
            return()
          }
          emb <- uwot::umap(
            pcs,
            n_neighbors = input$umap_n_neighbors,
            min_dist    = input$umap_min_dist,
            n_threads   = min(4L, APP_CONFIG$n_workers)
          )
          colnames(emb) <- c("UMAP_1", "UMAP_2")
          rownames(emb) <- rownames(pcs)
        } else {
          if (!requireNamespace("Rtsne", quietly = TRUE)) {
            showNotification("Package 'Rtsne' required for tSNE.", type = "error")
            return()
          }
          res <- Rtsne::Rtsne(
            pcs, perplexity = input$tsne_perplexity, pca = FALSE, verbose = FALSE
          )
          emb <- res$Y
          colnames(emb) <- c("tSNE_1", "tSNE_2")
          rownames(emb) <- rownames(pcs)
        }

        embed_result(emb)
        emb_name <- if (input$embed_method == "UMAP") "UMAP" else "tSNE"
        patch_active(function(o) {
          if (is.null(o$embeddings) || !is.list(o$embeddings)) o$embeddings <- list()
          o$embeddings[[emb_name]] <- emb
          o
        })
      })

      showNotification(glue::glue("{input$embed_method} complete."), type = "message", duration = 3)
    })

    # ── Clustering ─────────────────────────────────────────────────────────────
    observeEvent(input$run_clust, {
      emb <- embed_result()
      o   <- obj()
      if (is.null(emb)) {
        showNotification("Run an embedding first.", type = "warning"); return()
      }

      withProgress(message = "Clustering…", value = 0.2, {
        method <- input$clust_method

        cls <- if (method == "k-means") {
          k   <- max(2L, round(input$resolution * 10))
          km  <- stats::kmeans(emb, centers = k, iter.max = 50, nstart = 10)
          as.character(km$cluster)
        } else {
          if (!requireNamespace("igraph", quietly = TRUE)) {
            showNotification("Package 'igraph' required for Louvain.", type = "error")
            return()
          }
          if (!requireNamespace("spdep", quietly = TRUE)) {
            showNotification("Package 'spdep' required for Louvain (kNN graph).", type = "error")
            return()
          }
          nb  <- build_spatial_graph(
            data.frame(x = emb[, 1], y = emb[, 2], row.names = rownames(emb)),
            method = "knn", k = 15L
          )
          adj <- spdep::nb2mat(nb, style = "B", zero.policy = TRUE)
          g   <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected")
          cl <- tryCatch(
            igraph::cluster_louvain(g, resolution = input$resolution),
            error = function(e) igraph::cluster_louvain(g)
          )
          as.character(igraph::membership(cl))
        }

        names(cls) <- rownames(emb)
        cluster_assignments(cls)

        patch_active(function(o) {
          cn <- rownames(o$metadata)
          lab <- cls[cn]
          lab[is.na(lab)] <- "unassigned"
          o$metadata$cluster <- lab
          o
        })
      })

      showNotification(
        glue::glue("Found {length(unique(cluster_assignments()))} clusters."),
        type = "message", duration = 3
      )
    })

    # ── Embedding plots ────────────────────────────────────────────────────────
    output$embed_expr <- plotly::renderPlotly({
      emb  <- embed_result(); req(emb)
      o    <- obj(); req(o, nzchar(input$embed_gene))
      expr <- get_gene_expression(o, input$embed_gene, norm = "log1p")
      req(expr)
      vals <- expr[[input$embed_gene]]; names(vals) <- rownames(expr)
      emb_df <- as.data.frame(emb[, 1:2])
      p <- plot_embedding(emb_df, vals, is_discrete = FALSE, title = input$embed_gene)
      gg_to_plotly(p)
    })

    output$embed_cluster <- plotly::renderPlotly({
      emb <- embed_result(); req(emb)
      cls <- cluster_assignments()
      if (is.null(cls)) {
        cls <- rep("unassigned", nrow(emb))
        names(cls) <- rownames(emb)
      }
      emb_df <- as.data.frame(emb[, 1:2])
      p <- plot_embedding(emb_df, cls[rownames(emb_df)], is_discrete = TRUE, title = "Clusters")
      gg_to_plotly(p)
    })

    # ── Spatial cluster map ────────────────────────────────────────────────────
    output$spatial_cluster_map <- plotly::renderPlotly({
      o   <- obj(); req(o, o$coords)
      cls <- cluster_assignments()
      if (is.null(cls)) {
        showNotification("Run clustering first.", type = "warning"); return(NULL)
      }
      matched <- intersect(rownames(o$coords), names(cls))
      p <- plot_spatial_categories(
        o$coords[matched, ], cls[matched],
        title = "Spatial Clusters"
      )
      gg_to_plotly(p)
    })

    # ── Cluster bar chart ──────────────────────────────────────────────────────
    output$cluster_bar <- plotly::renderPlotly({
      cls <- cluster_assignments(); req(cls)
      df  <- as.data.frame(table(Cluster = cls))
      cols <- make_discrete_palette(nrow(df))

      p <- ggplot2::ggplot(df, ggplot2::aes(x = reorder(Cluster, -Freq), y = Freq, fill = Cluster)) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::scale_fill_manual(values = cols, guide = "none") +
        ggplot2::labs(x = "Cluster", y = "# Spots") +
        theme_spatial()

      gg_to_plotly(p)
    })

    # ── Cluster marker genes (heuristic log2FC; not Seurat FindMarkers) ───────
    output$marker_table <- DT::renderDataTable({
      o <- obj()
      if (is.null(o)) {
        return(DT::datatable(
          data.frame(` ` = "Load a dataset first."),
          options = list(dom = "t"), rownames = FALSE, colnames = c("Status")
        ))
      }
      cls <- cluster_assignments()
      if (is.null(cls)) {
        return(DT::datatable(
          data.frame(` ` = "Run clustering to see heuristic marker genes (log2 fold-change vs other spots)."),
          options = list(dom = "t"), rownames = FALSE, colnames = c("Status")
        ))
      }
      cn <- intersect(colnames(o$counts), names(cls))
      if (length(cn) < 10) {
        return(DT::datatable(
          data.frame(` ` = "Too few spots overlap between counts and cluster labels."),
          options = list(dom = "t"), rownames = FALSE, colnames = c("Status")
        ))
      }
      tab <- compute_cluster_markers_table(o, cls[cn], n_genes_test = 400L, top_per_cluster = 8L)
      if (nrow(tab) == 0) {
        return(DT::datatable(
          data.frame(` ` = "No markers computed (check cluster sizes)."),
          options = list(dom = "t"), rownames = FALSE, colnames = c("Status")
        ))
      }
      DT::datatable(
        tab,
        options  = list(pageLength = 12, scrollX = TRUE, dom = "ftip"),
        rownames = FALSE,
        class    = "table-sm table-striped"
      ) |>
        DT::formatRound(c("log2_fc", "mean_in", "mean_out"), digits = 3)
    })

    # ── Return cluster assignments for other modules ───────────────────────────
    list(
      cluster_assignments = cluster_assignments,
      embed_result          = embed_result
    )
  })
}

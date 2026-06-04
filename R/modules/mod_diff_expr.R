# ============================================================================
# mod_diff_expr.R — Differential expression analysis between spatial groups
# ============================================================================

# ── UI ─────────────────────────────────────────────────────────────────────────

diffExprUI <- function(id) {
  ns <- NS(id)

  bslib::layout_sidebar(
    fillable = TRUE,

    sidebar = bslib::sidebar(
      width = 300,
      title = "DE Controls",

      selectInput(
        ns("group_col"),
        "Group variable",
        choices = NULL
      ),

      selectInput(ns("group_a"), "Group A (test)",    choices = NULL),
      selectInput(ns("group_b"), "Group B (reference)", choices = NULL, selected = NULL),

      helpText("Leave Group B blank to use all remaining spots as reference."),

      selectInput(
        ns("method"),
        "Test method",
        choices  = APP_CONFIG$de_methods,
        selected = "wilcox"
      ),

      numericInput(ns("min_pct"),      "Min fraction expressed", value = 0.1, min = 0, max = 1, step = 0.05),
      numericInput(ns("logfc_thresh"), "log2FC threshold",        value = 0.25, min = 0, step = 0.05),
      numericInput(ns("p_cutoff"),     "FDR cutoff",              value = 0.05, min = 0, max = 1, step = 0.01),

      hr(),

      actionButton(ns("run_de"), "Run DE Analysis",
                   class = "btn-primary w-100",
                   icon  = bsicons::bs_icon("activity")),

      hr(),

      downloadButton(ns("dl_results"), "Download Results (.csv)",
                     class = "btn-sm btn-outline-secondary w-100"),
      br(),
      downloadButton(ns("dl_volcano"),  "Download Volcano (.pdf)",
                     class = "btn-sm btn-outline-secondary w-100 mt-1")
    ),

    bslib::navset_card_tab(
      full_screen = TRUE,

      bslib::nav_panel(
        "Volcano Plot",
        bslib::card_body(
          plotly::plotlyOutput(ns("volcano"), height = "520px") |>
            shinycssloaders::withSpinner(type = 6, color = "#2C7BB6")
        )
      ),

      bslib::nav_panel(
        "Results Table",
        bslib::card_body(
          div(
            class = "d-flex justify-content-between align-items-center mb-2",
            uiOutput(ns("de_summary")),
            downloadButton(ns("dl_results2"), "CSV", class = "btn-sm btn-outline-primary")
          ),
          DT::dataTableOutput(ns("de_table"), height = "460px") |>
            shinycssloaders::withSpinner(type = 6)
        )
      ),

      bslib::nav_panel(
        "Heatmap (top genes)",
        bslib::card_body(
          sliderInput(ns("n_top"), "Top genes per group", min = 5, max = 50, value = 20, step = 5),
          plotly::plotlyOutput(ns("de_heatmap"), height = "480px") |>
            shinycssloaders::withSpinner(type = 6)
        )
      ),

      bslib::nav_panel(
        "MA Plot",
        bslib::card_body(
          plotly::plotlyOutput(ns("ma_plot"), height = "500px") |>
            shinycssloaders::withSpinner(type = 6)
        )
      )
    )
  )
}

# ── Server ────────────────────────────────────────────────────────────────────

diffExprServer <- function(id, data_manager, clustering) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns

    obj <- reactive({ data_manager$active_obj() })

    # ── Populate group controls ────────────────────────────────────────────────
    observe({
      o <- obj(); req(o)
      meta   <- o$metadata
      cat_cols <- names(which(sapply(meta, function(x) {
        (is.character(x) || is.factor(x)) && dplyr::n_distinct(x) <= 100
      })))
      updateSelectInput(session, "group_col", choices = cat_cols)
    })

    observeEvent(input$group_col, {
      o <- obj(); req(o, nzchar(input$group_col))
      lvls <- sort(unique(as.character(o$metadata[[input$group_col]])))
      updateSelectInput(session, "group_a", choices = lvls)
      updateSelectInput(session, "group_b", choices = c("(all others)" = "", lvls))
    })

    # ── DE results reactive ────────────────────────────────────────────────────
    de_results <- reactiveVal(NULL)

    observeEvent(input$run_de, {
      o <- obj(); req(o, nzchar(input$group_col))

      group_vec <- as.character(o$metadata[[input$group_col]])
      names(group_vec) <- rownames(o$metadata)

      spots_a <- names(group_vec)[group_vec == input$group_a]
      spots_b <- if (nzchar(input$group_b)) {
        names(group_vec)[group_vec == input$group_b]
      } else {
        names(group_vec)[group_vec != input$group_a]
      }

      if (length(spots_a) < 3 || length(spots_b) < 3) {
        showNotification("Need at least 3 spots per group.", type = "warning")
        return()
      }

      withProgress(message = "Running differential expression…", value = 0.1, {
        counts <- o$counts[, c(spots_a, spots_b)]
        labels <- c(rep("A", length(spots_a)), rep("B", length(spots_b)))

        # Filter genes by min fraction expressed
        pct_a <- Matrix::rowSums(counts[, seq_along(spots_a)] > 0) / length(spots_a)
        pct_b <- Matrix::rowSums(counts[, seq_along(spots_b) + length(spots_a)] > 0) / length(spots_b)
        keep  <- pmax(pct_a, pct_b) >= input$min_pct
        counts <- counts[keep, ]

        incProgress(0.2, detail = glue::glue("Testing {nrow(counts)} genes…"))

        res <- switch(
          input$method,
          "wilcox" = run_wilcox_de(counts, spots_a, spots_b),
          "t"      = run_ttest_de(counts, spots_a, spots_b),
          run_wilcox_de(counts, spots_a, spots_b)
        )

        # Add mean expression and pct columns
        res$avg_expr_a <- Matrix::rowMeans(counts[res$gene, spots_a, drop = FALSE])
        res$avg_expr_b <- Matrix::rowMeans(counts[res$gene, spots_b, drop = FALSE])
        res$pct_a      <- pct_a[res$gene]
        res$pct_b      <- pct_b[res$gene]
        res            <- res[order(res$p_adj), ]

        de_results(res)
      })

      showNotification(
        glue::glue(
          "DE complete: {sum(de_results()$p_adj < input$p_cutoff & abs(de_results()$log2FC) >= input$logfc_thresh, na.rm=TRUE)} significant genes."
        ),
        type = "message", duration = 5
      )
    })

    # ── Volcano ────────────────────────────────────────────────────────────────
    output$volcano <- plotly::renderPlotly({
      res <- de_results(); req(res)
      p   <- plot_volcano(res, fc_cutoff = input$logfc_thresh, p_cutoff = input$p_cutoff)
      gg_to_plotly(p)
    })

    # ── Results table ──────────────────────────────────────────────────────────
    output$de_table <- DT::renderDataTable({
      res <- de_results(); req(res)
      DT::datatable(
        res,
        options = list(
          pageLength = 15, scrollX = TRUE,
          dom = "Bfrtip",
          buttons = c("copy", "csv")
        ),
        class    = "table-sm table-striped",
        rownames = FALSE,
        filter   = "top"
      ) |>
        DT::formatRound(c("log2FC", "avg_expr_a", "avg_expr_b", "pct_a", "pct_b"), digits = 3) |>
        DT::formatSignif(c("p_value", "p_adj"), digits = 3) |>
        DT::formatStyle(
          "log2FC",
          color = DT::styleInterval(c(-input$logfc_thresh, input$logfc_thresh),
                                    c("#2C7BB6", "#555555", "#E74C3C"))
        )
    })

    output$de_summary <- renderUI({
      res <- de_results(); req(res)
      sig  <- res[res$p_adj < input$p_cutoff & abs(res$log2FC) >= input$logfc_thresh, ]
      n_up <- sum(sig$log2FC > 0, na.rm = TRUE)
      n_dn <- sum(sig$log2FC < 0, na.rm = TRUE)
      tagList(
        span(class = "badge bg-danger me-1",   glue::glue("{n_up} Up")),
        span(class = "badge bg-primary me-1",  glue::glue("{n_dn} Down")),
        span(class = "badge bg-secondary",     glue::glue("{nrow(res) - n_up - n_dn} NS"))
      )
    })

    # ── DE Heatmap ────────────────────────────────────────────────────────────
    output$de_heatmap <- plotly::renderPlotly({
      res <- de_results(); req(res)
      o   <- obj(); req(o)
      req(nzchar(input$group_col))

      top_genes <- c(
        head(res$gene[res$log2FC > 0][order(res$p_adj[res$log2FC > 0])], input$n_top %/% 2),
        head(res$gene[res$log2FC < 0][order(res$p_adj[res$log2FC < 0])], input$n_top %/% 2)
      )
      top_genes <- unique(top_genes[top_genes %in% rownames(o$counts)])
      req(length(top_genes) >= 2)

      clusters <- as.character(o$metadata[[input$group_col]])
      names(clusters) <- rownames(o$metadata)

      p <- plot_expression_heatmap(o$counts, clusters, top_genes)
      gg_to_plotly(p)
    })

    # ── MA plot ────────────────────────────────────────────────────────────────
    output$ma_plot <- plotly::renderPlotly({
      res <- de_results(); req(res)

      df <- data.frame(
        A         = (res$avg_expr_a + res$avg_expr_b) / 2,
        M         = res$log2FC,
        gene      = res$gene,
        sig       = res$p_adj < input$p_cutoff & abs(res$log2FC) >= input$logfc_thresh
      )

      p <- ggplot2::ggplot(df, ggplot2::aes(x = log1p(A), y = M, colour = sig, text = gene)) +
        ggplot2::geom_point(size = 0.9, alpha = 0.6) +
        ggplot2::scale_colour_manual(
          values = c("FALSE" = "#CCCCCC", "TRUE" = "#E74C3C"),
          labels = c("NS", "Significant"),
          name   = NULL
        ) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#555555") +
        ggplot2::labs(x = "log1p(Average Expression)", y = "log2 Fold Change",
                      title = "MA Plot") +
        theme_spatial()

      gg_to_plotly(p, tooltip = c("text", "x", "y"))
    })

    # ── Downloads ──────────────────────────────────────────────────────────────
    dl_csv_handler <- function() {
      downloadHandler(
        filename = function() glue::glue("DE_{input$group_a}_vs_{input$group_b}.csv"),
        content  = function(file) {
          res <- de_results(); req(res)
          utils::write.csv(res, file, row.names = FALSE)
        }
      )
    }

    output$dl_results  <- dl_csv_handler()
    output$dl_results2 <- dl_csv_handler()

    output$dl_volcano <- downloadHandler(
      filename = function() "volcano.pdf",
      content  = function(file) {
        res <- de_results(); req(res)
        p   <- plot_volcano(res, fc_cutoff = input$logfc_thresh, p_cutoff = input$p_cutoff)
        ggplot2::ggsave(file, p, width = 8, height = 6, device = "pdf")
      }
    )
  })
}

# ── DE computation helpers ────────────────────────────────────────────────────

run_wilcox_de <- function(counts, spots_a, spots_b) {
  a_mat <- as.matrix(counts[, spots_a, drop = FALSE])
  b_mat <- as.matrix(counts[, spots_b, drop = FALSE])

  genes <- rownames(counts)
  res   <- lapply(genes, function(g) {
    xa <- a_mat[g, ]
    xb <- b_mat[g, ]
    wt <- tryCatch(
      stats::wilcox.test(xa, xb, exact = FALSE),
      error = function(e) list(statistic = NA, p.value = NA)
    )
    data.frame(
      gene    = g,
      log2FC  = log2((mean(xa) + 1e-4) / (mean(xb) + 1e-4)),
      p_value = wt$p.value
    )
  })

  res_df        <- dplyr::bind_rows(res)
  res_df$p_adj  <- stats::p.adjust(res_df$p_value, method = "BH")
  res_df
}

run_ttest_de <- function(counts, spots_a, spots_b) {
  a_mat <- as.matrix(counts[, spots_a, drop = FALSE])
  b_mat <- as.matrix(counts[, spots_b, drop = FALSE])

  genes <- rownames(counts)
  res   <- lapply(genes, function(g) {
    xa <- a_mat[g, ]
    xb <- b_mat[g, ]
    tt <- tryCatch(
      stats::t.test(xa, xb),
      error = function(e) list(statistic = NA, p.value = NA)
    )
    data.frame(
      gene    = g,
      log2FC  = log2((mean(xa) + 1e-4) / (mean(xb) + 1e-4)),
      p_value = tt$p.value
    )
  })

  res_df        <- dplyr::bind_rows(res)
  res_df$p_adj  <- stats::p.adjust(res_df$p_value, method = "BH")
  res_df
}

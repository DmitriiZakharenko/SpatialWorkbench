# ============================================================================
# marker_utils.R — Fast heuristic cluster marker summaries
# ============================================================================

#' Rank genes per cluster by log2 fold-change vs other spots (mean-based)
#'
#' Intended for interactive exploration; not a substitute for Seurat FindMarkers.
#'
#' @param obj Internal spatial object
#' @param cluster_ids Named character vector (barcode -> cluster)
#' @param n_genes_test Max genes to rank (by overall mean expression)
#' @param top_per_cluster Rows per cluster in output
#' @return data.frame
#' @noRd
compute_cluster_markers_table <- function(
    obj,
    cluster_ids,
    n_genes_test = 400L,
    top_per_cluster = 8L
) {
  bc <- intersect(colnames(obj$counts), names(cluster_ids))
  if (length(bc) < 10) {
    return(data.frame(
      cluster = character(0), gene = character(0),
      log2_fc = numeric(0), mean_in = numeric(0), mean_out = numeric(0)
    ))
  }

  lab <- cluster_ids[bc]
  u   <- sort(unique(lab))

  sub <- obj$counts[, bc, drop = FALSE]
  ng  <- min(as.integer(n_genes_test), nrow(sub))
  ord <- order(Matrix::rowMeans(sub), decreasing = TRUE)[seq_len(ng)]
  sub <- sub[ord, , drop = FALSE]
  genes <- rownames(sub)

  cs <- Matrix::colSums(sub)
  sf <- stats::median(cs) / pmax(cs, 1e-6)
  nrm <- log1p(Matrix::t(Matrix::t(sub) * sf))

  rows <- list()
  for (cl in u) {
    in_i <- lab == cl
    if (sum(in_i) < 3 || sum(!in_i) < 3) next
    m_in  <- Matrix::rowMeans(nrm[, in_i, drop = FALSE])
    m_out <- Matrix::rowMeans(nrm[, !in_i, drop = FALSE])
    logfc <- log2((m_in + 1e-3) / (m_out + 1e-3))
    top <- order(logfc, decreasing = TRUE)[seq_len(min(top_per_cluster, length(logfc)))]
    for (j in top) {
      rows[[length(rows) + 1]] <- data.frame(
        cluster = cl,
        gene    = genes[j],
        log2_fc = unname(logfc[j]),
        mean_in = unname(m_in[j]),
        mean_out = unname(m_out[j]),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0) {
    return(data.frame(
      cluster = character(0), gene = character(0),
      log2_fc = numeric(0), mean_in = numeric(0), mean_out = numeric(0)
    ))
  }
  dplyr::bind_rows(rows)
}

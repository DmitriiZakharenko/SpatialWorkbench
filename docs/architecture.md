# SpatialWorkbench — architecture (simplified)

## Module graph

```
app.R
  ├── data_manager  →  owns reactive list of datasets + patch_active()
  ├── spatial_viz   →  map, selection, histology overlay
  ├── gene_expr     →  multi-gene spatial maps only
  ├── clustering    →  PCA, UMAP/t-SNE, Louvain/k-means, markers
  ├── diff_expr     →  Wilcoxon / t-test DE
  ├── export        →  tables + quick static figures
  └── about
```

Cross-module notes:

- `app_state$selections` is updated from `spatial_viz$selected_spots()` for future filtering; DE currently uses metadata columns.
- Cluster labels and embeddings are persisted with **`data_manager$patch_active()`** (see `docs/STATE.md`).

## Internal object (`list`)

```r
list(
  counts      = <sparse matrix genes × spots>,
  metadata    = <data.frame>,
  coords      = <data.frame with x, y>,
  embeddings  = list(UMAP = matrix, tSNE = matrix, ...),
  images      = <paths>,
  qc          = <per-spot QC>,
  name, tech, source, ...
)
```

## Caching

`cachem::cache_disk` under `APP_CONFIG$cache_dir`. Used for expensive repeat calls (e.g. gene-expression pulls in the Expression tab).

## Key dependencies

| Need | Packages |
|------|----------|
| Core Shiny UI | shiny, bslib, plotly, leaflet, DT, ggplot2, … |
| Louvain clustering | **igraph**, **spdep** (kNN graph on embedding) |
| UMAP / t-SNE | **uwot**, **Rtsne** |
| Optional loaders | hdf5r, SeuratObject, SpatialExperiment, anndata (reticulate) |

## Deployment

- **Local:** `shiny::runApp()` (README Quick Start).
- **Hosted:** https://dmitriizakharenko.shinyapps.io/spatialworkbench/
- `R/utils/bioc_loaders.R` is sourced locally only (excluded from the shinyapps bundle).

Redeploy/Docker helpers live in the project directory but are **gitignored** (not on GitHub).

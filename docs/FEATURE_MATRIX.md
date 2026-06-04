# Feature matrix (shipped scope)

**Live app:** https://dmitriizakharenko.shinyapps.io/spatialworkbench/  
**Limitations:** [LIMITATIONS.md](LIMITATIONS.md)

Only features listed here are exposed in the UI.

| Tab / area | Feature | Details |
|------------|---------|---------|
| **Data — Upload** | File ingest | `.h5` (10x), `.rds` (Seurat/SPE **local**), `.csv`/`.tsv`, `.mtx` (+ optional coords / histology files) |
| **Data — Upload** | QC | Mitochondrial fraction; species-specific MT regex (human, mouse, rat, zebrafish, fly, auto) |
| **Data — Upload** | Multi-sample | Up to 20 samples in session; switch active sample |
| **Data — Demo** | Mouse brain Visium | Downloads public 10x `.h5` + spatial archive (coordinates + low-res image when available) |
| **Data — Demo** | Human breast Visium | Downloads `.h5` only (no positions URL in config — map may lack coords) |
| **Spatial** | Interactive map | Plotly: colour by gene, metadata, cluster, cell-type-like column; log1p / raw / z-score |
| **Spatial** | Tile map | Leaflet; optional histology overlay |
| **Spatial** | Selection | Box / lasso on Plotly; selection summary card |
| **Spatial** | Performance | Downsample toggle for large spot counts |
| **Spatial** | Export plot | SVG, PNG, PDF from sidebar |
| **Expression** | Multi-gene maps | Up to 6 genes; shared normalisation; PDF download |
| **Clustering** | PCA | HVG count + PC count; elbow plot |
| **Clustering** | Embedding | UMAP (`uwot`) or t-SNE (`Rtsne`); stored on active object |
| **Clustering** | Clustering | Louvain (kNN on embedding, `igraph`+`spdep`) or k-means |
| **Clustering** | Outputs | Embedding plots, spatial clusters, composition bar, heuristic marker table |
| **Diff. expr.** | Tests | Wilcoxon or t-test between metadata groups |
| **Diff. expr.** | Plots / table | Volcano, MA, results DT, top-gene heatmap; CSV / volcano PDF |
| **Export** | Tables | Metadata, coordinates, counts subset (≤5000 genes), full internal RDS |
| **Export** | Quick figures | Tissue overview, QC, cluster map (if clusters exist) |
| **About** | Info | Version, references, loaded packages, disk cache clear |

## Not shipped (removed or never wired)

- Spatial statistics tab (Moran, LISA, async SVG scan)
- Spatial domain detection on tissue graph
- Leiden / hierarchical clustering UI
- Persistent user accounts or project database
- Xenium / MERFISH-first layouts

## Cloud (shinyapps.io) vs local

| Feature | Local | Cloud |
|---------|-------|-------|
| All tabs / UI | Yes | Yes |
| Demo mouse brain | Yes | Usually (RAM/network) |
| Seurat / SPE `.rds` | Yes | No |
| `.h5ad` | If `anndata` installed | No |

See [LIMITATIONS.md](LIMITATIONS.md).

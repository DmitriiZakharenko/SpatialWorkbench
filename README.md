# SpatialWorkbench

[![R ≥ 4.2](https://img.shields.io/badge/R-%E2%89%A54.2-276DC3?logo=r)](https://www.r-project.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](LICENSE)
[![Live app](https://img.shields.io/badge/Live%20app-shinyapps.io-success)](https://dmitriizakharenko.shinyapps.io/spatialworkbench/)

**SpatialWorkbench** is an R **Shiny** application for exploring spatial transcriptomics in the browser: load count matrices with tissue coordinates, visualise expression on histology, run PCA / embedding / clustering, compare groups with differential expression, and export results.

**Live demo:** https://dmitriizakharenko.shinyapps.io/spatialworkbench/

---

## Contents

- [Overview](#overview)
- [Quick start](#quick-start)
- [Installation](#installation)
- [Typical workflow](#typical-workflow)
- [Features by tab](#features-by-tab)
- [Supported data](#supported-data)
- [Outputs](#outputs)
- [Local vs hosted app](#local-vs-hosted-app)
- [Architecture](#architecture)
- [Project structure](#project-structure)
- [Demo data](#demo-data)
- [Documentation](#documentation)
- [Troubleshooting](#troubleshooting)
- [Acknowledgements](#acknowledgements)
- [Key references](#key-references)
- [Contact & license](#contact--license)

---

## Overview

SpatialWorkbench wraps common R packages (Shiny, plotly, ggplot2, Matrix, optional Seurat / Bioconductor loaders) behind a **modular tabbed UI**. Each sample is stored internally as a named list (counts, coordinates, metadata, embeddings, optional images). Modules communicate through a shared `data_manager` object; updates to the active sample use `patch_active()` so cluster labels and embeddings stay consistent across tabs.

The app targets **10x Visium–style** spot data first. Other formats (CSV/MTX, Seurat/SPE RDS, optional AnnData) are supported where noted below.

**Version:** 0.1.0

---

## Quick start

```bash
git clone https://github.com/dmitriizakharenko/SpatialWorkbench.git
cd SpatialWorkbench

Rscript install_packages.R

Rscript -e "shiny::runApp('.', port = 4321, launch.browser = TRUE)"
```

1. Browser opens at `http://127.0.0.1:4321`.
2. Go to **Data → Demo → Mouse Brain (Visium) → Load Demo Dataset** (downloads public 10x data; needs network).
3. Open **Spatial**, then **Clustering** (PCA → embedding → clustering).

---

## Installation

### Requirements

- R ≥ 4.2.0
- RStudio (recommended)
- Linux: `libhdf5-dev`, `libssl-dev`, `libcurl4-openssl-dev` (for HDF5 and some dependencies)

### R packages

```bash
Rscript install_packages.R
```

This installs CRAN dependencies (Shiny, plotly, leaflet, spdep, igraph, uwot, Rtsne, hdf5r, …) and optional Bioconductor packages for **local** Seurat / SpatialExperiment `.rds` loading (`R/utils/bioc_loaders.R`).

Suggested extras for full functionality:

| Task | Packages |
|------|----------|
| Visium `.h5` demo / upload | `hdf5r` |
| Louvain clustering | `igraph`, `spdep` |
| UMAP / t-SNE | `uwot`, `Rtsne` |
| Seurat / SPE `.rds` | `SeuratObject`, `SpatialExperiment`, … |

---

## Typical workflow

```mermaid
flowchart LR
  A[Load data] --> B[QC / preview]
  B --> C[Spatial maps]
  C --> D[PCA + embedding]
  D --> E[Clustering]
  E --> F[Diff. expression]
  F --> G[Export]
```

1. **Data** — upload or demo; check QC and gene summaries.
2. **Spatial** — colour by gene or metadata; optional lasso selection on the Plotly view.
3. **Clustering** — PCA → UMAP or t-SNE → Louvain or k-means; inspect markers.
4. **Diff. expr.** — compare two groups from metadata (e.g. clusters).
5. **Export** — CSV tables, RDS snapshot, PDF/PNG figures.

Tab-by-tab details: [docs/USER_GUIDE.md](docs/USER_GUIDE.md).

---

## Features by tab

| Tab | Main capabilities |
|-----|-----------------|
| **Data** | Upload `.h5`, `.rds`, CSV/TSV, MTX; optional coordinates and histology; mitochondrial QC by species; multiple samples per session; two public Visium demos |
| **Spatial** | Plotly scatter map and Leaflet tile view; colour by gene, metadata, cluster; normalisation (log1p / raw / z-score); palettes; downsample for large N; box/lasso selection; plot download (SVG/PNG/PDF) |
| **Expression** | Side-by-side spatial maps for up to **six** genes; PDF export |
| **Clustering** | HVG selection, PCA, elbow plot; UMAP or t-SNE; Louvain (kNN on embedding) or k-means; spatial cluster map; composition bar; heuristic marker table |
| **Diff. expr.** | Wilcoxon or t-test; volcano, MA, results table, heatmap; CSV and volcano PDF |
| **Export** | Metadata, coordinates, counts subset (capped), full internal RDS; quick ggplot exports |
| **About** | Version, references, package list, disk cache control |

Full capability list: [docs/FEATURE_MATRIX.md](docs/FEATURE_MATRIX.md).

---

## Supported data

| Format | Extension | Local | Hosted (shinyapps.io) |
|--------|-----------|-------|------------------------|
| 10x Visium HDF5 | `.h5` | Yes | Yes |
| 10x MEX | `matrix.mtx` + barcodes + features | Yes | Yes |
| Count matrix | `.csv`, `.tsv` | Yes | Yes |
| Seurat / SeuratObject | `.rds` | Yes | No |
| SpatialExperiment | `.rds` | Yes | No |
| AnnData | `.h5ad` | If `anndata` installed | No |

Upload `tissue_positions_list.csv` and `tissue_lowres_image.png` when they are not embedded in the main file.

Prepare a cached Visium object locally: [data/demo/prepare_visium.R](data/demo/prepare_visium.R).

---

## Outputs

- **Interactive:** Plotly (pan, zoom, hover, selection), Leaflet tiles
- **Tables:** DT in the app; CSV from Export
- **Static:** ggplot2 → PDF, PNG, SVG (Spatial sidebar and Export tab)
- **Objects:** internal list saved as `.rds` from Export

---

## Local vs hosted app

| | Your machine | shinyapps.io |
|---|--------------|--------------|
| URL | `http://127.0.0.1:4321` | [spatialworkbench](https://dmitriizakharenko.shinyapps.io/spatialworkbench/) |
| Seurat / SPE `.rds` | Yes (Bioconductor) | No |
| Session data | Until R stops | Lost after instance sleeps |
| Heavy Visium demo | Usually fine | May fail on 1 GB free tier |

Details: [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

---

## Architecture

```mermaid
flowchart TD
    appR[app.R] --> globalR[global.R]
    globalR --> config[R/config.R]
    globalR --> utils[R/utils/]
    globalR --> modules[R/modules/]

    appR --> dataMgr[mod_data_manager]
    appR --> spatial[mod_spatial_viz]
    appR --> expr[mod_gene_expr]
    appR --> clust[mod_clustering]
    appR --> de[mod_diff_expr]
    appR --> export[mod_export]

    dataMgr -->|active sample list| spatial
    dataMgr --> clust
    dataMgr --> de
```

- **Entry:** `app.R` (UI + server), `global.R` (libraries, `source()` modules).
- **State:** `data_manager$patch_active()` — see [docs/STATE.md](docs/STATE.md).
- **Internal object:** counts (genes × spots), `coords`, `metadata`, `embeddings`, `images`, `qc`, …

More detail: [docs/architecture.md](docs/architecture.md).

---

## Project structure

```
SpatialWorkbench/
├── app.R                 # Shiny UI and server
├── global.R              # Package load, source R/
├── install_packages.R    # Dependency installer
├── DESCRIPTION
├── R/
│   ├── config.R          # Theme, demo URLs, limits
│   ├── modules/          # One file per tab
│   └── utils/            # Loaders, plots, spatial helpers
│       └── bioc_loaders.R   # Seurat/SPE (local only; not on shinyapps bundle)
├── www/                  # CSS, JS, logo
├── data/demo/            # prepare_visium.R, README
└── docs/                 # User guide, limitations, AI log, …
```

Deploy scripts and Docker files are kept locally only ([`.gitignore`](.gitignore)).

---

## Demo data

| Demo | Source | Notes |
|------|--------|--------|
| Mouse brain (Visium) | [10x Genomics](https://www.10xgenomics.com/datasets) (CC BY 4.0) | `.h5` + spatial tarball; best-tested |
| Human breast (Visium) | 10x public set | `.h5` only in-app — coordinates may be missing |

In the app: **Data → Demo → Load Demo Dataset** (~30 s first time).

---

## Documentation

| Document | Description |
|----------|-------------|
| [docs/USER_GUIDE.md](docs/USER_GUIDE.md) | Tab-by-tab usage |
| [docs/FEATURE_MATRIX.md](docs/FEATURE_MATRIX.md) | Everything exposed in the UI |
| [docs/LIMITATIONS.md](docs/LIMITATIONS.md) | Scope, statistics caveats, cloud vs local |
| [docs/STATE.md](docs/STATE.md) | Reactive state and `patch_active()` |
| [docs/architecture.md](docs/architecture.md) | Module graph and dependencies |
| [docs/AI_PROMPTS_LOG.md](docs/AI_PROMPTS_LOG.md) | Log of AI-assisted development (permitted for this project) |

---

## Troubleshooting

| Problem | What to try |
|---------|-------------|
| Port 4321 in use | `lsof -ti :4321 \| xargs kill -9` |
| Demo download fails | Check network; or `Rscript data/demo/prepare_visium.R` and upload `.rds` locally |
| Empty spatial map | Add `tissue_positions_list.csv`; verify barcode column |
| HDF5 `duplicate row.names` | Restart app (loader deduplicates gene symbols) |
| Louvain disabled | `install.packages(c("igraph", "spdep"))` |
| Seurat `.rds` on shinyapps | Use local app or upload `.h5` / CSV instead |

---

## Acknowledgements

Built with [Shiny](https://shiny.posit.co/), [bslib](https://rstudio.github.io/bslib/), [plotly](https://plotly.com/r/), [ggplot2](https://ggplot2.tidyverse.org/), [leaflet](https://rstudio.github.io/leaflet/), [Seurat](https://satijalab.org/seurat/) / [SpatialExperiment](https://bioconductor.org/packages/SpatialExperiment) (local loaders), [spdep](https://r-spatial.github.io/spdep/) / [igraph](https://igraph.org/) (Louvain), and [10x Genomics](https://www.10xgenomics.com/) public Visium data for the demo.

## Key references

The same list appears in the app under **About → Key References**.

1. Ståhl, P.L. et al. (2016). *Visualization and analysis of gene expression in tissue sections by spatial transcriptomics.* Science, 353(6294), 78–82. [DOI: 10.1126/science.aaf2403](https://doi.org/10.1126/science.aaf2403)
2. Hao, Y. et al. (2024). *Dictionary learning for integrative, multimodal and scalable single-cell analysis.* Nature Biotechnology. [DOI: 10.1038/s41587-023-01767-y](https://doi.org/10.1038/s41587-023-01767-y) (Seurat v5)
3. Dries, R. et al. (2021). *Giotto: a toolbox for integrative analysis and visualization of spatial expression data.* Genome Biology, 22, 78. [DOI: 10.1186/s13059-021-02286-2](https://doi.org/10.1186/s13059-021-02286-2)
4. Palla, G. et al. (2022). *Squidpy: a scalable framework for spatial omics analysis.* Nature Methods, 19, 171–178. [DOI: 10.1038/s41592-021-01358-2](https://doi.org/10.1038/s41592-021-01358-2)
5. Keller, M.S. et al. (2021). *Vitessce: a framework for integrative visualization and exploration of high-dimensional biomolecular data.* OSF Preprints. [DOI: 10.31219/osf.io/y8thv](https://doi.org/10.31219/osf.io/y8thv)
6. Moses, L. & Pachter, L. (2022). *Museum of spatial transcriptomics.* Nature Methods, 19, 534–546. [DOI: 10.1038/s41592-022-01409-2](https://doi.org/10.1038/s41592-022-01409-2)
7. Lohoff, T. et al. (2022). *Integration of spatial and single-cell transcriptomic data elucidates mouse organogenesis.* Nature Biotechnology, 40, 74–85. [DOI: 10.1038/s41587-021-01006-2](https://doi.org/10.1038/s41587-021-01006-2)
8. Vandereyken, K. et al. (2023). *Methods and applications for single-cell and spatial multi-omics.* Nature Reviews Genetics, 24, 494–515. [DOI: 10.1038/s41576-023-00580-2](https://doi.org/10.1038/s41576-023-00580-2)
9. Tanevski, J. et al. (2022). *Explainable multiview framework for dissecting spatial relationships from highly multiplexed data.* Genome Biology, 23, 97. [DOI: 10.1186/s13059-022-02663-5](https://doi.org/10.1186/s13059-022-02663-5) (LIANA+)

---

## Contact & license

**Dmitrii Zakharenko** — dmitrii.zakharenko@uniklinik-freiburg.de · [@dmitriizakharenko](https://github.com/dmitriizakharenko) · University of Freiburg

**License:** [GPL-3.0](LICENSE)

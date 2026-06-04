# SpatialWorkbench — User Guide

**Version:** 0.1.0 | **Live app:** https://dmitriizakharenko.shinyapps.io/spatialworkbench/

Tab-by-tab guide for the **current** UI. Capability list: [FEATURE_MATRIX.md](FEATURE_MATRIX.md). Limits: [LIMITATIONS.md](LIMITATIONS.md).

---

## Table of contents

1. [Overview](#1-overview)
2. [Data](#2-data)
3. [Spatial map](#3-spatial-map)
4. [Expression](#4-expression)
5. [Clustering](#5-clustering)
6. [Differential expression](#6-differential-expression)
7. [Export](#7-export)
8. [About](#8-about)
9. [Limitations](#9-limitations)

---

## 1. Overview

Navigation: **Data → Spatial → Expression → Clustering → Diff. Expr. → Export → About**.

Most tabs use a **left sidebar** (controls) and **main panel** (plots/tables). Interactive maps use **Plotly** unless noted.

---

## 2. Data

### Upload

| Input | Notes |
|-------|--------|
| `.h5` | 10x Visium-style HDF5 count matrix |
| `.rds` | Seurat or SpatialExperiment (**local install** with Bioconductor) |
| `.csv` / `.tsv` | Count matrix (cells × genes) |
| `.mtx` | 10x MEX folder (matrix + barcodes + features) |
| Optional | `tissue_positions_list.csv`, histology PNG |

- **MT genes for QC:** species preset or auto-detect for mitochondrial fraction.
- **Load Dataset** registers the sample; preview tabs show metadata, QC, gene stats.

### Demo

| Dataset | Behaviour |
|---------|-----------|
| **Mouse Brain (Visium)** | Downloads public 10x `.h5` + spatial tarball (coordinates + low-res image when extract succeeds) |
| **Human Breast Cancer** | Downloads `.h5` only — spatial coordinates may be missing |

Requires network. On [shinyapps.io](https://dmitriizakharenko.shinyapps.io/spatialworkbench/) large downloads may fail on the free tier (RAM/timeout).

### Samples

- Switch **active** sample in the list.
- **Remove Selected** drops samples from the session (not from disk).

---

## 3. Spatial map

### Views

- **Interactive (Plotly):** pan, zoom, hover, **box/lasso selection**.
- **Tile (Leaflet):** normalised coordinates; optional histology overlay.

### Colour by

- **Gene** — search/select gene; normalisation log1p / raw / z-score.
- **Metadata** — any column; numeric → continuous scale.
- **Cluster** — needs `metadata$cluster` (run Clustering first).
- **Cell type** — first column whose name matches cell-type patterns.

### Display

- Palette, point size, transparency, flip Y, optional histology (Leaflet), **downsample** for large N.

### Selection

On **Interactive** view: toolbar **Box select** or **Lasso select** → **Selection / Context** card (continuous layers). **Clear Selection** resets.

---

## 4. Expression

- Up to **six** genes (`selectize`).
- Normalisation: log1p, raw, z-score.
- Grid of spatial maps; **Download figure (PDF)**.

---

## 5. Clustering

Sequential workflow: **PCA → Embedding → Clustering**.

### PCA

- Highly variable genes + number of PCs → **Run PCA**.
- **Elbow plot** tab: variance per PC.

### Embedding

- **UMAP** (`uwot`) or **t-SNE** (`Rtsne`) with sidebar parameters.
- **Run Embedding** saves `embeddings$UMAP` or `embeddings$tSNE` on the active object.

### Clustering

- **Louvain:** kNN graph in embedding space (`igraph`, `spdep`); resolution when supported.
- **k-means:** resolution slider maps to approximate **k**.
- **Run Clustering** writes `metadata$cluster` via `patch_active()`.

### Outputs

- Tabs: embedding by gene/cluster, spatial clusters, elbow, composition bar, **marker table** (heuristic log2FC — not Seurat `FindMarkers`).

---

## 6. Differential expression

1. Categorical **metadata column** (e.g. `cluster`).
2. **Group A** vs **Group B** (empty B = all other spots).
3. **Wilcoxon** or **t-test**; fraction expressed, log2FC and FDR cutoffs.
4. **Run DE Analysis** → Volcano, table, heatmap, MA plot; download CSV / volcano PDF.

---

## 7. Export

**Data**

- Metadata CSV, coordinates CSV, counts subset CSV (gene cap), full internal object RDS.

**Quick figures**

- Format/size/DPI; downloads for tissue overview, QC, cluster map (if clusters exist).

---

## 8. About

- Version, scope summary, references, **Clear cache**, loaded R packages table.

---

## 9. Limitations

| Topic | Summary |
|-------|---------|
| Purpose | Quick exploration in the browser, not a full analysis pipeline |
| Statistics | Simplified DE and cluster markers; no pseudobulk or spatial stats tab |
| Cloud vs local | [LIMITATIONS.md](LIMITATIONS.md) — Seurat/SPE `.rds` local only |
| Scale | Downsample for >~15k spots; full distance matrix capped at 5000 spots |
| Session | shinyapps.io does not persist uploads between restarts |

**Suggested local packages:** `hdf5r`, `spdep`, `igraph`, `uwot` or `Rtsne`; Bioconductor for Seurat/SPE RDS.

---

## General tips

- Run **Clustering** before colouring Spatial map by cluster.
- If the map is empty after upload, add `tissue_positions_list.csv`.
- For reproducibility, set R seeds before `runApp()` if you need stricter control than app defaults.

# SpatialWorkbench — limitations

**Version:** 0.1.0 | **Live app:** [dmitriizakharenko.shinyapps.io/spatialworkbench](https://dmitriizakharenko.shinyapps.io/spatialworkbench/)

This document states what the app **does not** do and where **local** vs **hosted** behaviour differs.

---

## Product scope

| In scope | Out of scope |
|----------|--------------|
| Visium-style exploration in the browser | Production pipelines, multi-user servers, long-term data storage |
| One sample list per R session | Persistent database between shinyapps visits |

---

## Local installation vs shinyapps.io

| Capability | Local (after `install_packages.R`) | [Live app](https://dmitriizakharenko.shinyapps.io/spatialworkbench/) |
|------------|-----------------------------------|----------------------------------------------------------------------|
| UI, all tabs | Yes | Yes |
| **Demo → Mouse Brain (Visium)** | Yes (downloads ~150 MB; needs network) | Yes if `hdf5r` + RAM allow; may fail on free tier (1 GB) |
| **Demo → Human Breast** | Counts from `.h5`; **no** bundled positions URL — spatial map may be empty unless you add coordinates | Same |
| Upload **10x `.h5`** | Yes | Yes if server has `hdf5r` |
| Upload **CSV / MTX** + coordinates file | Yes | Yes |
| Upload **Seurat / SPE `.rds`** | Yes (`R/utils/bioc_loaders.R` sourced) | **No** — Bioconductor stack not deployed (avoids server build failures) |
| Upload **`.h5ad`** | Only if `anndata` installed locally | Not deployed |
| Session storage | In-memory for R session | **No disk persistence** — reload loses uploads |
| Upload size | Configurable (`APP_CONFIG$max_upload_mb`, default 500 MB) | shinyapps.io bundle/plan limits |

---

## Data and loaders

- **Best tested:** 10x Visium V1 mouse brain (demo + HDF5 loader).
- **Seurat v4/v5 RDS:** needs `SeuratObject` locally; v5 counts via `layer = "counts"` with slot fallback.
- **SpatialExperiment RDS:** needs Bioconductor locally.
- **Visium spatial layout:** demo mouse brain downloads `positions_url` + optional low-res PNG; other demos may lack coordinates.
- **Gene symbols:** duplicate symbols in 10x feature files are made unique (`make.unique()`); Ensembl IDs preserved where already unique.
- **AnnData:** optional; requires `anndata` (and often Python stack) — not part of cloud deploy.

---

## Analysis limitations

| Feature | Limitation |
|---------|------------|
| **Clustering markers** | Heuristic log2FC vs rest — **not** Seurat `FindMarkers`, **not** spatially aware |
| **DE** | Wilcoxon or t-test per gene on selected metadata groups — not pseudobulk, not mixed models |
| **Louvain** | kNN graph in **embedding** space (not physical tissue graph); needs `igraph` + `spdep` |
| **UMAP / t-SNE** | Optional packages `uwot`, `Rtsne`; embedding parameters are UI defaults only |
| **Spatial selection** | Lasso/box on **Plotly** view only; Tile/Leaflet view does not drive the same selection summary |
| **Distance matrix** | Full pairwise spot distances refused above `max_spots_full_dist` (5000) — see `R/config.R` |
| **Large datasets** | Use **Downsample** on spatial maps above ~15k spots; Plotly can still be slow |

---

## Performance and hosting

- **shinyapps.io free tier:** 1 GB RAM, instance sleeps after inactivity (~15 min), cold start 30–60 s.
- **Demo download** in the browser can timeout or OOM on small instances — run locally if the hosted demo fails.
- **Docker / redeploy scripts:** optional local files (not in the public GitHub repo; see `.gitignore`).

---

## Dependencies (suggested for full local use)

| Task | Packages |
|------|----------|
| Visium HDF5 demo | `hdf5r` |
| Louvain | `igraph`, `spdep` |
| UMAP / t-SNE | `uwot`, `Rtsne` |
| Seurat / SPE RDS | Bioconductor: `SeuratObject`, `SpatialExperiment`, … (`install_packages.R`) |

---

## Known issues / workarounds

| Issue | Workaround |
|-------|------------|
| Port 4321 in use locally | `lsof -ti :4321 \| xargs kill -9` |
| Empty spatial map after upload | Upload `tissue_positions_list.csv`; check barcode column |
| `duplicate row.names` on HDF5 | Fixed in loader — restart app |
| Redeploy to shinyapps.io | Use local `deploy.R` / RStudio Publish (not tracked on GitHub) |
| Do not commit `manifest.json` | Causes shinyapps checksum errors if hand-edited |

---

## Documentation map

| Doc | Purpose |
|-----|---------|
| [USER_GUIDE.md](USER_GUIDE.md) | Tab-by-tab usage |
| [FEATURE_MATRIX.md](FEATURE_MATRIX.md) | Shipped features only |
| [STATE.md](STATE.md) | Reactive state / `patch_active()` |

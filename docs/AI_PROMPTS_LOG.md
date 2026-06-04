# AI prompts log

**Project:** SpatialWorkbench  
**Author:** Dmitrii Zakharenko  
**Tool:** Cursor IDE (Claude Sonnet 4.6)  
**Note:** Use of AI was permitted for this project. This file lists the main prompts and what they changed.

## How AI was used

Dmitrii Zakharenko designed the module layout and wrote the core R/Shiny code (tabs, `data_manager`, loaders, clustering/DE, Visium demo URLs). The assistant mainly reviewed drafts, suggested fixes, and helped with `www/` styling, deployment blockers, and documentation. Changes were checked by running the app locally and on shinyapps.io where relevant.

Throughout the project, part of the assistant’s brief was to **notice and record prompts that actually moved the codebase**—reviews that led to a merge-worthy fix, a doc section, or a deploy change—not every chat line. When a round shipped, the table below was updated so instructors could see *what was asked* and *what changed*. Late in the build we also used AI to **sanity-check the analysis path** (load → QC → spatial → PCA → embedding → clustering → DE) and to suggest **short inline comments** plus `STATE.md` / architecture notes where the reactive order is easy to misread without having written the modules.

---

## Prompt log

| # | What I built first | Prompt (summary) | Outcome |
|---|-------------------|------------------|---------|
| 1 | Module layout Data → Spatial → Expression → Clustering → DE | Review skeleton; trim scope; reactive state for cluster labels across tabs | `docs/architecture.md`, reactive plan |
| 2 | Clustering → metadata | DE still wrong groups — trace reactive graph; minimal fix | `patch_active()` in data manager |
| 3 | `get_gene_expression()` | Check barcodes / Seurat v5 edge cases on my fixtures | `R/utils/data_utils.R` |
| 4 | Basic UI | Polish CSS/JS under `www/` only; keep `ns()` ids | `custom.css`, `custom.js` |
| 5 | First docs | Align README / USER_GUIDE / FEATURE_MATRIX with real UI | Doc updates |
| 6 | HDF5 loader | Fix `duplicate row.names` on 10x symbols | Loader fix |
| 7 | Spatial upload | Empty map with good counts — review join keys | Validation in `spatial_utils.R` |
| 8 | Clustering PCA | Guard zero-variance genes; user message in UI | `mod_clustering.R` |
| 9 | Rename to SpatialWorkbench | Grep old names; rename checklist | Repo-wide rename |
| 10 | Install / Docker files | Review optional Bioconductor in install script | Local deploy docs (gitignored) |
| 11 | State comments | Document `patch_active()` per module | `docs/STATE.md` |
| 12 | Trim extra tabs | Match FEATURE_MATRIX to shipped UI | `FEATURE_MATRIX.md` |
| 13 | README + shinyapps | Check publish readiness; README + live URL + this log | Public README, hosted app |
| 14 | `mod_spatial_viz` | Plotly vs Leaflet roles; downsampling toggle for large N | Spatial tab behaviour, perf note in docs |
| 15 | Plotly selection | Box/lasso selection — review event wiring and summary card | `mod_spatial_viz.R` selection outputs |
| 16 | `mod_gene_expr` | Up to 6 genes, shared normalisation — review reactive deps | Expression tab plots + PDF export |
| 17 | `mod_diff_expr` | Wilcoxon / t-test + volcano — validate group columns and empty states | DE tab guards + notifications |
| 18 | `mod_export` | Cap counts export (5000 genes), RDS bundle — review what leaks memory | `mod_export.R`, README outputs table |
| 19 | Demo Visium loaders | Mouse brain vs human breast URLs; cache dir — review failure messages | `mod_data_manager.R`, demo config |
| 20 | QC / MT% | Species-specific mitochondrial regex — any missing organisms? | `validation_utils.R` / upload QC |
| 21 | Multi-sample (≤20) | Switch active sample without dropping embeddings — review `patch_active` usage | Data manager sample list |
| 22 | `global.R` startup | Defer Seurat/SPE until needed so cloud bundle is smaller | Lazy load; `bioc_loaders.R` local-only |
| 23 | shinyapps deploy | `SparseArray` / manifest checksum errors — minimal bundle strategy | No `manifest.json` in deploy; exclude heavy bioc from bundle |
| 24 | `mod_about` | Version, package list, cache clear — copy and links for live vs GitHub | About tab + README links |
| 25 | LIMITATIONS | Table local vs shinyapps (RDS, `.h5ad`, RAM, session persistence) | `docs/LIMITATIONS.md` |
| 26 | Troubleshooting README | Common errors (PCA, packages, demo download) from my test notes | README troubleshooting section |
| 27 | GitHub publish | What should stay local (`deploy.R`, `scripts/`, tests) — review `.gitignore` | `.gitignore` for public repo |
| 28 | Ingest → DE pipeline | Walk module order; where are guards/comments thin for the next reader? | Comments in data/clustering paths; `docs/STATE.md` bullets |
| 29 | USER_GUIDE vs code | Upload → map → cluster → DE steps — match prose to real button order | `USER_GUIDE.md` workflow section |
| 30 | Prompt log audit | Compare shipped tabs/docs to this table; anything missing from the record? | Extra rows (#14–27), representative list below |

---

## Representative prompts (English)

### Architecture and data flow

1. *I drafted the modular Shiny skeleton (`data_manager` → spatial → clustering → DE). Review it for blind spots and list improvements so cluster labels stay consistent across tabs.*

2. *After clustering, DE still sees the wrong groups — here is my reactive graph. Where is the mutation lost? Suggest a minimal centralised fix.*

3. *I implemented `get_gene_expression()` — review alignment with barcodes and Seurat v5; suggest fixes only where needed.*

4. *I support up to 20 samples per session. Review how switching the active sample interacts with `patch_active()` so PCA/clusters do not attach to the wrong object.*

### Loaders, QC, and spatial

5. *HDF5 load throws duplicate row.names — review my loader and suggest a minimal fix.*

6. *Spatial map is empty after upload — review coordinate join logic and list what to check.*

7. *I added mitochondrial QC with species-specific MT gene patterns. Review the regex list and whether auto-detect is safe for mixed symbols.*

8. *Human breast Visium demo only has `.h5` in my config — document why the map may lack coordinates and what the user should upload instead.*

### Analysis modules

9. *Clustering: PCA fails on zero-variance genes — suggest a guard and a short UI message, not a silent error.*

10. *Louvain path uses kNN + `igraph`/`spdep`. Review dependency checks and whether embedding must exist before clustering.*

11. *Spatial tab: I have Plotly scatter and Leaflet tiles. Review when to downsample spots and whether selection events can fire too often on large N.*

12. *Expression tab: up to six genes with shared normalisation (log1p / raw / z-score). Check reactive invalidation when the active sample changes.*

13. *DE tab: Wilcoxon and t-test between metadata groups. Review empty-group handling and whether volcano labels need a fold-change floor.*

### Export, UI, and docs

14. *I do not maintain CSS/JS — improve visuals under `www/` only; keep existing `ns()` ids.*

15. *Export sidebar: metadata, coords, capped counts matrix, internal RDS. Flag anything that could OOM on shinyapps free tier.*

16. *I wrote the docs — reconcile README / USER_GUIDE / FEATURE_MATRIX with the tabs that actually ship.*

17. *Draft LIMITATIONS.md: local vs hosted for Seurat RDS, `.h5ad`, demo RAM, and no persistence on shinyapps.*

18. *Check if the project is ready to publish (README, runnable scripts, AI log, shinyapps.io) and list gaps.*

### Deployment and repository

19. *shinyapps.io build fails on Bioconductor `SparseArray` when the full tree installs. Suggest the smallest change so deploy still serves `.h5` demo — I can keep Seurat loaders local only.*

20. *Custom `manifest.json` gives checksum mismatch on rsconnect bundle. Should I drop manifest upload and rely on default dependency resolution?*

21. *Review `.gitignore` for a public GitHub repo: keep `deploy.R`, `scripts/verify_submission.R`, and internal deploy docs local; ship user-facing docs and `AI_PROMPTS_LOG.md`.*

### Pipeline, comments, and log completeness

22. *Follow my wired path from upload/QC through PCA, embedding, clustering, and DE. Point out steps where a one-line comment or a `STATE.md` note would save someone misreading the reactives.*

23. *I updated the Visium ingest and demo loaders — check that USER_GUIDE and FEATURE_MATRIX still describe the same order of operations as the Data tab.*

24. *Here is my draft prompt log before submission. Cross-check it against the repo (modules + docs): are all review rounds that changed behaviour listed, or are there gaps (deploy, loaders, export caps, log maintenance itself)? Suggest missing one-line rows only where something real shipped.*

---

## Project links

| Item | Location |
|------|----------|
| Live Shiny app | https://dmitriizakharenko.shinyapps.io/spatialworkbench/ |
| Source code | Repository root; start with `app.R`, `global.R`, `R/` |
| This log | `docs/AI_PROMPTS_LOG.md` |

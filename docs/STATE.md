# Application state model

## Owner: `dataManagerServer`

- **`datasets`**: `reactiveVal(list())` — one list entry per loaded sample (internal spatial object).
- **`active_idx`**: `reactiveVal(integer)` — index of the sample shown in all tabs.
- **`active_obj`**: `reactive` — `datasets()[[active_idx()]]` (read-only view).

## Mutations

Modules must **not** assign into `obj <- data_manager$active_obj()` and expect persistence: that is a temporary copy.

Use **`data_manager$patch_active(function(o) { ...; o })`** to replace the active list element with a modified object. Clustering uses this to write **`metadata$cluster`** and to store **`embeddings`** (UMAP / t-SNE) on the canonical internal object.

## Legacy note

An earlier `observe()` in `app.R` attempted to sync clusters into metadata by mutating a local copy; that pattern was removed in favour of `patch_active()`.

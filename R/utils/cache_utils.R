# ============================================================================
# cache_utils.R — Persistent memoization and cache management
# ============================================================================

#' Initialise the application cache directory and cachem disk cache
#'
#' Called once from global.R at startup.
#' @return A cachem::cache_disk object
init_app_cache <- function() {
  cache_dir <- APP_CONFIG$cache_dir
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

  cachem::cache_disk(
    dir      = cache_dir,
    max_size = APP_CONFIG$cache_max_size_mb * 1024^2,
    max_age  = APP_CONFIG$cache_max_age_hours * 3600
  )
}

#' Build a deterministic cache key from arbitrary R objects
#'
#' @param ...  Objects to hash together
#' @return A 16-char hex string
cache_key <- function(...) {
  items <- list(...)
  raw   <- paste(sapply(items, function(x) {
    if (is.character(x)) x
    else if (is.numeric(x))  paste(x, collapse = "_")
    else                      rlang::hash(x)
  }), collapse = "|")
  substr(rlang::hash(raw), 1, 16)
}

#' Memoised wrapper: returns cached value or evaluates expr and caches it
#'
#' @param key    Cache key string (from cache_key())
#' @param expr   Expression to evaluate on cache miss (wrapped in a function)
#' @param cache  cachem cache object (default: APP_CACHE global)
#' @return Cached or freshly computed result
with_cache <- function(key, expr, cache = APP_CACHE) {
  if (cache$exists(key)) {
    return(cache$get(key))
  }
  result <- expr()
  cache$set(key, result)
  result
}

#' Clear all entries from the application cache
flush_cache <- function(cache = APP_CACHE) {
  cache$reset()
  invisible(NULL)
}

#' Compute cache statistics for display in the settings panel
cache_stats <- function(cache = APP_CACHE) {
  info <- cache$info()
  list(
    n_keys   = rlang::`%||%`(info$num_objects, 0L),
    size_mb  = round(rlang::`%||%`(info$size, 0) / 1024^2, 2),
    max_mb   = APP_CONFIG$cache_max_size_mb
  )
}

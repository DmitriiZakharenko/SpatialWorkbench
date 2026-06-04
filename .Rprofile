# .Rprofile — Project-level R startup options
local({
  r <- getOption("repos")
  r["CRAN"] <- "https://cloud.r-project.org"
  options(repos = r)
})

# Prefer renv if available (for reproducible environments)
if (file.exists("renv/activate.R")) {
  source("renv/activate.R")
}

# Shiny dev mode settings
if (interactive()) {
  options(
    shiny.autoreload       = TRUE,
    shiny.autoreload.interval = 1500,
    shiny.launch.browser   = TRUE
  )
}

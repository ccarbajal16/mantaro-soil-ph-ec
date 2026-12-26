# Shared settings and helpers. All scripts run from the repository root.
suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(ggplot2)
})

for (folder in c("figures", "tables", "maps", "models")) {
  dir.create(file.path("outputs", folder), recursive = TRUE, showWarnings = FALSE)
}

seeds <- c(pH = 45L, EC = 50L)

# Predictors selected for each soil property (matching layer names in covariates.tif)
predictors <- list(
  pH = c("Aspect", "BD", "Clay", "CVI", "Elevation", "EVI", "NDVI", "TRI",
         "TWI", "VWC_PWP"),
  EC = c("Aspect", "BD", "Clay", "CVI", "Elevation", "EVI", "GNDVI", "NDII",
         "NDVI", "Sand", "SAVI", "Silt", "TPI", "TRI", "TWI", "VWC_PWP",
         "VWC_SAT")
)

model_names <- c("SVM", "ANN", "RF", "XGBoost")

# Skewed EC (0.9-78.8 mS/m) is modeled on log1p scale with training-only P95
# winsorizing, then back-transformed to physical units for evaluation/mapping.
log_transform <- c(pH = FALSE, EC = TRUE)
winsorize_upper <- c(pH = NA_real_, EC = 0.95)

transform_target <- function(y, target) {
  if (isTRUE(log_transform[[target]])) log1p(y) else y
}

invert_target <- function(y, target) {
  if (!isTRUE(log_transform[[target]])) return(y)
  out <- expm1(y)
  out[out < 0] <- 0
  out
}

n_cores <- function() {
  cores <- parallel::detectCores(logical = TRUE)
  if (is.na(cores) || cores < 2L) 1L else as.integer(cores - 1L)
}

read_samples <- function() {
  st_as_sf(read.csv("data/soil_samples.csv"), coords = c("x", "y"),
           crs = 32718, remove = FALSE)
}

read_area <- function() st_read("data/study_area.gpkg", quiet = TRUE)

read_covariates <- function() {
  path <- "data/covariates.tif"
  if (!file.exists(path)) {
    stop(
      "Missing ", path, ". Download it from Zenodo (see README.md) and place ",
      "it at data/covariates.tif before running the pipeline.",
      call. = FALSE
    )
  }
  rast(path)
}

# Command-line selection of the target variable; both are run by default.
selected_targets <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0) return(c("pH", "EC"))
  match.arg(args, c("pH", "EC"), several.ok = TRUE)
}

metrics <- function(observed, predicted) {
  c(RMSE = sqrt(mean((observed - predicted)^2)),
    MAE = mean(abs(observed - predicted)),
    R2 = 1 - sum((observed - predicted)^2) /
      sum((observed - mean(observed))^2))
}

save_table <- function(x, name) {
  write.csv(x, file.path("outputs/tables", name), row.names = FALSE)
}

save_figure <- function(plot, name, width = 10, height = 7) {
  ggsave(file.path("outputs/figures", name), plot, width = width,
         height = height, dpi = 300, bg = "white")
}

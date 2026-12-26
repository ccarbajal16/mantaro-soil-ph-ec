# Figures 9, 10 and 11: spatial prediction and ensemble uncertainty maps.
# Requires R/04_models.R. Usage: Rscript R/05_maps.R [pH] [EC]
source("R/00_config.R")
suppressPackageStartupMessages({
  library(mlr3)
  library(mlr3learners)
  library(mlr3pipelines)
  library(mlr3spatial)
})

covariates <- read_covariates()

map_style <- list(
  pH = list(figure = "fig9_pH_maps.png", label = "pH",
            breaks = c(-Inf, 4, 6, 7.5, 9, Inf),
            classes = c("<= 4.0", "4.0 - 6.0", "6.0 - 7.5", "7.5 - 9.0", "> 9.0"),
            colours = c("#2b6fc4", "#82b27f", "#ffff00", "#e6ac00", "#ff0000")),
  EC = list(figure = "fig10_EC_maps.png", label = "EC (mS/m)",
            breaks = c(-Inf, 1.5, 4, 10, 15, 20, Inf),
            classes = c("<= 1.5", "1.5 - 4.0", "4.0 - 10.0", "10.0 - 15.0",
                        "15.0 - 20.0", "> 20.0"),
            colours = c("#5a9e6f", "#b3ec8c", "#f9f871", "#fdb465", "#f4704a",
                        "#ee1c25"))
)
cv_style <- list(breaks = c(0, 0.10, 0.25, 0.50, Inf),
                 classes = c("<= 0.10", "0.10 - 0.25", "0.25 - 0.50", "> 0.50"),
                 colours = c("#ffff00", "#ff7f0e", "#d81be0", "#b0b0b0"))

plot_classes <- function(r, style, label, file, width, height,
                         include_lowest = FALSE) {
  d <- as.data.frame(spatSample(r, 5e5, method = "regular", as.raster = TRUE),
                     xy = TRUE)
  d <- do.call(rbind, lapply(names(r), function(n) {
    data.frame(x = d$x, y = d$y, layer = n,
               class = cut(d[[n]], style$breaks, style$classes,
                           include.lowest = include_lowest))
  }))
  d$layer <- factor(d$layer, names(r))
  figure <- ggplot(d, aes(x, y, fill = class)) +
    geom_raster() +
    facet_wrap(~layer) +
    coord_equal() +
    scale_fill_manual(values = setNames(style$colours, style$classes),
                      name = label) +
    theme_void()
  save_figure(figure, file, width, height)
}

# Build a SpatRaster on the covariate grid from values inside the study area
to_raster <- function(x, cells) {
  r <- rast(covariates, nlyrs = ncol(x), names = colnames(x))
  v <- matrix(NA_real_, ncell(r), ncol(x))
  v[cells, ] <- x
  values(r) <- v
  r
}

threads <- n_cores()

for (target in selected_targets()) {
  model_path <- sprintf("outputs/models/%s.rds", target)
  if (!file.exists(model_path)) {
    stop("Model file not found: ", model_path,
         ". Run R/04_models.R first.", call. = FALSE)
  }
  fit <- readRDS(model_path)
  layers <- fit$features
  inside <- which(!is.na(values(covariates[["Elevation"]], mat = FALSE)))

  # Extract cells inside the study area and impute any missing pixels with
  # within-study-area layer means; scaling is handled inside each GraphLearner
  x <- values(covariates[[layers]])[inside, , drop = FALSE]
  for (name in colnames(x)) {
    na_idx <- is.na(x[, name])
    if (any(na_idx)) {
      x[na_idx, name] <- mean(x[, name], na.rm = TRUE)
    }
  }
  x <- as.data.frame(x)

  # Combine ensembles in modeling space before back-transforming to physical units
  pred_t <- sapply(fit$models, function(m) {
    tryCatch(set_threads(m, threads), error = function(e) NULL)
    m$predict_newdata(x)$response
  })
  prediction <- invert_target(cbind(
    pred_t,
    Average = rowMeans(pred_t),
    Weighted = c(pred_t %*% fit$weights)
  ), target)
  maps <- to_raster(prediction, inside)
  writeRaster(maps, sprintf("outputs/maps/%s_predictions.tif", target),
              gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  style <- map_style[[target]]
  plot_classes(maps, style, style$label, style$figure, 11, 7)

  # Figure 11: non-negative inter-model coefficient of variation (SD / |mean|)
  individual <- prediction[, model_names]
  center <- rowMeans(individual)
  sd_models <- sqrt(rowSums((individual - center)^2) / (ncol(individual) - 1))
  cv <- sd_models / pmax(abs(center), 1e-6)
  cv_map <- to_raster(cbind(CV = cv), inside)
  writeRaster(cv_map, sprintf("outputs/maps/%s_cv.tif", target),
              gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  plot_classes(cv_map, cv_style, "CV", paste0("fig11_", target, "_cv.png"),
               7, 5, include_lowest = TRUE)

  share <- prop.table(table(cut(cv, cv_style$breaks, cv_style$classes,
                                include.lowest = TRUE)))
  save_table(data.frame(Variable = target, CV_class = names(share),
                        Area_percent = 100 * as.numeric(share),
                        NonPositive_Mean_percent = 100 * mean(center <= 0)),
             paste0("fig11_", target, "_cv_area.csv"))
}

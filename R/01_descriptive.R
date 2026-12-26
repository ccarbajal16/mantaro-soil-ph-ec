# Table 2, Figure 4 and Figure 7.
source("R/00_config.R")
library(moments)
library(corrplot)

samples <- read_samples()
covariates <- read_covariates()
data <- cbind(st_drop_geometry(samples)[, c("pH", "EC")],
              extract(covariates, vect(samples), ID = FALSE))

# Table 2 (the article reports pH and EC; predictors are included here)
table2 <- data.frame(
  Variable = names(data),
  Min = sapply(data, min),
  Max = sapply(data, max),
  Mean = sapply(data, mean),
  SD = sapply(data, sd),
  Skewness = sapply(data, skewness),
  Kurtosis = sapply(data, kurtosis),
  CV_percent = 100 * sapply(data, sd) / sapply(data, mean)
)
save_table(table2, "table2_descriptive.csv")

# Figure 4: sampled values over elevation, grouped by quartile
elevation <- as.data.frame(
  spatSample(covariates[["Elevation"]], 4e5, method = "regular", as.raster = TRUE),
  xy = TRUE)
for (target in selected_targets()) {
  values <- samples[[target]]
  samples$class <- cut(values, unique(quantile(values)), include.lowest = TRUE)
  figure <- ggplot() +
    geom_raster(data = elevation, aes(x, y, fill = Elevation)) +
    scale_fill_gradientn(colours = terrain.colors(50), name = "Elevation (m)") +
    geom_sf(data = samples, aes(colour = class), size = 1.8) +
    scale_colour_manual(values = c("blue", "purple4", "deeppink4", "red"),
                        name = if (target == "pH") "pH" else "EC (mS/m)") +
    labs(x = NULL, y = NULL) +
    theme_minimal()
  save_figure(figure, paste0("fig4_", target, "_elevation.png"))
}

# Figure 7: crosses mark correlations not significant at the 0.10 level
png("outputs/figures/fig7_correlation.png", width = 10, height = 7,
    units = "in", res = 300)
corrplot(cor(data), type = "lower", method = "circle", order = "original",
         tl.cex = 0.7, p.mat = cor.mtest(data, conf.level = 0.90)$p,
         sig.level = 0.1, col = hcl.colors(100, "Inferno"), diag = FALSE,
         mar = c(0, 0, 1, 0))
invisible(dev.off())

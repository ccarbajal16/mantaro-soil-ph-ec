# Table 3, Figure 5 and Figure 6.
source("R/00_config.R")
suppressPackageStartupMessages(library(spdep))

samples <- read_samples()
area <- read_area()
# 5-nearest-neighbour row-standardized spatial weights matrix
weights <- nb2listw(knn2nb(knearneigh(samples, k = 5)), style = "W")

cluster_colours <- c("High-High" = "#d7191c", "Low-Low" = "#2c7bb6",
                     "High-Low" = "#fdae61", "Low-High" = "#abd9e9",
                     "Not Significant" = "#cccccc")
table3 <- list()

for (target in selected_targets()) {
  values <- samples[[target]]
  tests <- list(moran.test(values, weights), geary.test(values, weights))
  table3[[target]] <- data.frame(
    Variable = target,
    Statistic = c("Moran's I", "Geary's C"),
    Observed = sapply(tests, function(t) t$estimate[[1]]),
    Expected = sapply(tests, function(t) t$estimate[[2]]),
    Variance = sapply(tests, function(t) t$estimate[[3]]),
    Z_score = sapply(tests, function(t) t$statistic[[1]]),
    P_value = sapply(tests, function(t) t$p.value)
  )

  # Figure 5: Moran scatterplot
  scatter <- data.frame(value = values, lagged = lag.listw(weights, values))
  figure <- ggplot(scatter, aes(value, lagged)) +
    geom_point() +
    geom_smooth(method = "lm", formula = y ~ x) +
    geom_hline(yintercept = mean(scatter$lagged), linetype = "dashed") +
    geom_vline(xintercept = mean(scatter$value), linetype = "dashed") +
    labs(x = target, y = paste("Spatially lagged", target)) +
    theme_minimal()
  save_figure(figure, paste0("fig5_", target, "_moran.png"))

  # Figure 6: LISA clusters (p <= 0.05)
  p_value <- localmoran(values, weights)[, "Pr(z != E(Ii))"]
  z <- values - mean(values)
  lag_z <- lag.listw(weights, z)
  samples$cluster <- ifelse(
    p_value > 0.05, "Not Significant",
    paste(ifelse(z > 0, "High", "Low"), ifelse(lag_z > 0, "High", "Low"), sep = "-"))
  figure <- ggplot() +
    geom_sf(data = area, fill = "#f5f8fa", colour = "#2c3e50") +
    geom_sf(data = samples, aes(colour = cluster), size = 3) +
    scale_colour_manual(values = cluster_colours, name = "LISA cluster") +
    theme_minimal()
  save_figure(figure, paste0("fig6_", target, "_lisa.png"))
}

save_table(do.call(rbind, table3), "table3_autocorrelation.csv")

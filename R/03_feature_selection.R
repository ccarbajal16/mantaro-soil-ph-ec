# Random feature subset search (Section 2.4.2): 60 random subsets scored by the
# RMSE of a random forest under 5-fold spatial block cross-validation.
# Usage: Rscript R/03_feature_selection.R [pH] [EC]
source("R/00_config.R")
suppressPackageStartupMessages({
  library(mlr3)
  library(mlr3learners)
  library(mlr3spatial)
  library(mlr3spatiotempcv)
})
lgr::get_logger("mlr3")$set_threshold("warn")

samples <- read_samples()
covariates <- extract(read_covariates(), vect(samples), ID = FALSE)
result <- list()

for (target in selected_targets()) {
  set.seed(seeds[[target]])
  data <- st_sf(covariates, response = samples[[target]],
                geometry = st_geometry(samples))
  task <- as_task_regr_st(data, target = "response",
                          coordinate_names = "geometry",
                          coords_as_features = FALSE, crs = st_crs(data))

  # Evaluate all candidate subsets on the same spatial block folds
  folds <- rsmp("spcv_block", folds = 5, cols = 3, rows = 3)
  folds$instantiate(task)

  learner <- lrn("regr.ranger", num.trees = 100)
  score <- function(features) {
    resample(task$clone()$select(features), learner, folds)$aggregate(msr("regr.rmse"))
  }

  subsets <- replicate(
    60,
    sample(task$feature_names, sample(length(task$feature_names), 1)),
    simplify = FALSE
  )
  rmse <- sapply(subsets, score)
  best <- subsets[[which.min(rmse)]]
  article <- predictors[[target]]

  result[[target]] <- data.frame(
    Variable = target,
    Set = c("Best random subset (spatial CV)", "Article predictors"),
    SpatialCV_RMSE = c(min(rmse), score(article)),
    N_Predictors = c(length(best), length(article)),
    Predictors = c(paste(sort(best), collapse = " "),
                   paste(sort(article), collapse = " "))
  )
}

save_table(do.call(rbind, result), "feature_selection.csv")

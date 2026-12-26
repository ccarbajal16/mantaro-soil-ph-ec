# Table 4 and Figure 8: reproducible base models and spatial-CV weighted ensemble.
# Usage: Rscript R/04_models.R [pH] [EC]
source("R/00_config.R")
suppressPackageStartupMessages({
  library(data.table)
  library(mlr3)
  library(mlr3learners)
  library(mlr3pipelines)
  library(mlr3spatial)
  library(mlr3spatiotempcv)
})
lgr::get_logger("mlr3")$set_threshold("warn")

samples <- read_samples()
covariates <- read_covariates()

# Inverse-MSE weights from out-of-fold RMSE (strictly positive, scale-invariant)
inverse_mse_weights <- function(observed, pred_matrix) {
  rmse <- apply(pred_matrix, 2, function(p) sqrt(mean((observed - p)^2)))
  inv_mse <- 1 / pmax(rmse^2, .Machine$double.eps)
  inv_mse / sum(inv_mse)
}

make_learners <- function(n_features) {
  base <- list(
    SVM = lrn("regr.svm", kernel = "radial", type = "eps-regression",
              cost = 10, gamma = 0.1, epsilon = 0.1),
    ANN = lrn("regr.nnet", size = 10, maxit = 500, decay = 0.01, trace = FALSE),
    RF = lrn("regr.ranger", num.trees = 500,
             mtry = max(1L, floor(sqrt(n_features))),
             min.node.size = 5, importance = "impurity"),
    XGBoost = lrn("regr.xgboost", nrounds = 100, eta = 0.1, max_depth = 6,
                  subsample = 0.7, colsample_bytree = 0.7)
  )
  # Encapsulate predictor scaling inside each learner so CV folds never leak
  lapply(base, function(learner) as_learner(po("scale") %>>% learner))
}

for (target in selected_targets()) {
  layers <- predictors[[target]]
  x <- extract(covariates[[layers]], vect(samples), ID = FALSE)
  observed <- samples[[target]]
  data <- st_sf(x, response = transform_target(observed, target),
                geometry = st_geometry(samples))
  task <- as_task_regr_st(data, target = "response",
                          coordinate_names = "geometry",
                          coords_as_features = FALSE, crs = st_crs(data))
  learners <- make_learners(length(task$feature_names))

  # 5-fold spatial block cross-validation (3x3 grid), fully seeded per target
  set.seed(seeds[[target]])
  folds <- rsmp("spcv_block", folds = 5, cols = 3, rows = 3)
  folds$instantiate(task)

  observed_t <- transform_target(observed, target)
  cap_prob <- winsorize_upper[[target]]
  make_subtask <- function(idx, response_vec) {
    as_task_regr(cbind(x[idx, , drop = FALSE], response = response_vec),
                 target = "response")
  }

  # Out-of-fold spatial CV predictions in modeling space:
  # upper-tail winsorizing (when enabled) is fit strictly on each training fold
  held_out_t <- matrix(NA_real_, nrow = length(observed),
                       ncol = length(model_names),
                       dimnames = list(NULL, model_names))
  models <- list()
  for (name in model_names) {
    for (k in seq_len(folds$iters)) {
      train_idx <- folds$train_set(k)
      test_idx <- folds$test_set(k)
      y_train <- observed_t[train_idx]
      if (!is.na(cap_prob)) {
        cap <- quantile(y_train, probs = cap_prob, names = FALSE)
        y_train <- pmin(y_train, cap)
      }
      fold_model <- learners[[name]]$clone()$train(make_subtask(train_idx, y_train))
      held_out_t[test_idx, name] <- fold_model$predict_newdata(
        x[test_idx, , drop = FALSE]
      )$response
    }
    y_full <- observed_t
    if (!is.na(cap_prob)) {
      y_full <- pmin(y_full, quantile(y_full, probs = cap_prob, names = FALSE))
    }
    models[[name]] <- learners[[name]]$clone()$train(
      make_subtask(seq_along(observed), y_full)
    )
  }
  fitted_t <- sapply(models, function(m) m$predict_newdata(x)$response)

  # Final production ensemble weights from out-of-fold errors in modeling space
  weights <- inverse_mse_weights(observed_t, held_out_t)

  # Leak-free out-of-fold predictions for the weighted ensemble:
  # fold k weights are computed strictly from the other four folds
  held_out_weighted_t <- numeric(length(observed))
  for (k in seq_len(folds$iters)) {
    test_idx <- folds$test_set(k)
    other_idx <- setdiff(seq_along(observed), test_idx)
    fold_weights <- inverse_mse_weights(observed_t[other_idx],
                                        held_out_t[other_idx, , drop = FALSE])
    held_out_weighted_t[test_idx] <- c(
      held_out_t[test_idx, , drop = FALSE] %*% fold_weights
    )
  }

  # Back-transform all base and ensemble predictions to original physical units
  held_out_all <- invert_target(cbind(
    held_out_t,
    "Ensemble (Average)" = rowMeans(held_out_t),
    "Ensemble (Weighted)" = held_out_weighted_t
  ), target)
  fitted_all <- invert_target(cbind(
    fitted_t,
    "Ensemble (Average)" = rowMeans(fitted_t),
    "Ensemble (Weighted)" = c(fitted_t %*% weights)
  ), target)

  # Fold-averaged spatial CV metrics (primary evaluation) and training metrics (diagnostic)
  cross_validated <- t(apply(held_out_all, 2, function(p) {
    rowMeans(sapply(seq_len(folds$iters), function(k) {
      rows <- folds$test_set(k)
      metrics(observed[rows], p[rows])
    }))
  }))
  cross_validated_r2_log <- if (isTRUE(log_transform[[target]])) {
    apply(held_out_all, 2, function(p) {
      mean(sapply(seq_len(folds$iters), function(k) {
        rows <- folds$test_set(k)
        metrics(log1p(observed[rows]), log1p(p[rows]))[["R2"]]
      }))
    })
  } else {
    rep(NA_real_, ncol(held_out_all))
  }
  training <- t(apply(fitted_all, 2, function(p) metrics(observed, p)))

  transform_name <- if (isTRUE(log_transform[[target]])) "log1p" else "identity"
  table4 <- data.frame(
    Variable = target,
    Model = rownames(cross_validated),
    Weight = c(weights, NA, NA),
    SpatialCV_RMSE = cross_validated[, "RMSE"],
    SpatialCV_MAE = cross_validated[, "MAE"],
    SpatialCV_R2 = cross_validated[, "R2"],
    SpatialCV_R2_log = unname(cross_validated_r2_log),
    Training_RMSE = training[, "RMSE"],
    Training_MAE = training[, "MAE"],
    Training_R2 = training[, "R2"],
    Transform = transform_name,
    Winsorize_Upper = cap_prob,
    Seed = seeds[[target]]
  )
  save_table(table4, paste0("table4_", target, ".csv"))
  saveRDS(list(models = models, weights = weights, features = layers,
               transform = transform_name, winsorize_upper = cap_prob,
               seed = seeds[[target]]),
          sprintf("outputs/models/%s.rds", target))

  # Figure 8: normalized variable importance from RF and XGBoost
  rf <- models$RF$graph_model$pipeops$regr.ranger$learner_model$importance()
  xgb <- models$XGBoost$graph_model$pipeops$regr.xgboost$learner_model$importance()
  importance <- rbind(
    data.frame(Model = "Random Forest", Feature = names(rf),
               Importance = 100 * unname(rf) / max(rf)),
    data.frame(Model = "XGBoost", Feature = names(xgb),
               Importance = 100 * unname(xgb) / max(xgb))
  )
  save_table(importance, paste0("fig8_", target, "_importance.csv"))

  figure <- ggplot(importance, aes(reorder(Feature, Importance), Importance,
                                   fill = Model)) +
    geom_col(position = "dodge") +
    coord_flip() +
    scale_fill_manual(values = c("Random Forest" = "#2E8B57",
                                 XGBoost = "#FF6347")) +
    labs(x = NULL, y = "Normalized importance (%)") +
    theme_minimal() +
    theme(legend.position = "bottom")
  save_figure(figure, paste0("fig8_", target, "_importance.png"))
}

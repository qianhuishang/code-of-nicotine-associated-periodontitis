# 07_xgboost_shap_cross_validation.R
# XGBoost classification of the 12 core hub genes, SHAP-based feature
# importance (shapviz), and stratified five-fold cross-validation.
#
# Required input files:
#   results/PT_2dataset_log2TPM_limma_remove_batch.csv  (from script 01)
#   results/clin_2dataset.csv                           (from script 01)
#   results/core_hub_genes.csv                          (from script 06)
#
# Output files:
#   results/xgboost_feature_importance.csv
#   results/shap_mean_absolute_values.csv
#   results/xgboost_5fold_cv_predictions.csv
#   results/xgboost_5fold_cv_auc.csv
#   results/xgboost_5fold_cv_summary.csv

suppressPackageStartupMessages({
  library(xgboost)
  library(shapviz)
  library(pROC)
  library(caret)
})

dir.create("results", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Data preparation
# ---------------------------------------------------------------------------
expr <- read.csv(
  "results/PT_2dataset_log2TPM_limma_remove_batch.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)
clin <- read.csv(
  "results/clin_2dataset.csv",
  header = TRUE,
  check.names = FALSE
)
hub_genes <- read.csv(
  "results/core_hub_genes.csv",
  header = TRUE,
  stringsAsFactors = FALSE
)$Gene

stopifnot(all(hub_genes %in% rownames(expr)))

dat1 <- as.data.frame(t(expr[hub_genes, , drop = FALSE]))
stopifnot(identical(rownames(dat1), clin$sample))

clin$group1 <- ifelse(clin$group == "Healthy", 0, 1)

# ---------------------------------------------------------------------------
# 2. Final model trained on all samples (used for feature importance and SHAP)
# ---------------------------------------------------------------------------
expr_scaled <- as.matrix(scale(dat1))

params <- list(
  objective = "binary:logistic",
  max_depth = 5,
  eta = 0.3,
  lambda = 1
)

dtrain <- xgb.DMatrix(data = expr_scaled, label = clin$group1)
set.seed(123)
xgb_model <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 100
)

# Feature importance by gain
importance <- xgb.importance(
  feature_names = colnames(dat1),
  model = xgb_model
)
write.csv(
  as.data.frame(importance),
  "results/xgboost_feature_importance.csv",
  row.names = FALSE,
  quote = FALSE
)

# SHAP values for the full-sample model
shap_values <- shapviz(
  object = xgb_model,
  X = expr_scaled,
  X_pred = expr_scaled
)

shap_matrix <- shap_values$S
if (is.null(colnames(shap_matrix))) {
  colnames(shap_matrix) <- colnames(dat1)
}

shap_summary <- data.frame(
  Gene = colnames(shap_matrix),
  MeanAbsSHAP = colMeans(abs(shap_matrix)),
  stringsAsFactors = FALSE
)
shap_summary <- shap_summary[order(-shap_summary$MeanAbsSHAP), ]

write.csv(
  shap_summary,
  "results/shap_mean_absolute_values.csv",
  row.names = FALSE,
  quote = FALSE
)

message("Top genes by mean absolute SHAP value:")
print(shap_summary, row.names = FALSE)

# ---------------------------------------------------------------------------
# 3. Stratified five-fold cross-validation
#    Standardization parameters are estimated in the training fold only.
# ---------------------------------------------------------------------------
set.seed(123)
folds <- createFolds(
  clin$group,
  k = 5,
  list = TRUE,
  returnTrain = FALSE
)

aucs <- numeric(length(folds))
oof <- rep(NA_real_, nrow(dat1))

for (i in seq_along(folds)) {
  te <- folds[[i]]
  tr <- setdiff(seq_len(nrow(dat1)), te)

  mu <- colMeans(dat1[tr, , drop = FALSE])
  sdv <- apply(dat1[tr, , drop = FALSE], 2, sd)
  sdv[sdv == 0] <- 1

  xtr <- sweep(
    sweep(as.matrix(dat1[tr, , drop = FALSE]), 2, mu, "-"),
    2, sdv, "/"
  )
  xte <- sweep(
    sweep(as.matrix(dat1[te, , drop = FALSE]), 2, mu, "-"),
    2, sdv, "/"
  )

  dtr <- xgb.DMatrix(xtr, label = clin$group1[tr])
  dte <- xgb.DMatrix(xte, label = clin$group1[te])

  model <- xgb.train(params = params, data = dtr, nrounds = 100)
  oof[te] <- predict(model, dte)
  aucs[i] <- as.numeric(auc(clin$group1[te], oof[te]))
}

cv_predictions <- data.frame(
  sample = clin$sample,
  group = clin$group,
  predicted_probability = oof
)
write.csv(
  cv_predictions,
  "results/xgboost_5fold_cv_predictions.csv",
  row.names = FALSE,
  quote = FALSE
)

cv_auc <- data.frame(
  Fold = seq_along(aucs),
  AUC = round(aucs, 3)
)
write.csv(
  cv_auc,
  "results/xgboost_5fold_cv_auc.csv",
  row.names = FALSE,
  quote = FALSE
)

cv_summary <- data.frame(
  Metric = c("mean_AUC", "SD_AUC", "pooled_oof_AUC"),
  Value = c(
    mean(aucs),
    sd(aucs),
    as.numeric(auc(clin$group1, oof))
  )
)
write.csv(
  cv_summary,
  "results/xgboost_5fold_cv_summary.csv",
  row.names = FALSE,
  quote = FALSE
)

message("Per-fold AUC: ", paste(round(aucs, 3), collapse = ", "))
message(
  "Mean AUC = ", round(mean(aucs), 2),
  ", SD = ", round(sd(aucs), 2),
  "; pooled out-of-fold AUC = ", round(auc(clin$group1, oof), 2)
)

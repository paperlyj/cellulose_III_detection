# ============================================================
# Sample-level Leave-One-Sample-Out (LOSO) Validation
# ------------------------------------------------------------
# Purpose:
#   - Assess potential replicate leakage in Random Forest models
#   - Each physical sample (all replicates) is left out once
#
# Preprocessing:
#   - Savitzky–Golay 2nd derivative (p = 3, w = 21)
#   - L2 normalization
#
# Metrics:
#   - R2, RMSE (evaluated on held-out sample only)
#
# Notes:
#   - This analysis is used as a robustness check
#   - Not used for model selection or primary performance reporting
# ============================================================

## 0) Load packages ------------------------------------------
library(openxlsx)
library(dplyr)
library(prospectr)
library(randomForest)

## 1) Load data ------------------------------------------------
data <- read.xlsx("data/Summary.xlsx", sheet = "Selected_3")

# Expected columns:
#   - Sample : sample identifier (grouping variable)
#   - CrI    : target variable
#   - Columns 3+ : IR spectral variables

sample_id <- data$Sample
y <- data$CrI

spec_start <- 3
X_raw <- as.matrix(data[, spec_start:ncol(data)])

## 2) Preprocessing -------------------------------------------

# L2 normalization
l2_normalize <- function(X) {
  norms <- sqrt(rowSums(X^2))
  X / pmax(norms, 1e-8)
}

# Savitzky–Golay 2nd derivative + L2 normalization
sg2_l2 <- function(X) {
  sg <- t(apply(X, 1, function(v)
    savitzkyGolay(v, m = 2, p = 3, w = 21)))
  l2_normalize(sg)
}

X_SG2 <- sg2_l2(X_raw)

## 3) Performance metrics -------------------------------------

metrics_simple <- function(obs, pred) {
  err <- obs - pred
  R2 <- 1 - sum(err^2) / sum((obs - mean(obs))^2)
  RMSE <- sqrt(mean(err^2))
  c(R2 = R2, RMSE = RMSE)
}

## 4) Sample-level LOSO ---------------------------------------

samples <- unique(sample_id)

loso_results <- data.frame(
  Sample = samples,
  R2 = NA_real_,
  RMSE = NA_real_
)

for (i in seq_along(samples)) {
  
  test_sample <- samples[i]
  
  idx_te <- which(sample_id == test_sample)
  idx_tr <- which(sample_id != test_sample)
  
  X_tr <- X_SG2[idx_tr, ]
  y_tr <- y[idx_tr]
  
  X_te <- X_SG2[idx_te, ]
  y_te <- y[idx_te]
  
  p <- ncol(X_tr)
  mtry_val <- max(floor(log2(p)), 1)
  
  rf <- randomForest(
    x = X_tr,
    y = y_tr,
    ntree = 36,
    mtry = mtry_val
  )
  
  pred_te <- predict(rf, X_te)
  
  met <- metrics_simple(y_te, pred_te)
  
  loso_results$R2[i]   <- met["R2"]
  loso_results$RMSE[i] <- met["RMSE"]
}

## 5) Summary -------------------------------------------------

loso_summary <- data.frame(
  R2_mean   = mean(loso_results$R2,   na.rm = TRUE),
  R2_sd     = sd(loso_results$R2,     na.rm = TRUE),
  RMSE_mean = mean(loso_results$RMSE, na.rm = TRUE),
  RMSE_sd   = sd(loso_results$RMSE,   na.rm = TRUE)
)

print(loso_summary)

# Optional:
# write.csv(loso_results, "results/loso_sample_level_results.csv", row.names = FALSE)

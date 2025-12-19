# ============================================================
# Random Forest Regression for Cellulose III Quantification
# ------------------------------------------------------------
# Validation strategy:
#   - Repeated random splitting (80% train / 20% test)
#   - 50 independent random seeds
#
# Preprocessing:
#   - L2 normalization
#   - Savitzky–Golay 2nd derivative (p = 3, w = 21) + L2
#
# Metrics:
#   - R2, RMSE, MRE
#
# Notes:
#   - OOB error is stored as an internal diagnostic
#   - Final model performance is evaluated on independent test sets
# ============================================================

## 0) Load packages ------------------------------------------
library(openxlsx)
library(dplyr)
library(prospectr)
library(randomForest)

## 1) Load data ------------------------------------------------
# Expected data format:
#   - Column 1: Sample ID (optional, not used here)
#   - Column 2: Target variable (CrI)
#   - Column 3+: IR spectral variables

data <- read.xlsx("data/Summary.xlsx", sheet = "Selected_3")

spec_start <- 3
X_raw <- as.matrix(data[, spec_start:ncol(data)])
y     <- data$CrI

## 2) Preprocessing functions ---------------------------------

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

X_L2  <- l2_normalize(X_raw)
X_SG2 <- sg2_l2(X_raw)

data_types <- c("raw", "sg2")
mtry_types <- c("sqrt", "log2", "div3")

## 3) Performance metrics -------------------------------------

metrics_rf <- function(obs, pred, abs_cut = 1e-3, eps = 1e-8) {
  err  <- obs - pred
  R2   <- 1 - sum(err^2) / sum((obs - mean(obs))^2)
  RMSE <- sqrt(mean(err^2))
  idx  <- abs(obs) > abs_cut
  MRE  <- if (any(idx)) mean(abs(err[idx]) / pmax(abs(obs[idx]), eps)) else NA_real_
  c(R2 = R2, RMSE = RMSE, MRE = MRE)
}

## 4) Repeated random splitting setup --------------------------

set.seed(42)
seeds <- sample(123:9999, 50)
ntree_max <- 100

rf_results <- list()
rf_oob     <- list()

# Initialize result containers
for (d in data_types) {
  for (m in mtry_types) {
    key <- paste(d, m, sep = "_")
    rf_results[[key]] <- list(
      R2_tr = c(), RMSE_tr = c(), MRE_tr = c(),
      R2_te = c(), RMSE_te = c(), MRE_te = c()
    )
    rf_oob[[key]] <- matrix(NA, nrow = length(seeds), ncol = ntree_max)
  }
}

## 5) Main loop: 50× random 80/20 split ------------------------

for (i in seq_along(seeds)) {
  
  set.seed(seeds[i])
  idx <- sample(nrow(X_raw))
  
  n_tr <- floor(0.8 * length(idx))
  tr   <- idx[1:n_tr]
  te   <- idx[(n_tr + 1):length(idx)]
  
  for (d in data_types) {
    
    X_in <- if (d == "raw") X_L2 else X_SG2
    X_tr <- X_in[tr, ]
    X_te <- X_in[te, ]
    y_tr <- y[tr]
    y_te <- y[te]
    
    p <- ncol(X_tr)
    
    for (mt in mtry_types) {
      
      mtry_val <- switch(
        mt,
        sqrt = floor(sqrt(p)),
        log2 = floor(log2(p)),
        div3 = floor(p / 3)
      )
      mtry_val <- max(mtry_val, 1)
      
      rf <- randomForest(
        x = X_tr, y = y_tr,
        ntree = ntree_max,
        mtry = mtry_val,
        keep.inbag = TRUE,
        importance = FALSE
      )
      
      pred_tr <- predict(rf, X_tr)
      pred_te <- predict(rf, X_te)
      
      met_tr <- metrics_rf(y_tr, pred_tr)
      met_te <- metrics_rf(y_te, pred_te)
      
      key <- paste(d, mt, sep = "_")
      rf_results[[key]]$R2_tr   <- c(rf_results[[key]]$R2_tr,   met_tr["R2"])
      rf_results[[key]]$RMSE_tr <- c(rf_results[[key]]$RMSE_tr, met_tr["RMSE"])
      rf_results[[key]]$MRE_tr  <- c(rf_results[[key]]$MRE_tr,  met_tr["MRE"])
      rf_results[[key]]$R2_te   <- c(rf_results[[key]]$R2_te,   met_te["R2"])
      rf_results[[key]]$RMSE_te <- c(rf_results[[key]]$RMSE_te, met_te["RMSE"])
      rf_results[[key]]$MRE_te  <- c(rf_results[[key]]$MRE_te,  met_te["MRE"])
      
      # Store OOB MSE curve (internal diagnostic only)
      rf_oob[[key]][i, ] <- rf$mse
    }
  }
}

## 6) Summary statistics --------------------------------------

summarize_rf <- function(res, label) {
  data.frame(
    Model = label,
    R2_tr_mean   = mean(res$R2_tr,   na.rm = TRUE),
    R2_tr_sd     = sd(res$R2_tr,     na.rm = TRUE),
    RMSE_tr_mean = mean(res$RMSE_tr, na.rm = TRUE),
    RMSE_tr_sd   = sd(res$RMSE_tr,   na.rm = TRUE),
    R2_te_mean   = mean(res$R2_te,   na.rm = TRUE),
    R2_te_sd     = sd(res$R2_te,     na.rm = TRUE),
    RMSE_te_mean = mean(res$RMSE_te, na.rm = TRUE),
    RMSE_te_sd   = sd(res$RMSE_te,   na.rm = TRUE)
  )
}

rf_summary <- do.call(
  rbind,
  lapply(names(rf_results), function(k)
    summarize_rf(rf_results[[k]], k))
)

print(rf_summary)

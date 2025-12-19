# ============================================================
# Multilayer Perceptron (MLP, ANN2) for Crystallinity Index (CrI)
# ------------------------------------------------------------
# Validation strategy:
#   - Repeated random splitting (80% train / 20% test)
#   - 50 independent random seeds
#
# Model tuning:
#   - Internal 3-fold cross-validation
#   - Hyperparameters: hidden layers, learning rate, optimizer
#
# Preprocessing:
#   - L2 normalization
#   - Savitzky–Golay 2nd derivative (p = 3, w = 21) + L2
#
# Metrics:
#   - R2, RMSE, MRE (numerically stabilized)
# ============================================================

## 0) Load packages ------------------------------------------
library(openxlsx)
library(dplyr)
library(prospectr)
library(ANN2)
library(caret)

## 1) Load data ------------------------------------------------
# Expected data format:
#   - Column 1: Sample ID (optional)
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

## 3) Performance metrics -------------------------------------

metrics_mlp <- function(obs, pred, abs_cut = 1e-3, eps = 1e-8) {
  err  <- obs - pred
  R2   <- 1 - sum(err^2) / sum((obs - mean(obs))^2)
  RMSE <- sqrt(mean(err^2))
  idx  <- abs(obs) > abs_cut
  MRE  <- if (any(idx)) mean(abs(err[idx]) / pmax(abs(obs[idx]), eps)) else NA_real_
  c(R2 = R2, RMSE = RMSE, MRE = MRE)
}

## 4) Hyperparameter grid -------------------------------------

tune_grid <- expand.grid(
  hidden     = list(c(16), c(32), c(64)),
  learn.rate = c(1e-4, 1e-3, 1e-2, 1e-1),
  optim.type = c("sgd", "adam"),
  stringsAsFactors = FALSE
)

## 5) Internal CV tuner ---------------------------------------

tune_mlp <- function(X, y) {
  
  folds <- createFolds(y, k = 3)
  cv_r2 <- numeric(nrow(tune_grid))
  
  for (g in seq_len(nrow(tune_grid))) {
    
    h   <- tune_grid$hidden[[g]]
    lr  <- tune_grid$learn.rate[g]
    opt <- tune_grid$optim.type[g]
    
    r2_fold <- sapply(folds, function(f) {
      
      X_tr <- X[-f, ]; y_tr <- y[-f]
      X_vl <- X[ f, ]; y_vl <- y[ f]
      
      m <- neuralnetwork(
        X = X_tr, y = y_tr,
        hidden.layers = h,
        regression    = TRUE,
        standardize   = TRUE,
        loss.type     = "squared",
        learn.rates   = lr,
        optim.type    = opt,
        n.epochs      = 500,
        verbose       = FALSE
      )
      
      p <- predict(m, X_vl)$predictions
      1 - sum((y_vl - p)^2) / sum((y_vl - mean(y_vl))^2)
    })
    
    cv_r2[g] <- mean(r2_fold)
  }
  
  tune_grid[which.max(cv_r2), ]
}

## 6) Repeated random splitting -------------------------------

set.seed(42)
seeds <- sample(100:9999, 50)

cols <- c("R2_tr","RMSE_tr","MRE_tr","R2_te","RMSE_te","MRE_te")
res_raw <- matrix(NA, length(seeds), length(cols), dimnames = list(NULL, cols))
res_sg2 <- res_raw

hyp_raw <- vector("list", length(seeds))
hyp_sg2 <- vector("list", length(seeds))

for (i in seq_along(seeds)) {
  
  set.seed(seeds[i])
  idx  <- sample(nrow(X_raw))
  n_tr <- floor(0.8 * length(idx))
  
  tr <- idx[1:n_tr]
  te <- idx[(n_tr + 1):length(idx)]
  
  y_tr <- y[tr]; y_te <- y[te]
  
  ## --- Raw + L2 ---------------------------------------------
  Xtr <- X_L2[tr, ]; Xte <- X_L2[te, ]
  best <- tune_mlp(Xtr, y_tr)
  hyp_raw[[i]] <- best
  
  m <- neuralnetwork(
    X = Xtr, y = y_tr,
    hidden.layers = best$hidden[[1]],
    regression    = TRUE,
    standardize   = TRUE,
    loss.type     = "squared",
    learn.rates   = best$learn.rate,
    optim.type    = best$optim.type,
    n.epochs      = 500,
    verbose       = FALSE
  )
  
  res_raw[i, ] <- c(
    metrics_mlp(y_tr, predict(m, Xtr)$predictions),
    metrics_mlp(y_te, predict(m, Xte)$predictions)
  )
  
  ## --- SG2 + L2 ---------------------------------------------
  Xtr <- X_SG2[tr, ]; Xte <- X_SG2[te, ]
  best <- tune_mlp(Xtr, y_tr)
  hyp_sg2[[i]] <- best
  
  m <- neuralnetwork(
    X = Xtr, y = y_tr,
    hidden.layers = best$hidden[[1]],
    regression    = TRUE,
    standardize   = TRUE,
    loss.type     = "squared",
    learn.rates   = best$learn.rate,
    optim.type    = best$optim.type,
    n.epochs      = 500,
    verbose       = FALSE
  )
  
  res_sg2[i, ] <- c(
    metrics_mlp(y_tr, predict(m, Xtr)$predictions),
    metrics_mlp(y_te, predict(m, Xte)$predictions)
  )
}

## 7) Summary -------------------------------------------------

summarize_perf <- function(mat, label) {
  data.frame(
    Model  = label,
    Set    = rep(c("Train", "Test"), each = 3),
    Metric = rep(c("R2", "RMSE", "MRE"), 2),
    Mean   = c(colMeans(mat[,1:3], na.rm = TRUE),
               colMeans(mat[,4:6], na.rm = TRUE)),
    SD     = c(apply(mat[,1:3], 2, sd, na.rm = TRUE),
               apply(mat[,4:6], 2, sd, na.rm = TRUE))
  )
}

perf_mlp <- rbind(
  summarize_perf(res_raw, "Raw + L2"),
  summarize_perf(res_sg2, "SG2 + L2")
)

print(perf_mlp)

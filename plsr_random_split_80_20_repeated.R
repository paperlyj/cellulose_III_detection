# ============================================================
# Partial Least Squares Regression (PLSR)
# ------------------------------------------------------------
# Validation strategy:
#   - Repeated random splitting (80% train / 20% test)
#   - 50 independent random seeds
#
# Model tuning:
#   - Internal 3-fold cross-validation
#   - Number of latent variables (1–5) optimized by RMSE
#
# Preprocessing:
#   - L2 normalization
#   - Savitzky–Golay 2nd derivative (p = 3, w = 21) + L2
#
# Metrics:
#   - R2, RMSE, MRE
# ============================================================

## 0) Load packages ------------------------------------------
library(openxlsx)
library(dplyr)
library(prospectr)
library(pls)

## 1) Load data ------------------------------------------------
# Expected data format:
#   - Column 1: Sample ID (optional)
#   - Column 2: Target variable (CrI)
#   - Column 3+: IR spectral variables

data <- read.xlsx("data/Summary.xlsx", sheet = "Summary")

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
  D2 <- t(apply(X, 1, function(v)
    savitzkyGolay(v, m = 2, p = 3, w = 21)))
  l2_normalize(D2)
}

preprocess_list <- list(
  L2      = l2_normalize,
  SG2_L2  = sg2_l2
)

## 3) Performance metrics -------------------------------------

metrics_plsr <- function(obs, pred, abs_cut = 1e-3, eps = 1e-8) {
  err  <- obs - pred
  R2   <- 1 - sum(err^2) / sum((obs - mean(obs))^2)
  RMSE <- sqrt(mean(err^2))
  idx  <- abs(obs) > abs_cut
  MRE  <- if (any(idx)) mean(abs(err[idx]) / pmax(abs(obs[idx]), eps)) else NA_real_
  c(R2 = R2, RMSE = RMSE, MRE = MRE)
}

## 4) Internal CV tuner for PLS factors -----------------------

tune_plsr <- function(Xtr, ytr, max_comp = 5) {
  
  df_tr  <- data.frame(CrI = ytr, Xtr)
  n_samp <- nrow(df_tr)
  n_pred <- ncol(df_tr) - 1
  max_ok <- min(max_comp, n_samp - 1, n_pred)
  
  cv_mod <- mvr(
    CrI ~ ., data = df_tr,
    ncomp = max_ok,
    validation = "CV",
    segments = 3
  )
  
  rmsep_cv <- RMSEP(cv_mod)$val[2, 1, ][2:(max_ok + 1)]
  which.min(rmsep_cv)
}

## 5) Repeated random splitting -------------------------------

set.seed(42)
seeds <- sample(100:9999, 50)

plsr_results <- data.frame()
plsr_hyper   <- data.frame()

for (prep_name in names(preprocess_list)) {
  
  prep_fun <- preprocess_list[[prep_name]]
  
  for (s in seeds) {
    
    set.seed(s)
    idx  <- sample(nrow(X_raw))
    n_tr <- floor(0.8 * length(idx))
    
    tr <- idx[1:n_tr]
    te <- idx[(n_tr + 1):length(idx)]
    
    X_tr <- prep_fun(X_raw[tr, , drop = FALSE])
    X_te <- prep_fun(X_raw[te, , drop = FALSE])
    y_tr <- y[tr]
    y_te <- y[te]
    
    best_comp <- tune_plsr(X_tr, y_tr, max_comp = 5)
    
    df_tr <- data.frame(CrI = y_tr, X_tr)
    df_te <- data.frame(CrI = y_te, X_te)
    
    plsr_mod <- mvr(CrI ~ ., data = df_tr, ncomp = best_comp)
    
    pred_tr <- predict(plsr_mod, df_tr, ncomp = best_comp)[,,1]
    pred_te <- predict(plsr_mod, df_te, ncomp = best_comp)[,,1]
    
    met_tr <- metrics_plsr(y_tr, pred_tr)
    met_te <- metrics_plsr(y_te, pred_te)
    
    plsr_results <- rbind(
      plsr_results,
      data.frame(
        Seed = s, Prep = prep_name, BestComp = best_comp,
        R2_tr = met_tr["R2"], RMSE_tr = met_tr["RMSE"], MRE_tr = met_tr["MRE"],
        R2_te = met_te["R2"], RMSE_te = met_te["RMSE"], MRE_te = met_te["MRE"]
      )
    )
  }
}

## 6) Summary statistics --------------------------------------

plsr_summary <- plsr_results %>%
  group_by(Prep) %>%
  summarise(
    R2_tr_mean   = mean(R2_tr,   na.rm = TRUE),
    R2_tr_sd     = sd(R2_tr,     na.rm = TRUE),
    RMSE_tr_mean = mean(RMSE_tr, na.rm = TRUE),
    RMSE_tr_sd   = sd(RMSE_tr,   na.rm = TRUE),
    R2_te_mean   = mean(R2_te,   na.rm = TRUE),
    R2_te_sd     = sd(R2_te,     na.rm = TRUE),
    RMSE_te_mean = mean(RMSE_te, na.rm = TRUE),
    RMSE_te_sd   = sd(RMSE_te,   na.rm = TRUE),
    .groups = "drop"
  )

plsr_hyper_summary <- plsr_results %>%
  group_by(Prep) %>%
  summarise(
    BestComp_mode = as.numeric(names(which.max(table(BestComp)))),
    BestComp_mean = mean(BestComp),
    BestComp_sd   = sd(BestComp),
    BestComp_min  = min(BestComp),
    BestComp_max  = max(BestComp),
    .groups = "drop"
  )

cat("\n=== PLSR Performance Summary ===\n")
print(plsr_summary)

cat("\n=== PLSR Latent Variable Summary ===\n")
print(plsr_hyper_summary)

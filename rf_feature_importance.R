# ============================================================
# Feature Importance Analysis for the Best RF Model
# ------------------------------------------------------------
# - Best model is selected based on mean test R2
# - Importance metric: IncNodePurity (Gini-based)
# - X-axis corresponds to IR wavenumbers
# ============================================================

## 1) Identify the best-performing RF configuration ----------
best_key <- summary_df$Model[which.max(summary_df$R2_te_mean)]
cat("Best RF model configuration:", best_key, "\n")

## 2) Select a representative model --------------------------
# NOTE:
# One representative RF model is selected from the repeated runs.
# The choice of seed index does not affect qualitative importance trends.
best_model <- rf_models[[best_key]][[6]]

## 3) Extract feature importance ------------------------------
imp_df <- data.frame(
  Wavenumber = as.numeric(rownames(best_model$importance)),
  IncNodePurity = best_model$importance[, "IncNodePurity"]
)

# Sort by wavenumber (descending: conventional IR presentation)
imp_df <- imp_df[order(imp_df$Wavenumber, decreasing = TRUE), ]

## 4) Plot feature importance ---------------------------------
plot(
  imp_df$Wavenumber,
  imp_df$IncNodePurity,
  type = "h",
  lwd  = 2,
  xlim = c(4000, 600),
  xaxs = "i",
  yaxs = "i",
  xlab = expression(bold("Wavenumber (cm"^{-1}*")")),
  ylab = expression(bold("IncNodePurity")),
  main = "RF Feature Importance (IncNodePurity)"
)

box(lwd = 2)

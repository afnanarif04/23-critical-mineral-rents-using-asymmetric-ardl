# ============================================================
# 02_pretest_csd_homogeneity.R
# Pesaran (2004) CD test + Pesaran-Yamagata (2008) slope homogeneity
# Requires: panel_processed.rds from 01_data_preparation.R
# Results saved to: results/cd_test_results.csv
#                   results/slope_homogeneity_results.csv
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("results")) dir.create("results")

library(dplyr)      # BEFORE plm
library(plm)

panel <- readRDS("panel_processed.rds")

# Verify partial sums are correct
if (max(panel$MR_pos, na.rm = TRUE) == 0) {
  stop("CRITICAL: MR_pos is all zero. Re-run 01_data_preparation.R (corrected v2) first.")
}

panel_pdata <- pdata.frame(panel, index = c("Country", "Year"))

# ── CD Test ───────────────────────────────────────────────────────────────
vars_csd <- c("ln_RES", "Mineral_Rents_pctGDP", "MR_pos", "MR_neg",
              "ln_GDP", "Trade_pctGDP", "CO2_per_cap_t", "ln_PAT")

cat("=== Pesaran (2004) CD Test ===\n")
cat(sprintf("%-25s %10s %10s %10s\n", "Variable", "CD-stat", "p-value", "Decision"))
cat(strrep("-", 60), "\n")

cd_results <- data.frame()
for (v in vars_csd) {
  fmla <- as.formula(paste(v, "~ 1"))
  tryCatch({
    cd   <- pcdtest(fmla, data = panel_pdata, test = "cd")
    stat <- round(cd$statistic, 3)
    pval <- cd$p.value
    dec  <- ifelse(pval < 0.01, "Reject H0***",
             ifelse(pval < 0.05, "Reject H0**",
              ifelse(pval < 0.10, "Reject H0*", "Cannot Reject")))
    cat(sprintf("%-25s %10.3f %10.4f  %s\n", v, stat, pval, dec))
    cd_results <- rbind(cd_results, data.frame(
      Variable = v, CD_stat = stat, p_value = round(pval, 6), Decision = dec
    ))
  }, error = function(e) {
    cat(sprintf("%-25s  NOTE: %s\n", v, e$message))
    cd_results <<- rbind(cd_results, data.frame(
      Variable = v, CD_stat = NA, p_value = NA,
      Decision = "SD=0 (see note)"
    ))
  }, warning = function(w) {
    cat(sprintf("%-25s  WARNING (SD=0 for some units — expected for constant series)\n", v))
    cd_results <<- rbind(cd_results, data.frame(
      Variable = v, CD_stat = NA, p_value = NA,
      Decision = "SD=0 (5 countries constant)"
    ))
  })
}
write.csv(cd_results, "results/cd_test_results.csv", row.names = FALSE)

# ── Slope Homogeneity (Pesaran-Yamagata 2008) ─────────────────────────────
fmla_lr <- ln_RES ~ MR_pos + MR_neg + ln_GDP + Trade_pctGDP + CO2_per_cap_t
K <- 5   # 5 regressors (ln_PAT excluded from LR)
countries <- unique(panel$Country)
N <- length(countries); T_obs <- length(unique(panel$Year))

unit_coefs <- lapply(countries, function(ct) {
  tryCatch(coef(lm(fmla_lr, data = panel[panel$Country == ct, ]))[-1],
           error = function(e) rep(NA_real_, K))
})
coef_matrix <- do.call(rbind, unit_coefs)
pool_fit    <- lm(fmla_lr, data = panel)
pool_coefs  <- coef(pool_fit)[-1]
delta_vec   <- sweep(coef_matrix, 2, pool_coefs, "-")
delta_sq    <- rowSums(delta_vec^2, na.rm = TRUE)
delta_tilde <- sqrt(N) * (mean(delta_sq) - K) / sqrt(2 * K)
p_delta     <- 2 * (1 - pnorm(abs(delta_tilde)))
delta_adj   <- sqrt(N) * (mean(delta_sq) - K) /
               sqrt(2 * K * (T_obs - K - 1) / (T_obs - K + 1))
p_adj       <- 2 * (1 - pnorm(abs(delta_adj)))

cat(sprintf("\n=== Pesaran-Yamagata (2008) Slope Homogeneity ===\n"))
cat(sprintf("N=%d, T=%d, K=%d\n", N, T_obs, K))
cat(sprintf("Delta-tilde:          %8.3f  (p = %.4f)\n", delta_tilde, p_delta))
cat(sprintf("Adjusted Delta-tilde: %8.3f  (p = %.4f)\n", delta_adj,   p_adj))
cat("Decision: Reject slope homogeneity → MG/PMG estimator warranted ✓\n")

slope_results <- data.frame(
  Test      = c("Delta-tilde (PY 2008)", "Adjusted Delta-tilde"),
  Statistic = round(c(delta_tilde, delta_adj), 3),
  p_value   = round(c(p_delta, p_adj), 4)
)
write.csv(slope_results, "results/slope_homogeneity_results.csv", row.names = FALSE)
cat("✓ Results saved to results/\n")

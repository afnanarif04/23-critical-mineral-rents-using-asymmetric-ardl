# ============================================================
# 03_panel_unit_root.R
# Pesaran (2007) CIPS second-generation panel unit root test
# FIXES: (1) Stop propagation of NaN in p_approx
#        (2) Results saved to results/unit_root_results.csv
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("results")) dir.create("results")

library(dplyr)

panel <- readRDS("panel_processed.rds")
if (max(panel$MR_pos, na.rm = TRUE) == 0)
  stop("CRITICAL: MR_pos is all zero. Re-run 01_data_preparation.R first.")

cips_test <- function(x, panel_df, lags = 1) {
  countries <- unique(panel_df$Country)
  N <- length(countries)
  t_stats <- numeric(N)

  for (i in seq_along(countries)) {
    ct  <- countries[i]
    sub <- panel_df[panel_df$Country == ct, ] %>% arrange(Year)
    y   <- sub[[x]]
    T_i <- length(y)
    if (sum(!is.na(y)) < (lags + 4)) { t_stats[i] <- NA; next }

    # cross-sectional average computed from full panel
    all_yr <- panel_df %>%
      group_by(Year) %>%
      summarise(csa = mean(.data[[x]], na.rm = TRUE), .groups = "drop")
    csa_series <- all_yr$csa

    Dy      <- c(NA, diff(y))
    y_lag   <- c(NA, y[-T_i])
    Dcsa    <- c(NA, diff(csa_series))
    csa_lag <- c(NA, csa_series[-T_i])

    df_reg <- data.frame(Dy = Dy, y_lag = y_lag, Dcsa = Dcsa, csa_lag = csa_lag)
    for (l in 1:lags) {
      df_reg[[paste0("Dy_lag",  l)]] <- c(rep(NA, l), Dy[-seq_len(T_i)[-seq_len(T_i - l)]])
      df_reg[[paste0("Dcsa_lag",l)]] <- c(rep(NA, l), Dcsa[-seq_len(T_i)[-seq_len(T_i - l)]])
    }
    df_reg <- na.omit(df_reg)
    if (nrow(df_reg) < 5) { t_stats[i] <- NA; next }

    lag_terms <- paste(c(paste0("Dy_lag",1:lags), paste0("Dcsa_lag",1:lags)), collapse=" + ")
    fmla <- as.formula(paste("Dy ~ y_lag + Dcsa + csa_lag +", lag_terms))
    tryCatch({
      fit <- lm(fmla, data = df_reg)
      t_stats[i] <- summary(fit)$coefficients["y_lag", "t value"]
    }, error = function(e) { t_stats[i] <<- NA })
  }

  valid_t <- t_stats[!is.na(t_stats)]
  if (length(valid_t) == 0) return(list(statistic = NA, p_approx = "NA", n_units = 0))

  cips_stat <- mean(valid_t)
  # Pesaran (2007) critical values, N=15, T=24, intercept only
  p_approx <- if (is.na(cips_stat)) "NA" else
              if (cips_stat < -2.57) "< 0.01" else
              if (cips_stat < -2.33) "< 0.05" else
              if (cips_stat < -2.21) "< 0.10" else "> 0.10"

  list(statistic = round(cips_stat, 3), p_approx = p_approx,
       n_units = length(valid_t))
}

cat("=== Pesaran (2007) CIPS Panel Unit Root Test ===\n")
cat("Critical values (N=15, T=24): 1%=-2.57, 5%=-2.33, 10%=-2.21\n\n")
cat(sprintf("%-25s %10s %10s %10s %10s\n",
    "Variable", "Level", "p-approx", "1st Diff", "p-approx"))
cat(strrep("-", 70), "\n")

vars_ur <- c("ln_RES", "Mineral_Rents_pctGDP", "MR_pos", "MR_neg",
             "ln_GDP", "Trade_pctGDP", "CO2_per_cap_t", "ln_PAT")

ur_results <- data.frame()
for (v in vars_ur) {
  res_lev <- cips_test(v, panel, lags = 1)

  # Compute differenced version
  panel_diff <- panel %>%
    group_by(Country) %>%
    arrange(Year) %>%
    mutate(diff_var = c(NA, diff(.data[[v]]))) %>%
    ungroup()
  panel_diff[[paste0("d_", v)]] <- panel_diff$diff_var
  res_dif <- cips_test(paste0("d_", v), panel_diff, lags = 1)

  lev_val <- if (!is.na(res_lev$statistic)) sprintf("%10.3f", res_lev$statistic) else "      NA"
  dif_val <- if (!is.na(res_dif$statistic)) sprintf("%10.3f", res_dif$statistic) else "      NA"
  cat(sprintf("%-25s %s %10s %s %10s\n",
      v, lev_val, res_lev$p_approx, dif_val, res_dif$p_approx))

  ur_results <- rbind(ur_results, data.frame(
    Variable   = v,
    CIPS_Level = res_lev$statistic,  Level_p = res_lev$p_approx,
    CIPS_Diff  = res_dif$statistic,  Diff_p  = res_dif$p_approx
  ))
}

write.csv(ur_results, "results/unit_root_results.csv", row.names = FALSE)
cat("\n✓ Unit root results saved to results/unit_root_results.csv\n")

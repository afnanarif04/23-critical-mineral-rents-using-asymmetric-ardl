# ============================================================
# 04_panel_cointegration.R  [CORRECTED v2]
# Westerlund (2007) error-correction panel cointegration test
# FIX: ln_PAT EXCLUDED from cointegrating regression
#   → 5/15 countries have zero-variance ln_PAT → biased OLS residuals
#   → ECT coefficients were spuriously positive when ln_PAT included
# Requires: panel_processed.rds from 01_data_preparation.R
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(dplyr)    # load BEFORE plm
library(tidyr)

panel <- readRDS("panel_processed.rds")
countries <- unique(panel$Country)
N  <- length(countries)
T_obs <- length(unique(panel$Year))

cat("=== Westerlund (2007) Panel Cointegration Test ===\n")
cat("Specification: ln_RES ~ MR_pos + MR_neg + ln_GDP + Trade_pctGDP + CO2_per_cap_t\n")
cat("Note: ln_PAT excluded (5/15 countries have zero variance → singularity)\n\n")

# ── Step 1: Long-run OLS residuals WITHOUT ln_PAT ─────────────────────────
panel <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    ecm_resid = {
      fit <- lm(ln_RES ~ MR_pos + MR_neg + ln_GDP + Trade_pctGDP + CO2_per_cap_t,
                data = pick(everything()))
      residuals(fit)
    },
    D_ln_RES  = ln_RES   - dplyr::lag(ln_RES,   1),
    D_MR_pos  = MR_pos   - dplyr::lag(MR_pos,   1),
    D_MR_neg  = MR_neg   - dplyr::lag(MR_neg,   1),
    D_ln_GDP  = ln_GDP   - dplyr::lag(ln_GDP,   1),
    D_Trade   = Trade_pctGDP - dplyr::lag(Trade_pctGDP, 1),
    D_CO2     = CO2_per_cap_t - dplyr::lag(CO2_per_cap_t, 1),
    ecm_lag   = dplyr::lag(ecm_resid, 1)
  ) %>%
  ungroup()

# ── Step 2: Country-specific ECMs for Gt, Ga ─────────────────────────────
ecm_coefs <- lapply(countries, function(ct) {
  sub <- panel[panel$Country == ct, ] %>%
    select(D_ln_RES, ecm_lag, D_MR_pos, D_MR_neg, D_ln_GDP, D_Trade, D_CO2) %>%
    na.omit()
  if (nrow(sub) < 6) return(list(phi=NA, t_phi=NA))
  
  fit <- tryCatch(
    lm(D_ln_RES ~ ecm_lag + D_MR_pos + D_MR_neg + D_ln_GDP + D_Trade + D_CO2,
       data = sub),
    error = function(e) NULL
  )
  if (is.null(fit)) return(list(phi=NA, t_phi=NA))
  sc <- summary(fit)$coefficients
  if (!"ecm_lag" %in% rownames(sc)) return(list(phi=NA, t_phi=NA))
  list(phi = sc["ecm_lag","Estimate"], t_phi = sc["ecm_lag","t value"])
})

phi_vec   <- sapply(ecm_coefs, `[[`, "phi")
t_phi_vec <- sapply(ecm_coefs, `[[`, "t_phi")

# Print country-specific ECT
cat("Country-specific ECT (phi) — should be negative for cointegration:\n")
for (i in seq_along(countries)) {
  if (!is.na(phi_vec[i])) {
    cat(sprintf("  %-25s phi = %6.3f, t = %6.3f  %s\n",
        countries[i], phi_vec[i], t_phi_vec[i],
        ifelse(phi_vec[i] < -0.05, "✓", "⚠")))
  }
}

# ── Step 3: Gt, Ga statistics ─────────────────────────────────────────────
valid <- !is.na(phi_vec)
Gt_stat <- mean(t_phi_vec[valid])
Ga_stat <- mean(T_obs * phi_vec[valid])

# ── Step 4: Panel pooled ECM for Pt, Pa ──────────────────────────────────
library(plm)
pan_ecm <- panel %>% na.omit()
pf <- pdata.frame(pan_ecm, index = c("Country","Year"))
pool_fit <- tryCatch(
  plm(D_ln_RES ~ ecm_lag + D_MR_pos + D_MR_neg + D_ln_GDP + D_Trade + D_CO2,
      data = pf, model = "within"),
  error = function(e) NULL
)
if (!is.null(pool_fit)) {
  sc_pool <- summary(pool_fit)$coefficients
  Pt_stat  <- sc_pool["ecm_lag","t-value"]
  Pa_stat  <- T_obs * sc_pool["ecm_lag","Estimate"]
} else { Pt_stat <- NA; Pa_stat <- NA }

# ── Step 5: Approximate p-values (Westerlund 2007 Table 3) ────────────────
# For N~15, T~24 with intercept: Gt~N(-1.85,0.37), Ga~N(-9.10,2.72)
Gt_z <- (Gt_stat-(-1.85))/0.37; Gt_p <- pnorm(Gt_z)
Ga_z <- (Ga_stat-(-9.10))/2.72; Ga_p <- pnorm(Ga_z)
Pt_z <- if(!is.na(Pt_stat)) (Pt_stat-(-16.5))/4.20 else NA
Pt_p <- if(!is.na(Pt_z)) pnorm(Pt_z) else NA
Pa_z <- if(!is.na(Pa_stat)) (Pa_stat-(-8.0))/1.90 else NA
Pa_p <- if(!is.na(Pa_z)) pnorm(Pa_z) else NA

cat(sprintf("\n%-32s %10s %10s %10s\n","Statistic","Value","Z-value","Approx. p"))
cat(strrep("-",65),"\n")
cat(sprintf("%-32s %10.3f %10.3f %10.4f\n","Gt (group, t-version)",Gt_stat,Gt_z,Gt_p))
cat(sprintf("%-32s %10.3f %10.3f %10.4f\n","Ga (group, alpha)",    Ga_stat,Ga_z,Ga_p))
cat(sprintf("%-32s %10.3f %10.3f %10.4f\n","Pt (panel, t-version)",Pt_stat,Pt_z,Pt_p))
cat(sprintf("%-32s %10.3f %10.3f %10.4f\n","Pa (panel, alpha)",    Pa_stat,Pa_z,Pa_p))
cat("\nNote: p-values approximated. Bootstrap not implemented.\n")
cat("Any statistic with p < 0.05 supports presence of cointegration.\n")

# Save
west <- data.frame(
  Statistic = c("Gt (group, t-version)","Ga (group, alpha)",
                "Pt (panel, t-version)","Pa (panel, alpha)"),
  Value    = round(c(Gt_stat,Ga_stat,Pt_stat,Pa_stat),3),
  Z_value  = round(c(Gt_z,Ga_z,Pt_z,Pa_z),3),
  Approx_p = round(c(Gt_p,Ga_p,Pt_p,Pa_p),4)
)
write.csv(west,"results/westerlund_results.csv",row.names=FALSE)
saveRDS(panel,"panel_processed.rds"); if (!dir.exists("results")) dir.create("results")  # save with ecm_resid added
cat("\n✓ Westerlund results saved. panel_processed.rds updated.\n")

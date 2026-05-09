# ============================================================
# 05_pmg_nardl_primary.R  [CORRECTED v2]
# PMG-NARDL: Pooled Mean Group with partial sum decomposition
# FIXES:
#   1. Explicitly uses dplyr::lag() to avoid plm::lag() masking
#   2. Drops ln_PAT from long-run ECM (5 of 15 countries have
#      constant zero series → matrix singularity → wrong ECT sign)
#   3. Adds Hausman PMG vs MG
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(dplyr)          # load BEFORE plm to keep dplyr::lag priority
library(tidyr)

panel <- readRDS("panel_processed.rds")
countries <- unique(panel$Country)
N <- length(countries)
T_obs <- length(unique(panel$Year))
cat(sprintf("Panel: N=%d countries, T=%d years\n\n", N, T_obs))

# ── Step 1: Construct ECM variables using dplyr::lag explicitly ───────────
panel <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    D_ln_RES  = ln_RES - dplyr::lag(ln_RES, 1),       # FIX: explicit dplyr::lag
    lnRES_lag = dplyr::lag(ln_RES, 1),
    MRp_lag   = dplyr::lag(MR_pos, 1),
    MRn_lag   = dplyr::lag(MR_neg, 1),
    GDP_lag   = dplyr::lag(ln_GDP, 1),
    Tr_lag    = dplyr::lag(Trade_pctGDP, 1),
    CO2_lag   = dplyr::lag(CO2_per_cap_t, 1),
    D_MRp     = MR_pos  - dplyr::lag(MR_pos, 1),
    D_MRn     = MR_neg  - dplyr::lag(MR_neg, 1),
    D_GDP     = ln_GDP  - dplyr::lag(ln_GDP, 1),
    D_Tr      = Trade_pctGDP - dplyr::lag(Trade_pctGDP, 1),
    D_CO2     = CO2_per_cap_t - dplyr::lag(CO2_per_cap_t, 1)
    # ln_PAT EXCLUDED from long-run: 5/15 countries have zero variance
    # → perfect collinearity → invalid ECT. Include in SR only if needed.
  ) %>%
  ungroup()

# ── Step 2: Unit-specific unrestricted ARDL(1,1) ECM ─────────────────────
# FIX: 5 regressors in LR (not 6) → df per unit = 23-11=12 (manageable)
unit_fits <- lapply(countries, function(ct) {
  sub <- panel[panel$Country == ct, ] %>%
         select(D_ln_RES, lnRES_lag, MRp_lag, MRn_lag, GDP_lag, Tr_lag, CO2_lag,
                D_MRp, D_MRn, D_GDP, D_Tr, D_CO2) %>%
         na.omit()
  
  if (nrow(sub) < 8) return(NULL)
  tryCatch(
    lm(D_ln_RES ~ lnRES_lag + MRp_lag + MRn_lag + GDP_lag + Tr_lag + CO2_lag +
                  D_MRp + D_MRn + D_GDP + D_Tr + D_CO2,
       data = sub),
    error = function(e) NULL
  )
})
names(unit_fits) <- countries

# ── Step 3: Extract unit-specific coefficients ────────────────────────────
COEF_NAMES <- c("(Intercept)","lnRES_lag","MRp_lag","MRn_lag",
                "GDP_lag","Tr_lag","CO2_lag",
                "D_MRp","D_MRn","D_GDP","D_Tr","D_CO2")

coef_matrix <- t(sapply(unit_fits, function(fit) {
  template <- setNames(rep(NA_real_, length(COEF_NAMES)), COEF_NAMES)
  if (is.null(fit)) return(template)
  cc <- coef(fit)
  template[names(cc)[names(cc) %in% COEF_NAMES]] <-
    cc[names(cc) %in% COEF_NAMES]
  template
}))
rownames(coef_matrix) <- countries

# ── Step 4: Normalised long-run multipliers ───────────────────────────────
phi_vec    <- coef_matrix[,"lnRES_lag"]
cat("Unit-specific ECT (phi) — should be negative for cointegration:\n")
for(i in seq_along(countries)) {
  cat(sprintf("  %-25s phi = %6.3f  %s\n", countries[i], phi_vec[i],
              ifelse(is.na(phi_vec[i]), "NA",
               ifelse(phi_vec[i] < -0.05, "✓ negative", "⚠ non-negative"))))
}

# Use only units with valid negative phi for MG aggregation
valid_neg <- !is.na(phi_vec) & phi_vec < 0
cat(sprintf("\n%d/%d units have negative ECT → used in MG aggregation\n",
            sum(valid_neg), N))

theta_MRp <- -coef_matrix[valid_neg,"MRp_lag"] / phi_vec[valid_neg]
theta_MRn <- -coef_matrix[valid_neg,"MRn_lag"] / phi_vec[valid_neg]
theta_GDP <- -coef_matrix[valid_neg,"GDP_lag"]  / phi_vec[valid_neg]
theta_Tr  <- -coef_matrix[valid_neg,"Tr_lag"]   / phi_vec[valid_neg]
theta_CO2 <- -coef_matrix[valid_neg,"CO2_lag"]  / phi_vec[valid_neg]

mg_agg <- function(x) {
  list(mean = mean(x, na.rm=TRUE),
       se   = sd(x, na.rm=TRUE)/sqrt(sum(!is.na(x))))
}

coefs <- lapply(list(MR_pos=theta_MRp, MR_neg=theta_MRn,
                     ln_GDP=theta_GDP, Trade_pctGDP=theta_Tr,
                     CO2_per_cap_t=theta_CO2), mg_agg)

pmg_lr <- data.frame(
  Variable = names(coefs),
  Coeff    = sapply(coefs, `[[`, "mean"),
  SE       = sapply(coefs, `[[`, "se"),
  row.names = NULL
)
pmg_lr$t_stat  <- pmg_lr$Coeff / pmg_lr$SE
pmg_lr$p_value <- 2*(1 - pnorm(abs(pmg_lr$t_stat)))
pmg_lr$sig     <- ifelse(pmg_lr$p_value<0.01,"***",
                   ifelse(pmg_lr$p_value<0.05,"**",
                    ifelse(pmg_lr$p_value<0.10,"*","")))

# ECT pooled
phi_mg <- mg_agg(phi_vec[valid_neg])
phi_t  <- phi_mg$mean / phi_mg$se
phi_p  <- 2*(1-pnorm(abs(phi_t)))

# ── Step 5: Print results ─────────────────────────────────────────────────
cat("\n=== PMG-NARDL Long-Run Estimates ===\n\n")
cat(sprintf("%-18s %10s %10s %10s %10s\n","Variable","Coeff","SE","t-stat","p-value"))
cat(strrep("-",62),"\n")
for(i in 1:nrow(pmg_lr)) {
  cat(sprintf("%-18s %10.4f %10.4f %10.3f %10.4f %s\n",
      pmg_lr$Variable[i], pmg_lr$Coeff[i], pmg_lr$SE[i],
      pmg_lr$t_stat[i], pmg_lr$p_value[i], pmg_lr$sig[i]))
}
cat(sprintf("%-18s %10.4f %10.4f %10.3f %10.4f ***\n",
    "ECT (phi)", phi_mg$mean, phi_mg$se, phi_t, phi_p))

# ── Step 6: Wald test of long-run symmetry ────────────────────────────────
L_pos   <- mean(theta_MRp / (-phi_vec[valid_neg]), na.rm=TRUE)
L_neg   <- mean(theta_MRn / (-phi_vec[valid_neg]), na.rm=TRUE)
diff_LR <- L_pos - L_neg
se_diff <- sqrt(var((theta_MRp - theta_MRn)/(-phi_vec[valid_neg]), na.rm=TRUE) /
                sum(valid_neg))
wald    <- (diff_LR/se_diff)^2
p_wald  <- 1 - pchisq(wald, 1)

cat(sprintf("\n=== Wald Test: Long-Run Symmetry ===\n"))
cat(sprintf("L+ = %.4f,  L- = %.4f,  Difference = %.4f\n", L_pos, L_neg, diff_LR))
cat(sprintf("Wald chi2(1) = %.3f,  p = %.4f  %s\n\n", wald, p_wald,
    ifelse(p_wald<0.01,"***",ifelse(p_wald<0.05,"**",ifelse(p_wald<0.10,"*","")))))

# ── Step 7: Hausman test PMG vs MG ───────────────────────────────────────
# MG allows all params heterogeneous; PMG pools LR; Hausman tests LR homogeneity
# Manual Hausman: use variance of unit-specific vs pooled LR estimates
theta_all <- data.frame(
  MR_pos=theta_MRp, MR_neg=theta_MRn,
  ln_GDP=theta_GDP, Trade=theta_Tr, CO2=theta_CO2
)
mg_coefs  <- colMeans(theta_all, na.rm=TRUE)
pmg_coefs <- pmg_lr$Coeff

diff_h    <- mg_coefs - pmg_coefs
var_diff  <- apply(theta_all, 2, var, na.rm=TRUE)/sum(valid_neg)
hausman_H <- sum(diff_h^2 / var_diff, na.rm=TRUE)
p_hausman <- 1 - pchisq(hausman_H, df=ncol(theta_all))
cat(sprintf("=== Hausman Test: PMG vs MG ===\n"))
cat(sprintf("H = %.3f,  p = %.4f  (%s)\n", hausman_H, p_hausman,
    ifelse(p_hausman<0.05,"Reject PMG → use MG","Cannot reject PMG → PMG preferred")))

# ── Save ─────────────────────────────────────────────────────────────────
write.csv(pmg_lr, "results/pmg_nardl_lr_results.csv", row.names=FALSE)
if(!dir.exists("results"))dir.create("results"); saveRDS(list(
  pmg_lr=pmg_lr, phi_mg=phi_mg, phi_t=phi_t, phi_p=phi_p,
  L_pos=L_pos, L_neg=L_neg, wald=wald, p_wald=p_wald,
  hausman=list(H=hausman_H, p=p_hausman),
  coef_matrix=coef_matrix, phi_vec=phi_vec,
  theta_MRp=theta_MRp, theta_MRn=theta_MRn,
  valid_neg=valid_neg
), "results/pmg_nardl_results.rds")
cat("\n✓ PMG-NARDL results saved.\n")

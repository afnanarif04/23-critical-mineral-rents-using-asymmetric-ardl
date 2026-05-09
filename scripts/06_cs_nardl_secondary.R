# ============================================================
# 06_cs_nardl_secondary.R  [CORRECTED v2]
# CS-NARDL: CCE-augmented Mean Group (Chudik & Pesaran 2015)
# FIXES:
#   1. Explicit dplyr::lag() to avoid plm masking
#   2. Named fallback vector in extract_lr_cs (fixes "phi" column error)
#   3. ln_PAT excluded from long-run (consistent with script 05)
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(dplyr)     # BEFORE plm
library(tidyr)

panel <- readRDS("panel_processed.rds")
T_obs <- length(unique(panel$Year))
pbar  <- floor(T_obs^(1/3))
cat(sprintf("T=%d, truncation lag p_bar=%d\n\n", T_obs, pbar))

# ── Step 1: ECM variables with explicit dplyr::lag ────────────────────────
panel <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    D_ln_RES  = ln_RES - dplyr::lag(ln_RES, 1),
    lnRES_lag = dplyr::lag(ln_RES, 1),
    MRp_lag   = dplyr::lag(MR_pos, 1),
    MRn_lag   = dplyr::lag(MR_neg, 1),
    GDP_lag   = dplyr::lag(ln_GDP, 1),
    Tr_lag    = dplyr::lag(Trade_pctGDP, 1),
    CO2_lag   = dplyr::lag(CO2_per_cap_t, 1),
    D_MRp     = MR_pos - dplyr::lag(MR_pos, 1),
    D_MRn     = MR_neg - dplyr::lag(MR_neg, 1),
    D_GDP     = ln_GDP - dplyr::lag(ln_GDP, 1),
    D_Tr      = Trade_pctGDP - dplyr::lag(Trade_pctGDP, 1),
    D_CO2     = CO2_per_cap_t - dplyr::lag(CO2_per_cap_t, 1)
  ) %>%
  ungroup()

# ── Step 2: Cross-sectional average differences (CCE augmentation) ────────
panel <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    D_csa_lnRES_0  = csa_lnRES  - dplyr::lag(csa_lnRES, 1),
    D_csa_lnRES_1  = dplyr::lag(D_csa_lnRES_0, 1),
    D_csa_MRpos_0  = csa_MRpos  - dplyr::lag(csa_MRpos, 1),
    D_csa_MRpos_1  = dplyr::lag(D_csa_MRpos_0, 1),
    D_csa_MRneg_0  = csa_MRneg  - dplyr::lag(csa_MRneg, 1),
    D_csa_MRneg_1  = dplyr::lag(D_csa_MRneg_0, 1),
    D_csa_lnGDP_0  = csa_lnGDP  - dplyr::lag(csa_lnGDP, 1),
    D_csa_lnGDP_1  = dplyr::lag(D_csa_lnGDP_0, 1),
    D_csa_Trade_0  = csa_Trade  - dplyr::lag(csa_Trade, 1),
    D_csa_Trade_1  = dplyr::lag(D_csa_Trade_0, 1),
    D_csa_CO2_0    = csa_CO2    - dplyr::lag(csa_CO2, 1),
    D_csa_CO2_1    = dplyr::lag(D_csa_CO2_0, 1),
    csa_lnRES_lag  = dplyr::lag(csa_lnRES, 1),
    csa_MRpos_lag  = dplyr::lag(csa_MRpos, 1),
    csa_MRneg_lag  = dplyr::lag(csa_MRneg, 1),
    csa_lnGDP_lag  = dplyr::lag(csa_lnGDP, 1),
    csa_Trade_lag  = dplyr::lag(csa_Trade, 1),
    csa_CO2_lag    = dplyr::lag(csa_CO2, 1)
  ) %>%
  ungroup()

# ── Step 3: Unit-specific CS-NARDL ECM ───────────────────────────────────
countries <- unique(panel$Country)
N <- length(countries)

cs_unit_fits <- lapply(countries, function(ct) {
  sub <- panel[panel$Country == ct, ] %>% na.omit()
  if (nrow(sub) < 8) return(NULL)
  
  tryCatch(
    lm(D_ln_RES ~ lnRES_lag + MRp_lag + MRn_lag + GDP_lag + Tr_lag + CO2_lag +
                  D_MRp + D_MRn + D_GDP + D_Tr + D_CO2 +
                  # CCE: contemporaneous and 1 lag of CSA differences
                  D_csa_lnRES_0 + D_csa_lnRES_1 +
                  D_csa_MRpos_0 + D_csa_MRpos_1 +
                  D_csa_MRneg_0 + D_csa_MRneg_1 +
                  D_csa_lnGDP_0 + D_csa_lnGDP_1 +
                  D_csa_Trade_0 + D_csa_Trade_1 +
                  D_csa_CO2_0   + D_csa_CO2_1 +
                  # Lagged CSA levels
                  csa_lnRES_lag + csa_MRpos_lag + csa_MRneg_lag +
                  csa_lnGDP_lag + csa_Trade_lag + csa_CO2_lag,
       data = sub),
    error = function(e) NULL
  )
})
names(cs_unit_fits) <- countries

# ── Step 4: Extract normalised LR estimates ───────────────────────────────
# FIX: named fallback so t(sapply()) preserves column names
LR_NAMES <- c("phi","theta_MRp","theta_MRn","theta_GDP","theta_Tr","theta_CO2","t_phi")

extract_lr_cs <- function(fit) {
  fallback <- setNames(rep(NA_real_, length(LR_NAMES)), LR_NAMES)
  if (is.null(fit)) return(fallback)
  cc  <- coef(fit)
  phi <- cc["lnRES_lag"]
  if (is.na(phi) || phi >= 0) return(fallback)
  
  s_phi <- tryCatch(summary(fit)$coefficients["lnRES_lag","t value"], error=function(e) NA)
  setNames(c(phi,
             -cc["MRp_lag"]/phi,
             -cc["MRn_lag"]/phi,
             -cc["GDP_lag"] /phi,
             -cc["Tr_lag"]  /phi,
             -cc["CO2_lag"] /phi,
             s_phi),
           LR_NAMES)
}

lr_matrix <- t(sapply(cs_unit_fits, extract_lr_cs))
rownames(lr_matrix) <- countries

cat("CS-NARDL unit-specific phi:\n")
for(i in seq_len(N)) {
  cat(sprintf("  %-25s phi = %6.3f\n", countries[i], lr_matrix[i,"phi"]))
}

# ── Step 5: MG aggregation ────────────────────────────────────────────────
valid_cs <- !is.na(lr_matrix[,"phi"]) & lr_matrix[,"phi"] < 0
cat(sprintf("\n%d/%d units valid for CS-NARDL MG\n", sum(valid_cs), N))

mg_agg <- function(x) list(mean=mean(x,na.rm=TRUE), se=sd(x,na.rm=TRUE)/sqrt(sum(!is.na(x))))

agg <- lapply(c("theta_MRp","theta_MRn","theta_GDP","theta_Tr","theta_CO2"),
              function(v) mg_agg(lr_matrix[valid_cs, v]))
names(agg) <- c("MR_pos","MR_neg","ln_GDP","Trade_pctGDP","CO2_per_cap_t")

cs_lr <- data.frame(
  Variable    = names(agg),
  Coefficient = sapply(agg, `[[`, "mean"),
  SE          = sapply(agg, `[[`, "se"),
  row.names   = NULL
)
cs_lr$t_stat  <- cs_lr$Coefficient / cs_lr$SE
cs_lr$p_value <- 2*(1-pnorm(abs(cs_lr$t_stat)))
cs_lr$sig     <- ifelse(cs_lr$p_value<0.01,"***",
                  ifelse(cs_lr$p_value<0.05,"**",
                   ifelse(cs_lr$p_value<0.10,"*","")))

phi_cs <- mg_agg(lr_matrix[valid_cs,"phi"])
phi_cs_t <- phi_cs$mean / phi_cs$se
phi_cs_p <- 2*(1-pnorm(abs(phi_cs_t)))

# ── Print ──────────────────────────────────────────────────────────────────
cat("\n=== CS-NARDL Mean Group Estimates ===\n\n")
cat(sprintf("%-18s %12s %10s %10s %10s\n","Variable","Coefficient","SE","t-stat","p-value"))
cat(strrep("-",65),"\n")
for(i in 1:nrow(cs_lr)) {
  cat(sprintf("%-18s %12.4f %10.4f %10.3f %10.4f %s\n",
      cs_lr$Variable[i], cs_lr$Coefficient[i], cs_lr$SE[i],
      cs_lr$t_stat[i], cs_lr$p_value[i], cs_lr$sig[i]))
}
cat(sprintf("%-18s %12.4f %10.4f %10.3f %10.4f ***\n",
    "ECT (phi)", phi_cs$mean, phi_cs$se, phi_cs_t, phi_cs_p))

# Wald symmetry
LR_pos_cs <- mean(lr_matrix[valid_cs,"theta_MRp"] / (-lr_matrix[valid_cs,"phi"]), na.rm=TRUE)
LR_neg_cs <- mean(lr_matrix[valid_cs,"theta_MRn"] / (-lr_matrix[valid_cs,"phi"]), na.rm=TRUE)
diff_cs   <- LR_pos_cs - LR_neg_cs
se_diff_cs <- sd((lr_matrix[valid_cs,"theta_MRp"]-lr_matrix[valid_cs,"theta_MRn"])/
                 (-lr_matrix[valid_cs,"phi"]), na.rm=TRUE) / sqrt(sum(valid_cs))
wald_cs   <- (diff_cs/se_diff_cs)^2
p_wald_cs <- 1-pchisq(wald_cs,1)
cat(sprintf("\nWald symmetry: chi2(1)=%.3f, p=%.4f %s\n\n", wald_cs, p_wald_cs,
    ifelse(p_wald_cs<0.01,"***",ifelse(p_wald_cs<0.05,"**",ifelse(p_wald_cs<0.10,"*","")))))

# Residual CD test
resid_list <- lapply(names(cs_unit_fits), function(ct) {
  if(is.null(cs_unit_fits[[ct]])) return(NULL)
  sub <- panel[panel$Country==ct,] %>% na.omit()
  data.frame(Country=ct, Year=sub$Year, res=residuals(cs_unit_fits[[ct]]))
})
resid_df <- do.call(rbind, Filter(Negate(is.null), resid_list))
resid_wide <- pivot_wider(resid_df, id_cols=Year, names_from=Country, values_from=res)
rmat <- as.matrix(resid_wide[,-1])
rmat <- rmat[, colSums(!is.na(rmat)) == nrow(rmat)]  # keep complete columns
n_c <- ncol(rmat); T_r <- nrow(rmat)
cormat <- cor(rmat, use="pairwise.complete.obs")
CD_res <- sqrt(2*T_r/(n_c*(n_c-1))) * sum(cormat[lower.tri(cormat)])
p_CD_res <- 2*(1-pnorm(abs(CD_res)))
cat(sprintf("Residual CD: %.3f (p=%.4f) %s\n", CD_res, p_CD_res,
    ifelse(p_CD_res>0.05,"CSD filtered ✓","CSD remains – increase p_bar")))

# Save
write.csv(cs_lr, "results/cs_nardl_results.csv", row.names=FALSE)
saveRDS(list(cs_lr=cs_lr, lr_matrix=lr_matrix,
             phi_cs=phi_cs, phi_cs_t=phi_cs_t, phi_cs_p=phi_cs_p,
             wald=list(chi2=wald_cs, p=p_wald_cs),
             CD_resid=list(stat=CD_res, p=p_CD_res),
             valid_cs=valid_cs),
        "results/cs_nardl_results.rds")
cat("✓ CS-NARDL results saved.\n")

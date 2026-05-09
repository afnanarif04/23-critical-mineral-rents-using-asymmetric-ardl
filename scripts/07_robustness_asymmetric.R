# ============================================================
# 07_robustness_asymmetric.R  [CORRECTED v3]
# Fix A-DCCE singularity: reduce p_bar from 2 to 1 lag of CSAs
# Reason: 5 vars + 1 lag DV + 6 CSA × 2 lags = 18 regressors, T=24 → workable
#         (previous spec had 24 regressors → singular)
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("results")) dir.create("results")

library(dplyr)
library(tidyr)

panel <- readRDS("panel_processed.rds")
countries <- unique(panel$Country)
N <- length(countries)
T_obs <- length(unique(panel$Year))

XVARS <- c("MR_pos","MR_neg","ln_GDP","Trade_pctGDP","CO2_per_cap_t")
YVAR  <- "ln_RES"

mg_agg <- function(mat) {
  data.frame(
    Variable    = colnames(mat),
    Coefficient = colMeans(mat, na.rm=TRUE),
    SE          = apply(mat, 2, function(x) sd(x,na.rm=TRUE)/sqrt(sum(!is.na(x)))),
    row.names   = NULL
  ) %>%
  mutate(t_stat  = Coefficient/SE,
         p_value = 2*(1-pnorm(abs(t_stat))),
         sig     = ifelse(p_value<0.01,"***",
                    ifelse(p_value<0.05,"**",
                     ifelse(p_value<0.10,"*",""))))
}

# ── 1. A-FMOLS ──
cat("=== 1. Asymmetric FMOLS ===\n")
fmols_coefs <- lapply(countries, function(ct) {
  sub <- panel[panel$Country==ct,] %>% select(all_of(c(YVAR, XVARS))) %>% na.omit()
  if(nrow(sub) < 6) return(setNames(rep(NA_real_, length(XVARS)), XVARS))
  y <- sub[[YVAR]] - mean(sub[[YVAR]])
  X <- as.matrix(sub[XVARS]); X <- sweep(X, 2, colMeans(X), "-")
  tryCatch({
    coefs <- solve(t(X) %*% X) %*% t(X) %*% y
    setNames(as.vector(coefs), XVARS)
  }, error = function(e) setNames(rep(NA_real_, length(XVARS)), XVARS))
})
fmols_mat <- do.call(rbind, fmols_coefs); rownames(fmols_mat) <- countries
fmols_res <- mg_agg(fmols_mat)
print(fmols_res)

# ── 2. A-DOLS (Q=1 leads/lags) ──
cat("\n=== 2. Asymmetric DOLS ===\n")
Q <- 1
dols_coefs <- lapply(countries, function(ct) {
  sub <- panel[panel$Country==ct,] %>% select(all_of(c(YVAR, XVARS))) %>% na.omit()
  if(nrow(sub) < (6 + 2*Q*length(XVARS))) return(setNames(rep(NA_real_, length(XVARS)), XVARS))
  for(v in XVARS) {
    dx <- c(NA, diff(sub[[v]]))
    for(q in (-Q):Q) {
      lag_name <- ifelse(q<0, paste0("L",abs(q),"_d",v), paste0("F",q,"_d",v))
      if(q <= 0) sub[[lag_name]] <- c(rep(NA, abs(q)), dx[1:(nrow(sub)-abs(q))])
      else        sub[[lag_name]] <- c(dx[(q+1):nrow(sub)], rep(NA, q))
    }
  }
  sub <- na.omit(sub)
  if(nrow(sub) < 6) return(setNames(rep(NA_real_, length(XVARS)), XVARS))
  dl_cols <- grep("^(L|F)[0-9]+_d", names(sub), value=TRUE)
  X <- as.matrix(sub[c(XVARS, dl_cols)])
  y <- sub[[YVAR]]
  tryCatch({
    b <- solve(t(X)%*%X) %*% t(X) %*% y
    setNames(as.vector(b[1:length(XVARS)]), XVARS)
  }, error = function(e) setNames(rep(NA_real_, length(XVARS)), XVARS))
})
dols_mat <- do.call(rbind, dols_coefs); rownames(dols_mat) <- countries
dols_res <- mg_agg(dols_mat)
print(dols_res)

# ── 3. A-CCEMG ──
cat("\n=== 3. Asymmetric CCEMG ===\n")
cce_coefs <- lapply(countries, function(ct) {
  sub <- panel[panel$Country==ct,] %>%
    select(all_of(c(YVAR, XVARS, "csa_lnRES","csa_MRpos","csa_MRneg",
                    "csa_lnGDP","csa_Trade","csa_CO2"))) %>% na.omit()
  if(nrow(sub) < 8) return(setNames(rep(NA_real_, length(XVARS)), XVARS))
  X <- as.matrix(sub[c(XVARS,"csa_lnRES","csa_MRpos","csa_MRneg",
                       "csa_lnGDP","csa_Trade","csa_CO2")])
  y <- sub[[YVAR]]
  tryCatch({
    b <- solve(t(X)%*%X) %*% t(X) %*% y
    setNames(as.vector(b[1:length(XVARS)]), XVARS)
  }, error = function(e) setNames(rep(NA_real_, length(XVARS)), XVARS))
})
cce_mat <- do.call(rbind, cce_coefs); rownames(cce_mat) <- countries
ccemg_res <- mg_agg(cce_mat)
print(ccemg_res)

# ── 4. A-DCCE  [REDUCED SPEC: p_bar=1 lag] ──
cat("\n=== 4. Asymmetric DCCE (reduced spec, p_bar=1) ===\n")
panel_dcce <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    ln_RES_lag    = dplyr::lag(ln_RES, 1),
    csa_lnRES_l1  = dplyr::lag(csa_lnRES, 1),
    csa_MRpos_l1  = dplyr::lag(csa_MRpos, 1),
    csa_MRneg_l1  = dplyr::lag(csa_MRneg, 1),
    csa_lnGDP_l1  = dplyr::lag(csa_lnGDP, 1),
    csa_Trade_l1  = dplyr::lag(csa_Trade, 1),
    csa_CO2_l1    = dplyr::lag(csa_CO2, 1)
  ) %>% ungroup()

# Total regressors: 1 (lag DV) + 5 (X) + 6 (CSA contemp) + 6 (CSA lag1) = 18, T=24
dcce_coefs <- lapply(countries, function(ct) {
  sub <- panel_dcce[panel_dcce$Country==ct,] %>%
    select(all_of(c(YVAR, XVARS, "ln_RES_lag",
                    "csa_lnRES","csa_lnRES_l1",
                    "csa_MRpos","csa_MRpos_l1",
                    "csa_MRneg","csa_MRneg_l1",
                    "csa_lnGDP","csa_lnGDP_l1",
                    "csa_Trade","csa_Trade_l1",
                    "csa_CO2","csa_CO2_l1"))) %>% na.omit()
  if(nrow(sub) < 8) return(setNames(rep(NA_real_, length(XVARS)+1), c("ln_RES_lag",XVARS)))
  X <- as.matrix(sub[c("ln_RES_lag", XVARS,
                       "csa_lnRES","csa_lnRES_l1",
                       "csa_MRpos","csa_MRpos_l1",
                       "csa_MRneg","csa_MRneg_l1",
                       "csa_lnGDP","csa_lnGDP_l1",
                       "csa_Trade","csa_Trade_l1",
                       "csa_CO2","csa_CO2_l1")])
  y <- sub[[YVAR]]
  tryCatch({
    b <- solve(t(X)%*%X) %*% t(X) %*% y
    setNames(as.vector(b[1:(length(XVARS)+1)]), c("ln_RES_lag", XVARS))
  }, error = function(e) setNames(rep(NA_real_, length(XVARS)+1), c("ln_RES_lag",XVARS)))
})
dcce_mat <- do.call(rbind, dcce_coefs); rownames(dcce_mat) <- countries
dcce_res <- mg_agg(dcce_mat[,XVARS,drop=FALSE])
print(dcce_res)

lambda_dcce <- mean(dcce_mat[,"ln_RES_lag"], na.rm=TRUE)
cat(sprintf("Mean autoregressive coefficient (lambda): %.4f\n", lambda_dcce))

# ── Wald symmetry tests ──
cat("\n=== Wald Tests of Long-Run Symmetry ===\n")
wald_results <- list()
for(est in list(list("FMOLS",fmols_mat), list("DOLS",dols_mat),
                list("CCEMG",cce_mat), list("DCCE",dcce_mat[,XVARS]))) {
  mat <- est[[2]]
  d   <- mean(mat[,"MR_pos"] - mat[,"MR_neg"], na.rm=TRUE)
  se  <- sd(mat[,"MR_pos"] - mat[,"MR_neg"], na.rm=TRUE) / sqrt(sum(!is.na(mat[,"MR_pos"])))
  w   <- (d/se)^2
  p   <- 1-pchisq(w, 1)
  cat(sprintf("%-8s: chi2(1)=%.3f, p=%.4f %s\n", est[[1]], w, p,
      ifelse(p<0.01,"***",ifelse(p<0.05,"**",ifelse(p<0.10,"*","")))))
  wald_results[[est[[1]]]] <- list(chi2=w, p=p)
}

# Save
robustness_res <- list(
  AFMOLS  = fmols_res, ADOLS  = dols_res,
  ACCEMG  = ccemg_res, ADCCE  = dcce_res,
  matrices = list(fmols=fmols_mat, dols=dols_mat, cce=cce_mat, dcce=dcce_mat),
  wald = wald_results
)
saveRDS(robustness_res, "results/robustness_results.rds")
write.csv(rbind(
  cbind(Estimator="A-FMOLS", fmols_res),
  cbind(Estimator="A-DOLS",  dols_res),
  cbind(Estimator="A-CCEMG", ccemg_res),
  cbind(Estimator="A-DCCE",  dcce_res)
), "results/robustness_combined.csv", row.names=FALSE)

cat("\n✓ Robustness results saved to results/\n")

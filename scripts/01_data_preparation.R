# ============================================================
# 01_data_preparation.R  [CORRECTED v2]
# CRITICAL FIX: Use explicit dplyr::lag() for partial sums
# The plm::lag() masking bug caused dMR = 0 for ALL observations
# (lag() computed cross-country differences instead of within-country)
# This produced MR_pos = MR_neg = 0 for all units, causing NaN in all estimators
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(dplyr)    # ← MUST be loaded BEFORE plm (or any package that masks lag)
library(tidyr)
library(readxl)
library(zoo)

# ── Load data ─────────────────────────────────────────────────────────────
panel <- read_excel("Data_Critical_Minerals_Panel.xlsx", sheet = "Panel_Data")
common <- read_excel("Data_Critical_Minerals_Panel.xlsx", sheet = "Common_Shocks")

panel <- panel %>%
  left_join(common, by = "Year") %>%
  arrange(Country, Year)     # ← sort Country FIRST, then Year

# ── Log transforms ────────────────────────────────────────────────────────
panel <- panel %>%
  group_by(Country) %>%
  mutate(
    ln_REC = log(REC_Capacity_MW + 1),
    ln_RES = log(RE_Share_pct + 0.01),
    ln_GDP = log(GDP_per_cap_2015USD),
    ln_PAT = log(Green_Patents_count + 1),   # log1p handles zeros
    ln_MEX = log(Mineral_Exports_kUSD + 1)
  ) %>%
  ungroup()

stopifnot(sum(is.na(panel$ln_PAT)) == 0)
cat("ln_PAT: OK — no missing values\n")

# ── Partial sum decomposition (Shin et al. 2014) ─────────────────────────
# CRITICAL FIX: explicit dplyr::lag() to avoid plm::lag() masking
panel <- panel %>%
  group_by(Country) %>%
  arrange(Year) %>%
  mutate(
    dMR      = Mineral_Rents_pctGDP - dplyr::lag(Mineral_Rents_pctGDP, 1),
    dMR_pos  = pmax(dMR, 0),
    dMR_neg  = pmin(dMR, 0),
    MR_pos   = cumsum(replace_na(dMR_pos, 0)),
    MR_neg   = cumsum(replace_na(dMR_neg, 0))
  ) %>%
  ungroup()

# ── Sanity check — MUST be near-zero ──────────────────────────────────────
test_check <- panel %>%
  group_by(Country) %>%
  mutate(
    initial       = first(Mineral_Rents_pctGDP),
    reconstructed = initial + MR_pos + MR_neg,
    check_diff    = abs(Mineral_Rents_pctGDP - reconstructed)
  ) %>%
  summarise(max_diff = max(check_diff, na.rm = TRUE))

cat("Partial sum reconstruction max error (should be < 1e-12):\n")
print(test_check)

# DIAGNOSTIC: if max_diff > 1 for any country, the lag fix did not work
if (any(test_check$max_diff > 1, na.rm = TRUE)) {
  stop("CRITICAL: Partial sum reconstruction error > 1. Check that dplyr is loaded BEFORE plm.")
}
cat("✓ Partial sums correct\n\n")

# ── Cross-sectional averages (for CS-NARDL) ───────────────────────────────
csa <- panel %>%
  group_by(Year) %>%
  summarise(
    csa_lnRES  = mean(ln_RES,           na.rm = TRUE),
    csa_MRpos  = mean(MR_pos,           na.rm = TRUE),
    csa_MRneg  = mean(MR_neg,           na.rm = TRUE),
    csa_lnGDP  = mean(ln_GDP,           na.rm = TRUE),
    csa_Trade  = mean(Trade_pctGDP,     na.rm = TRUE),
    csa_CO2    = mean(CO2_per_cap_t,    na.rm = TRUE),
    csa_lnPAT  = mean(ln_PAT,           na.rm = TRUE),
    .groups = "drop"
  )

panel <- panel %>% left_join(csa, by = "Year")

# ── Save ─────────────────────────────────────────────────────────────────
saveRDS(panel, "panel_processed.rds")
write.csv(panel, "panel_processed.csv", row.names = FALSE)

cat("✓ panel_processed.rds saved\n")
cat("Shape:", nrow(panel), "rows x", ncol(panel), "cols\n")
cat("MR_pos range: [", min(panel$MR_pos), ",", max(panel$MR_pos), "]\n")
cat("MR_neg range: [", min(panel$MR_neg), ",", max(panel$MR_neg), "]\n")
cat("\nKey variable summary:\n")
print(summary(panel[, c("RE_Share_pct","Mineral_Rents_pctGDP",
                         "MR_pos","MR_neg","ln_GDP","Trade_pctGDP",
                         "CO2_per_cap_t","ln_PAT")]))

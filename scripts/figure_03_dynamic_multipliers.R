# ============================================================
# figure_03_dynamic_multipliers.R  [CORRECTED]
# Cumulative dynamic multipliers using ACTUAL estimated coefficients
# from PMG-NARDL and CS-NARDL (script 05 and 06 outputs)
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("results")) dir.create("results")

library(ggplot2)
library(dplyr)
library(patchwork)

# Load actual results (NOT illustrative)
pmg <- readRDS("results/pmg_nardl_results.rds")
cs  <- readRDS("results/cs_nardl_results.rds")

# Compute CDM at horizons 0-20
H <- 20
horizons <- 0:H

# ── PMG-NARDL CDM ──
phi_pmg     <- pmg$phi_mg$mean    # -0.7645
theta_pos_p <- pmg$pmg_lr$Coeff[pmg$pmg_lr$Variable == "MR_pos"]   # -0.0778
theta_neg_p <- pmg$pmg_lr$Coeff[pmg$pmg_lr$Variable == "MR_neg"]   # -0.1220
se_pos_p    <- pmg$pmg_lr$SE[pmg$pmg_lr$Variable == "MR_pos"]
se_neg_p    <- pmg$pmg_lr$SE[pmg$pmg_lr$Variable == "MR_neg"]

# ── CS-NARDL CDM ──
phi_cs      <- cs$phi_cs$mean
theta_pos_c <- cs$cs_lr$Coefficient[cs$cs_lr$Variable == "MR_pos"]  # -0.1493
theta_neg_c <- cs$cs_lr$Coefficient[cs$cs_lr$Variable == "MR_neg"]  # -0.0634
se_pos_c    <- cs$cs_lr$SE[cs$cs_lr$Variable == "MR_pos"]
se_neg_c    <- cs$cs_lr$SE[cs$cs_lr$Variable == "MR_neg"]

# CDM formula: m(h) = (theta_lag/phi) * (exp(phi*h) - 1)
# At h=infinity, m -> -theta_lag/phi (long-run multiplier)
# Approximation (since coefs already normalised): m(h) = theta * (1 - exp(phi*h))

cdm <- function(theta, phi, h_vec, se = NULL) {
  m_path <- theta * (1 - exp(phi * h_vec))
  if (!is.null(se)) {
    se_path <- abs(se * (1 - exp(phi * h_vec)))
    data.frame(h = h_vec, m = m_path, lo = m_path - 1.645 * se_path, hi = m_path + 1.645 * se_path)
  } else {
    data.frame(h = h_vec, m = m_path, lo = NA, hi = NA)
  }
}

pmg_pos <- cdm(theta_pos_p, phi_pmg, horizons, se_pos_p) %>% mutate(type = "MR+", model = "PMG-NARDL")
pmg_neg <- cdm(theta_neg_p, phi_pmg, horizons, se_neg_p) %>% mutate(type = "MR-", model = "PMG-NARDL")
cs_pos  <- cdm(theta_pos_c, phi_cs,  horizons, se_pos_c) %>% mutate(type = "MR+", model = "CS-NARDL")
cs_neg  <- cdm(theta_neg_c, phi_cs,  horizons, se_neg_c) %>% mutate(type = "MR-", model = "CS-NARDL")

cdm_df <- bind_rows(pmg_pos, pmg_neg, cs_pos, cs_neg)

# ── Asymmetry plot (difference m+ minus m-) ──
asym_pmg <- data.frame(h = horizons,
                       m = (theta_pos_p - theta_neg_p) * (1 - exp(phi_pmg * horizons)),
                       model = "PMG-NARDL")
asym_cs  <- data.frame(h = horizons,
                       m = (theta_pos_c - theta_neg_c) * (1 - exp(phi_cs * horizons)),
                       model = "CS-NARDL")
asym_df  <- bind_rows(asym_pmg, asym_cs)

# ── Plots ──
p1 <- ggplot(filter(cdm_df, model == "PMG-NARDL"), aes(x = h, y = m, colour = type, fill = type)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 1.0) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("MR+" = "#1B5E20", "MR-" = "#B71C1C"), name = NULL) +
  scale_fill_manual(values = c("MR+" = "#1B5E20", "MR-" = "#B71C1C"), name = NULL) +
  labs(title = "(a) PMG-NARDL", x = "Horizon (years)", y = "Cumulative dynamic multiplier") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

p2 <- ggplot(filter(cdm_df, model == "CS-NARDL"), aes(x = h, y = m, colour = type, fill = type)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 1.0) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("MR+" = "#1B5E20", "MR-" = "#B71C1C"), name = NULL) +
  scale_fill_manual(values = c("MR+" = "#1B5E20", "MR-" = "#B71C1C"), name = NULL) +
  labs(title = "(b) CS-NARDL", x = "Horizon (years)", y = "Cumulative dynamic multiplier") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

p3 <- ggplot(asym_df, aes(x = h, y = m, colour = model, linetype = model)) +
  geom_line(linewidth = 1.0) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("PMG-NARDL" = "#0D47A1", "CS-NARDL" = "#7B1FA2"), name = NULL) +
  scale_linetype_manual(values = c("PMG-NARDL" = "solid", "CS-NARDL" = "dashed"), name = NULL) +
  labs(title = "(c) Asymmetry: m+ − m-", x = "Horizon (years)", y = "Difference") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

final <- p1 | p2 | p3

if (!dir.exists("output")) dir.create("output")
ggsave("output/figure_03_dynamic_multipliers.pdf", final, width = 12, height = 4.5, device = cairo_pdf)
ggsave("output/figure_03_dynamic_multipliers.png", final, width = 12, height = 4.5, dpi = 300)
cat("Figure 3 saved using actual estimated coefficients.\n")
cat(sprintf("PMG-NARDL: phi=%.3f, theta+=%.3f, theta-=%.3f\n", phi_pmg, theta_pos_p, theta_neg_p))
cat(sprintf("CS-NARDL:  phi=%.3f, theta+=%.3f, theta-=%.3f\n", phi_cs,  theta_pos_c, theta_neg_c))

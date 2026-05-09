# ============================================================
# 00_run_all.R  — MASTER SCRIPT
# Run this file to execute all estimation scripts in correct order
# Results saved to ./results/ folder
# NOTE: Re-run 01 FIRST if panel_processed.rds has MR_pos = 0
# ============================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Create results directory
if (!dir.exists("results")) dir.create("results")

cat("============================================================\n")
cat("  Asymmetric Panel ARDL with Cross-Sectional Augmentation\n")
cat("  Full Estimation Pipeline\n")
cat("============================================================\n\n")

scripts <- c(
  "01_data_preparation.R",
  "02_pretest_csd_homogeneity.R",
  "03_panel_unit_root.R",
  "04_panel_cointegration.R",
  "05_pmg_nardl_primary.R",
  "06_cs_nardl_secondary.R",
  "07_robustness_asymmetric.R"
)

for (s in scripts) {
  if (!file.exists(s)) {
    cat(sprintf("⚠  SKIPPING %s — file not found\n", s)); next
  }
  cat(sprintf("▶  Running %s ...\n", s))
  t0 <- proc.time()
  tryCatch(
    source(s, echo = FALSE),
    error = function(e) cat(sprintf("  ✗ ERROR in %s: %s\n", s, e$message))
  )
  elapsed <- round((proc.time() - t0)["elapsed"], 1)
  cat(sprintf("  ✓ Done in %.1f sec\n\n", elapsed))
}

cat("============================================================\n")
cat("  All scripts complete. Results in ./results/\n")
cat("============================================================\n")

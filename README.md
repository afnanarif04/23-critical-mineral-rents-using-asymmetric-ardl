# Asymmetric Panel ARDL with Cross-Sectional Augmentation

This repository contains R code and data for estimating asymmetric long-run
relationships in heterogeneous panels using cross-sectionally augmented
nonlinear autoregressive distributed lag (CS-NARDL) and pooled mean group
nonlinear ARDL (PMG-NARDL) frameworks, with a battery of robustness estimators.

## What the code does

The pipeline implements the following econometric procedure:

1. **Data preparation** — Stack annual panel data, apply log transforms,
   construct cumulative positive and negative partial sums of the focal
   regressor following Shin et al. (2014).
2. **Preliminary tests** — Pesaran (2004) CD test for cross-sectional
   dependence, Pesaran (2007) CIPS panel unit root test, Pesaran-Yamagata
   (2008) slope homogeneity test, and Westerlund (2007) panel cointegration
   test.
3. **Primary estimation** — Pooled mean group nonlinear ARDL (PMG-NARDL)
   with Hausman test against the unrestricted mean group (MG) estimator.
4. **Secondary estimation** — Cross-sectionally augmented nonlinear ARDL
   (CS-NARDL) with cross-sectional averages of all regressors and the
   dependent variable, following Chudik et al. (2016).
5. **Robustness analysis** — Four asymmetric estimators spanning
   first-generation and second-generation methodological families:
   asymmetric FMOLS, asymmetric DOLS, asymmetric CCEMG (Pesaran 2006),
   and asymmetric DCCE (Chudik & Pesaran 2015).
6. **Inference** — Wald tests of long-run symmetry across all six
   estimators; cumulative dynamic multiplier paths.

## Repository structure

```
.
├── README.md                 This file
├── LICENSE                   MIT
├── .gitignore
├── data/
│   ├── README.md             Data sources and acquisition links
│   └── Data_Critical_Minerals_Panel.xlsx
├── scripts/
│   ├── 00_run_all.R          Master script — sources scripts 01-07 in order
│   ├── 01_data_preparation.R Build panel, partial sums, cross-sectional averages
│   ├── 02_pretest_csd_homogeneity.R    CD and slope homogeneity tests
│   ├── 03_panel_unit_root.R            CIPS panel unit root test
│   ├── 04_panel_cointegration.R        Westerlund (2007) cointegration
│   ├── 05_pmg_nardl_primary.R          PMG-NARDL estimation (primary)
│   ├── 06_cs_nardl_secondary.R         CS-NARDL estimation (secondary)
│   ├── 07_robustness_asymmetric.R      A-FMOLS, A-DOLS, A-CCEMG, A-DCCE
│   ├── figure_01_trends.R              Renewable share + mineral rents trends
│   ├── figure_02_prices_partialsums.R  Mineral prices + partial sums
│   └── figure_03_dynamic_multipliers.R Cumulative dynamic multipliers
└── results/                  Output folder, populated when scripts run
```

## How to run

### Requirements

R version ≥ 4.0. The scripts use the following R packages:

```
dplyr, tidyr, readxl, readr, plm, ggplot2, patchwork, viridis, scales,
rstudioapi
```

Install with:

```r
install.packages(c("dplyr", "tidyr", "readxl", "readr", "plm",
                   "ggplot2", "patchwork", "viridis", "scales",
                   "rstudioapi"))
```

### Execution

In RStudio, set the working directory to the `scripts/` folder and run:

```r
source("00_run_all.R")
```

This will execute scripts 01 through 07 in sequence and save results to
`results/`. Figures 01-03 must be run separately:

```r
source("figure_01_trends.R")
source("figure_02_prices_partialsums.R")
source("figure_03_dynamic_multipliers.R")
```

Figures are saved to `output/` as both PDF and PNG.

### Working directory convention

All scripts use `setwd(dirname(rstudioapi::getActiveDocumentContext()$path))`
to set the working directory to the script's own folder. This requires
RStudio. Outside RStudio, set the working directory manually to the
`scripts/` folder before sourcing.

## Outputs

After running the full pipeline, `results/` contains:

| File                          | Description                                       |
|-------------------------------|---------------------------------------------------|
| panel_processed.rds           | Full processed panel with partial sums and CSAs  |
| panel_processed.csv           | CSV copy of the processed panel                  |
| cd_test_results.csv           | CD test statistics by variable                   |
| slope_homogeneity_results.csv | Pesaran-Yamagata test results                    |
| unit_root_results.csv         | CIPS test statistics in levels and first diff.   |
| westerlund_results.csv        | Four Westerlund (2007) cointegration statistics  |
| pmg_nardl_lr_results.csv      | PMG-NARDL long-run coefficients                  |
| pmg_nardl_results.rds         | Full PMG-NARDL output (long-run, ECT, Wald)      |
| cs_nardl_results.csv          | CS-NARDL long-run coefficients                   |
| cs_nardl_results.rds          | Full CS-NARDL output                             |
| robustness_combined.csv       | Combined output of A-FMOLS, A-DOLS, A-CCEMG,     |
|                               | and A-DCCE estimators                            |
| robustness_results.rds        | Full robustness output with Wald symmetry tests  |

## Methodology references

The methodological framework synthesises three strands of the panel
econometrics literature:

- Cross-sectional augmentation: Pesaran (2006), Chudik & Pesaran (2015),
  Chudik et al. (2016)
- Partial sum decomposition: Shin et al. (2014)
- Pooled mean group framework: Pesaran et al. (1999), Pesaran & Smith (1995)

Recent applications combining these elements include Sim & Sek (2025),
Sohail et al. (2022), and Rasheed et al. (2025).

## License

MIT — see LICENSE.

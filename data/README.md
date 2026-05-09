# Data sources

The panel `Data_Critical_Minerals_Panel.xlsx` is assembled from publicly
available sources. The file contains two sheets:

- `Panel_Data` — country-year observations (N × T = 15 × 24 = 360 rows)
- `Common_Shocks` — year observations on global commodity prices and
  uncertainty indicators (24 rows)

## Country sample

Australia, Bolivia, Brazil, Canada, Chile, Democratic Republic of Congo,
Indonesia, Kazakhstan, Mongolia, Papua New Guinea, Peru, Philippines,
Russian Federation, South Africa, Zambia.

Period: 2000-2023 (annual).

## Variable sources

### Panel_Data sheet

| Variable             | Source                                                                    | Series ID            |
|----------------------|---------------------------------------------------------------------------|----------------------|
| RE_Share_pct         | World Bank World Development Indicators                                  | EG.ELC.RNEW.ZS       |
| Mineral_Rents_pctGDP | World Bank World Development Indicators                                  | NY.GDP.MINR.RT.ZS    |
| GDP_per_cap_2015USD  | World Bank World Development Indicators                                  | NY.GDP.PCAP.KD       |
| Trade_pctGDP         | World Bank World Development Indicators                                  | NE.TRD.GNFS.ZS       |
| CO2_per_cap_t        | Our World in Data CO2 dataset (Global Carbon Budget)                      | co2_per_capita       |
| REC_Capacity_MW      | International Renewable Energy Agency (IRENA) renewable capacity stats   | total_capacity_MW    |
| Mineral_Exports_kUSD | UN Comtrade via World Bank WITS                                          | HS 26 mineral group  |
| Green_Patents_count  | OECD patents (REGPAT environment-related, IPC Y02)                       | environment_related  |
| Credit_pctGDP        | World Bank World Development Indicators                                  | FS.AST.PRVT.GD.ZS    |
| GCF_pctGDP           | World Bank World Development Indicators                                  | NE.GDI.TOTL.ZS       |

### Common_Shocks sheet

| Variable        | Source                                                 |
|-----------------|--------------------------------------------------------|
| Lithium_USD_t   | US Geological Survey Mineral Commodity Summaries      |
| Copper_USD_t    | World Bank Pink Sheet (Commodity Markets Outlook)     |
| Cobalt_USD_t    | US Geological Survey Mineral Commodity Summaries      |
| Nickel_USD_t    | World Bank Pink Sheet (Commodity Markets Outlook)     |
| Oil_USD_bbl     | Federal Reserve Economic Data (FRED)                  |
| VIX             | Federal Reserve Economic Data (FRED)                  |
| GPR_country     | Caldara & Iacoviello geopolitical risk index          |
| GPR_global      | Caldara & Iacoviello geopolitical risk index          |

## Acquisition links

- World Bank WDI: https://databank.worldbank.org/source/world-development-indicators
- IRENA renewable capacity: https://www.irena.org/Data
- Our World in Data CO2: https://ourworldindata.org/co2-emissions
- US Geological Survey: https://www.usgs.gov/centers/national-minerals-information-center
- World Bank Pink Sheet: https://www.worldbank.org/en/research/commodity-markets
- FRED VIX: https://fred.stlouisfed.org/series/VIXCLS
- FRED WTI Oil: https://fred.stlouisfed.org/series/MCOILWTICO
- Caldara-Iacoviello GPR: https://www.matteoiacoviello.com/gpr.htm
- OECD patents: https://www.oecd.org/sti/intellectual-property-statistics-and-analysis.htm
- UN Comtrade: https://comtrade.un.org/
- World Bank WITS: https://wits.worldbank.org/

## Pre-processing notes

- Missing observations are filled by linear interpolation for internal
  gaps and linear extrapolation from adjacent trend values for
  terminal-year gaps arising from publication lags.
- Logarithmic transformations are applied to `RE_Share_pct` (with offset
  of 0.01 to handle zeros), `GDP_per_cap_2015USD`, and
  `Green_Patents_count` (with offset of 1 to handle zeros).
- Partial sum decomposition for `Mineral_Rents_pctGDP` is constructed
  within country (using `dplyr::lag` to avoid masking by `plm::lag`).

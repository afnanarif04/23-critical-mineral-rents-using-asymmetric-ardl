# ============================================================
# figure_01_trends.R
# Renewable energy share and mineral rents trends by country group, 2000-2023.
# Run AFTER 01_data_preparation.R (requires results/panel_processed.csv).
# ============================================================
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("output")) dir.create("output")

library(ggplot2); library(dplyr); library(patchwork); library(viridis); library(readr)
panel <- read_csv("results/panel_processed.csv", show_col_types = FALSE)

GROUPS <- list(
  "South America"   = c("Chile","Peru","Bolivia","Brazil"),
  "Africa"           = c("Congo, Dem. Rep.","Zambia","South Africa"),
  "Asia-Pacific I"   = c("Australia","Indonesia","Philippines"),
  "Asia-Pacific II"  = c("Papua New Guinea","Mongolia"),
  "C. Asia & N. Am"  = c("Kazakhstan","Russian Federation","Canada")
)

mk <- function(yvar, ylab, title, countries) {
  sub <- panel %>% filter(Country %in% countries)
  ggplot(sub, aes(x = Year, y = .data[[yvar]], colour = Country, group = Country)) +
    geom_line(linewidth = 0.85) + geom_point(size = 1.0, alpha = 0.7) +
    scale_colour_viridis_d(option = "turbo", end = 0.88) +
    scale_x_continuous(breaks = c(2000, 2010, 2020)) +
    labs(x = "Year", y = ylab, colour = NULL, title = title) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 9),
          legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
          legend.text = element_text(size = 7))
}

re_panels <- Map(function(g) mk("RE_Share_pct", "Renewable energy share (%)", names(GROUPS)[g], GROUPS[[g]]), seq_along(GROUPS))
mr_panels <- Map(function(g) mk("Mineral_Rents_pctGDP", "Mineral rents (% of GDP)", names(GROUPS)[g], GROUPS[[g]]), seq_along(GROUPS))

row1 <- wrap_plots(re_panels, nrow = 1)
row2 <- wrap_plots(mr_panels, nrow = 1)
final <- row1 / row2 +
  plot_annotation(title = "Figure 1",
    subtitle = "Renewable energy share (top row) and mineral rents (bottom row) by country group, 2000-2023.") &
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey40"))

ggsave("output/figure_01_trends.pdf", final, width = 14, height = 8, device = cairo_pdf)
ggsave("output/figure_01_trends.png", final, width = 14, height = 8, dpi = 300)
cat("Figure 1 saved to output/.\n")

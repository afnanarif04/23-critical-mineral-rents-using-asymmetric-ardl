# ============================================================
# figure_02_prices_partialsums.R
# Top: global critical mineral prices.
# Bottom: cumulative positive and negative partial sums of mineral rents
#         by country group.
# Run AFTER 01_data_preparation.R (requires results/panel_processed.csv).
# ============================================================
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
if (!dir.exists("output")) dir.create("output")

library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(readr); library(scales)

panel <- read_csv("results/panel_processed.csv", show_col_types = FALSE)
common <- panel %>%
  select(Year, Lithium_USD_t, Copper_USD_t, Cobalt_USD_t, Nickel_USD_t) %>%
  distinct() %>% arrange(Year)

mk_price <- function(col, lab, col_, tag) {
  ggplot(common, aes(x = Year, y = .data[[col]] / 1000)) +
    geom_line(colour = col_, linewidth = 1.1) +
    geom_point(colour = col_, size = 1.5, alpha = 0.8) +
    scale_x_continuous(breaks = c(2000, 2010, 2020)) +
    labs(x = "Year", y = lab, title = tag) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 9))
}

p_li <- mk_price("Lithium_USD_t", "Lithium ('000 USD/t)", "#1f4e79", "(a) Lithium")
p_cu <- mk_price("Copper_USD_t",  "Copper ('000 USD/t)",  "#7b2d00", "(b) Copper")
p_co <- mk_price("Cobalt_USD_t",  "Cobalt ('000 USD/t)",  "#145a32", "(c) Cobalt")
p_ni <- mk_price("Nickel_USD_t",  "Nickel ('000 USD/t)",  "#5b2c6f", "(d) Nickel")

GROUPS <- list(
  "(e) South America"   = c("Chile","Peru","Bolivia","Brazil"),
  "(f) Africa"           = c("Congo, Dem. Rep.","Zambia","South Africa"),
  "(g) Asia-Pacific I"   = c("Australia","Indonesia","Philippines"),
  "(h) Asia-Pacific II"  = c("Papua New Guinea","Mongolia"),
  "(i) C. Asia & N. Am"  = c("Kazakhstan","Russian Federation","Canada")
)

mk_ps <- function(countries, tag) {
  sub <- panel %>% filter(Country %in% countries) %>%
    group_by(Year) %>%
    summarise(MR_pos_mean = mean(MR_pos, na.rm = TRUE),
              MR_neg_mean = mean(MR_neg, na.rm = TRUE), .groups = "drop")
  ggplot(sub, aes(x = Year)) +
    geom_area(aes(y = MR_pos_mean), fill = "#2e86c1", alpha = 0.55) +
    geom_area(aes(y = MR_neg_mean), fill = "#c0392b", alpha = 0.55) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "black") +
    geom_line(aes(y = MR_pos_mean), colour = "#1a5276", linewidth = 0.7) +
    geom_line(aes(y = MR_neg_mean), colour = "#922b21", linewidth = 0.7) +
    scale_x_continuous(breaks = c(2000, 2010, 2020)) +
    labs(x = "Year", y = "Cumulative partial sum", title = tag) +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 9))
}

ps_panels <- Map(mk_ps, GROUPS, names(GROUPS))
row1 <- (p_li | p_cu | p_co | p_ni) + plot_layout(ncol = 4)
row2 <- wrap_plots(ps_panels, nrow = 1)
final <- row1 / row2 + plot_layout(heights = c(1, 1)) +
  plot_annotation(title = "Figure 2",
    subtitle = "Top: global critical mineral prices. Bottom: cumulative positive (blue) and negative (red) partial sums of mineral rents by country group.") &
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey40"))

ggsave("output/figure_02_prices_partialsums.pdf", final, width = 14, height = 8, device = cairo_pdf)
ggsave("output/figure_02_prices_partialsums.png", final, width = 14, height = 8, dpi = 300)
cat("Figure 2 saved to output/.\n")

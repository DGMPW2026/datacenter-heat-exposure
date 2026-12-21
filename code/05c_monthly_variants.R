# ============================================================
# 05c_monthly_variants.R
# Purpose: Monthly days above threshold for the top-25 counties (Figures 3-4).
#          Sourced by script 05; run after 04.
#   Used in the paper: B4 = Figure 3 (WBGT), B3 = Figure 4 (heat index).
#   H (heatmap) is an alternative layout, not in the paper.
#   H  heatmap: counties (rows, table order) x months (columns); fill = share
#      of days at/above threshold; cell label = days; panels WBGT >= 77°F and
#      HI >= 80°F (replaces Figures 3 and 4 with one figure)
#   B3/B4  fixed bar panels: legend at bottom (not clipped), HI thresholds
#      80/90°F (OSHA proposed-rule initial / high-heat triggers), WBGT
#      77/82.4/90°F; bars are nested (each bar counts days at or above that
#      threshold), drawn as outlined steps so they do not read as stacked.
# Same month-by-month rule as scripts 04/05 (>= 10 valid days per sensor-month,
# counts rescaled to full month, averaged across reporting in-county sensors).
# Output: outputs/figures/monthly_variants/
# ============================================================

library(tidyverse)
library(sf)
library(here)

MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
FONT <- ""
OUT  <- here("outputs", "figures", "monthly_variants")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
heat_clean   <- readRDS(here("outputs", "heat_clean.rds"))
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
master_table <- readRDS(here("outputs", "master_table.rds"))

top <- master_table %>%
  arrange(desc(observed_burden_2025_WBGT)) %>% head(25) %>%
  mutate(rank = row_number(),
         state_abbr = state.abb[match(STATE_NAME, state.name)],
         label = paste0(NAME, ", ", state_abbr, " (n=", n_sensors_wbgt, ")")) %>%
  select(GEOID, rank, label)

sensor_county <- function(clean) {
  clean %>% distinct(Id, Latitude, Longitude) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) %>%
    st_join(counties_sf, join = st_intersects, left = FALSE) %>%
    st_drop_geometry() %>% select(Id, GEOID) %>% distinct(Id, .keep_all = TRUE)
}

monthly_days <- function(clean, value_col, thresholds, sensor_cty) {
  clean %>%
    inner_join(sensor_cty, by = "Id") %>%
    filter(GEOID %in% top$GEOID) %>%
    group_by(Id, GEOID, month) %>%
    summarise(n_days = n(),
              across(all_of(value_col), list), .groups = "drop") %>%
    filter(n_days >= MIN_DAYS_PER_SENSOR_MONTH) %>%
    crossing(threshold = thresholds) %>%
    mutate(days = map2_dbl(.data[[value_col]], threshold, ~ sum(.x >= .y, na.rm = TRUE)),
           days = days / n_days * DAYS_IN_MONTH[as.character(month)]) %>%
    group_by(GEOID, month, threshold) %>%
    summarise(days = mean(days), .groups = "drop") %>%
    mutate(share = days / DAYS_IN_MONTH[as.character(month)]) %>%
    left_join(top, by = "GEOID") %>%
    mutate(month_label = factor(month.abb[month], levels = month.abb[4:10]),
           label = fct_reorder(label, -rank))
}

hi_m   <- monthly_days(heat_clean, "heat_index_max", c(80, 90), sensor_county(heat_clean))
wbgt_m <- monthly_days(wbgt_clean, "wbgt_max", c(77, 82.4, 90), sensor_county(wbgt_clean))

base_theme <- theme_minimal(base_size = 9, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, color = "gray30"),
        panel.grid = element_blank(),
        legend.position = "bottom")

# ---- H: heatmap (one figure, two panels) ----
heat_df <- bind_rows(
  wbgt_m %>% filter(threshold == 77) %>% mutate(panel = "WBGT >= 77°F (moderate-work limit)"),
  hi_m   %>% filter(threshold == 80) %>% mutate(panel = "Heat index >= 80°F (initial trigger)")
) %>% mutate(panel = factor(panel, levels = c("WBGT >= 77°F (moderate-work limit)",
                                              "Heat index >= 80°F (initial trigger)")))

pH <- ggplot(heat_df, aes(month_label, label, fill = share)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = round(days), color = share > 0.6), size = 2.4, show.legend = FALSE) +
  scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1, limits = c(0, 1),
                       labels = scales::percent, name = "Share of days at or above threshold") +
  facet_wrap(~ panel, nrow = 1) +
  labs(title = "Monthly days at or above heat-stress thresholds, top 25 counties, April-October 2025",
       subtitle = "Rows in Table 1-2 order (sensor-observed burden); n = sensors; cell value = days\nDaily maximum 1-hour mean; county sensor mean",
       x = NULL, y = NULL) +
  base_theme +
  theme(legend.key.width = unit(1.6, "cm"), strip.text = element_text(face = "bold", size = 9))
ggsave(file.path(OUT, "H_heatmap_top25.png"), pH, width = 220, height = 190, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(OUT, "H_heatmap_top25.pdf"), pH, width = 220, height = 190, units = "mm")

# ---- B3 / B4: fixed bar panels (nested thresholds drawn as outlined steps) ----
bar_plot <- function(df, colors, title, legend_title) {
  df <- df %>% mutate(thr = factor(paste0(">= ", threshold, "°F"), levels = paste0(">= ", sort(unique(threshold)), "°F")),
                      label = fct_reorder(label, rank))
  ggplot(df, aes(month_label, days, fill = thr)) +
    geom_col(position = "identity", width = 0.8, color = "grey20", linewidth = 0.15) +
    facet_wrap(~ label, ncol = 5) +
    scale_fill_manual(values = colors, name = legend_title) +
    scale_y_continuous(limits = c(0, 31), breaks = c(0, 10, 20, 30)) +
    labs(title = title,
         subtitle = "Each bar counts days at or above that threshold; higher thresholds are subsets drawn in front (not stacked)\nDaily maximum 1-hour mean; county sensor mean",
         x = NULL, y = "Mean days per sensor") +
    base_theme +
    theme(panel.grid.major.y = element_line(color = "grey90"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          strip.text = element_text(face = "bold", size = 7.5))
}
pB3 <- bar_plot(hi_m, c("#fed976", "#e31a1c"),
                "Monthly days at or above heat-index thresholds, top 25 counties, April-October 2025",
                "Heat index (80°F initial / 90°F high-heat trigger)")
pB4 <- bar_plot(wbgt_m, c("#fed976", "#fd8d3c", "#bd0026"),
                "Monthly days at or above WBGT thresholds, top 25 counties, April-October 2025",
                "WBGT (77°F unacclimatized limit / 82.4°F acclimatized limit / 90°F extreme conditions)")
for (nm in c("B3_bars_heat_index", "B4_bars_wbgt")) {
  p <- if (nm == "B3_bars_heat_index") pB3 else pB4
  ggsave(file.path(OUT, paste0(nm, ".png")), p, width = 200, height = 230, units = "mm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(nm, ".pdf")), p, width = 200, height = 230, units = "mm")
}
message("Saved monthly variants to ", OUT)

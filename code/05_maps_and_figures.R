# ============================================================
# 05_maps_and_figures.R
# Purpose: Produce Figures 1-4 of the paper (Figure 5 is made in script 09c):
#   Figure 1 - (A) July 2025 mean daily-max WBGT (county sensor mean);
#              (B) planned data-center capacity by county (panel E in 05b)
#   Figure 2 - (A) days with WBGT >= 77°F; (B) days with HI >= 80°F;
#              outlines on the 120 analyzed counties (panels A, A_HI in 05b)
#   Figure 3 - Monthly WBGT bar chart, top 25 counties (05c, B4)
#   Figure 4 - Monthly HI bar chart, top 25 counties  (05c, B3)
#   Extra    - Monthly heatmap of the top 25 counties (05c; not in the paper)
#
# County aggregation (see Methods):
#   County sensor mean ("sensormean" in variable names): average across
#     in-county sensors. Used for every map, the monthly bar charts, Tables 1-2
#     day counts and the burden calculation (script 04).
#   County day max ("daymax" in file and variable names): highest in-county sensor each day. Reported
#     only as an upper-bound column in Table 1 (rises with sensor count).
#
# WBGT bands: unacclimatized limits for continuous work, which agree between
# the NIOSH 2016 RAL formula (RAL = 59.9 - 14.1*log10(M)) and the ACGIH Action
# Limit (75-100% work):
#   Moderate work (300 W) = 25°C / 77°F
#   Light work    (180 W) = 28°C / 82.4°F (also the ACGIH TLV for acclimatized
#                           workers at moderate work; co-primary in script 12)
# (Heavy work, 415 W: NIOSH RAL 23°C / 73.4°F; ACGIH lists no continuous value.)
# Figure 3 also shows 90°F WBGT to distinguish extreme conditions (TB MED 507 Category 5).
# Sensors are assigned to counties with st_intersects (no sensor falls on a
#   county boundary, so st_within gives the same result).
# ============================================================

library(tidyverse)
library(sf)
library(here)

dir.create(here("outputs", "figures"), showWarnings = FALSE, recursive = TRUE)

# ---- Configuration ----
TOP_BURDEN_PANEL_N   <- 25
# Same month-by-month rule as script 04
MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
MAP_CRS              <- 5070

# ---- 1. Load data ----
counties_sf     <- readRDS(here("outputs", "counties_sf.rds"))
heat_daymax    <- readRDS(here("outputs", "heat_per_county_july_daymax.rds"))
# Maps use the county sensor mean (sensormean); the county day max (daymax) rises
# with the number of in-county sensors.
heat_sensormean    <- readRDS(here("outputs", "heat_per_county_july.rds"))
wbgt_sensormean    <- readRDS(here("outputs", "wbgt_per_county_july.rds"))
wbgt_daymax    <- readRDS(here("outputs", "wbgt_per_county_july_daymax.rds"))
heat_monthly    <- readRDS(here("outputs", "heat_per_county_monthly_daymax.rds"))
master_table    <- readRDS(here("outputs", "master_table.rds"))
heat_clean      <- readRDS(here("outputs", "heat_clean.rds"))
wbgt_clean      <- readRDS(here("outputs", "wbgt_clean.rds"))

message("Data loaded.")

# ---- 2. All data-center counties (for outlines) + top burden counties (for panels) ----
data_centers <- read_csv(here("data", "data_centers_by_county.csv"))

state_lookup <- tibble(
  state = c(state.abb, "DC"),
  STATE_NAME = c(state.name, "District of Columbia")
)

# County matching with name corrections (see 00_county_name_fixes.R)
source(here("scripts", "00_county_name_fixes.R"))
dc_counties_all <- match_dc_to_counties(data_centers, counties_sf) %>%
  filter(planned_capacity_mw > 0) %>%
  filter(!is.na(GEOID)) %>%
  pull(GEOID)

message("Data-center counties to outline: ", length(dc_counties_all))

top_burden_counties <- master_table %>%
  arrange(desc(observed_burden_2025_WBGT)) %>%
  head(TOP_BURDEN_PANEL_N) %>%
  pull(GEOID)

county_order <- master_table %>%
  arrange(desc(observed_burden_2025_WBGT)) %>%
  head(TOP_BURDEN_PANEL_N) %>%
  mutate(state_abbr  = state.abb[match(STATE_NAME, state.name)],
         county_label = paste0(NAME, ", ", state_abbr)) %>%
  pull(county_label)

# ---- 3-5. Day-map helper (build_day_map; not used for the published figures) ----
# Note on map design: the July-mean maps with three bins were saturated
# (86% of counties in the top WBGT bin), used retired NWS category names, and
# used a red/green palette. The maps now show the exposure metric that drives
# the burden estimates: days at or above threshold, April-October 2025, from
# the daily maximum 1-hour mean (county sensor mean, month-by-month rule from script 04).
# Single-hue YlOrRd palette (colorblind-safe). Planned capacity is shown as
# circles sized by MW (filled = county with complete sensor coverage; hollow =
# no or incomplete coverage). July means remain in Table 1.
county_days <- readRDS(here("outputs", "county_days_above_threshold.rds"))
N_SEASON_MONTHS <- 7

dc_mw <- match_dc_to_counties(data_centers, counties_sf) %>%
  filter(!is.na(GEOID), planned_capacity_mw > 0) %>%
  group_by(GEOID) %>%
  summarise(planned_mw = sum(planned_capacity_mw), .groups = "drop")

DAY_BREAKS <- c(-Inf, 60, 90, 120, 150, 180, Inf)
DAY_LABELS <- c("< 60", "60-89", "90-119", "120-149", "150-179", ">= 180")
NO_DATA    <- "No or incomplete sensor data"
DAY_COLORS <- setNames(c("#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026", "#d9d9d9"),
                       c(DAY_LABELS, NO_DATA))

state_outlines <- counties_sf %>%
  group_by(STATE_NAME) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

build_day_map <- function(day_col, months_col, legend_title, title, subtitle) {
  complete <- county_days %>%
    filter(.data[[months_col]] == N_SEASON_MONTHS) %>%
    select(GEOID, days = all_of(day_col))
  polys <- counties_sf %>%
    left_join(complete, by = "GEOID") %>%
    mutate(day_bin = as.character(cut(days, DAY_BREAKS, labels = DAY_LABELS, right = FALSE)),
           day_bin = factor(coalesce(day_bin, NO_DATA), levels = c(DAY_LABELS, NO_DATA)))
  pts <- counties_sf %>%
    inner_join(dc_mw, by = "GEOID") %>%
    st_point_on_surface() %>%
    mutate(coverage = factor(if_else(GEOID %in% complete$GEOID,
                                     "Complete sensor coverage", "No or incomplete coverage"),
                             levels = c("Complete sensor coverage", "No or incomplete coverage")))
  ggplot() +
    geom_sf(data = polys, aes(fill = day_bin), color = NA) +
    geom_sf(data = state_outlines, fill = NA, color = "white", linewidth = 0.25) +
    geom_sf(data = pts, aes(size = planned_mw, shape = coverage),
            fill = "grey15", color = "black", alpha = 0.35, stroke = 0.5) +
    scale_fill_manual(values = DAY_COLORS, name = legend_title, drop = FALSE) +
    scale_size_area(max_size = 8, breaks = c(500, 2000, 5000, 10000),
                    labels = scales::comma, name = "Planned capacity (MW)") +
    scale_shape_manual(values = c("Complete sensor coverage" = 21,
                                  "No or incomplete coverage" = 1),
                       name = "Data-center county") +
    guides(fill  = guide_legend(order = 1),
           size  = guide_legend(order = 2),
           shape = guide_legend(order = 3, override.aes = list(size = 3))) +
    coord_sf(crs = MAP_CRS, datum = NA) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_size = 10) +
    theme(
      plot.title    = element_text(face = "bold", size = 12, hjust = 0),
      plot.subtitle = element_text(size = 9, color = "gray30", hjust = 0),
      legend.position = "right",
      legend.title  = element_text(size = 9, face = "bold"),
      legend.text   = element_text(size = 8),
      plot.margin   = margin(8, 8, 8, 8)
    )
}

# Colors for the monthly bar charts (Figures 3-4)
threshold_colors_hi <- c(
  ">=80°F"  = "#fed976",
  ">=85°F"  = "#feb24c",
  ">=90°F"  = "#fd8d3c",
  ">=103°F" = "#bd0026"
)
threshold_colors_wbgt <- c(
  ">=77°F (moderate-work limit)" = "#fed976",
  ">=82.4°F (acclimatized limit)"  = "#fd8d3c",
  ">=90°F (reference)"           = "#bd0026"
)

# ---- Figure 1A. July heat map ----
# Shows how hot July 2025 was: mean daily maximum 1-hour WBGT, county sensor mean.
# 2°F bands avoid the saturation of the earlier 3-bin map (half of counties
# fall between 84 and 89°F). No data-center markers, to keep it a pure heat map.
JULY_BREAKS <- c(-Inf, 80, 82, 84, 86, 88, 90, Inf)
JULY_LABELS <- c("< 80", "80-81.9", "82-83.9", "84-85.9", "86-87.9", "88-89.9", ">= 90")
JULY_NO     <- "No July sensor data"
JULY_COLORS <- setNames(c("#ffffcc", "#ffeda0", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026", "#d9d9d9"),
                        c(JULY_LABELS, JULY_NO))

july_polys <- counties_sf %>%
  left_join(wbgt_sensormean %>% select(GEOID, avg_july_max_wbgt), by = "GEOID") %>%
  mutate(july_bin = as.character(cut(avg_july_max_wbgt, JULY_BREAKS, labels = JULY_LABELS, right = FALSE)),
         july_bin = factor(coalesce(july_bin, JULY_NO), levels = c(JULY_LABELS, JULY_NO)))

fig_july <- ggplot() +
  geom_sf(data = july_polys, aes(fill = july_bin), color = NA) +
  geom_sf(data = state_outlines, fill = NA, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = JULY_COLORS, name = "July mean daily-max\nWBGT (°F)", drop = FALSE) +
  coord_sf(crs = MAP_CRS, datum = NA) +
  labs(title = "July 2025 mean daily-maximum WBGT",
       subtitle = "Daily maximum 1-hour mean; county sensor mean") +
  theme_void(base_size = 10) +
  theme(
    plot.title    = element_text(face = "bold", size = 12, hjust = 0),
    plot.subtitle = element_text(size = 9, color = "gray30", hjust = 0),
    legend.position = "right",
    legend.title  = element_text(size = 9, face = "bold"),
    legend.text   = element_text(size = 8),
    plot.margin   = margin(8, 8, 8, 8)
  )

# (saved below as panel A of Figure 1)

# ---- Figures 1-2. Two-panel maps ----
# Panels are built in 05b_map_variants.R: pE (planned capacity), pA (WBGT days),
# pA_hi (heat-index days). Stacked vertically with patchwork, tagged A and B.
library(patchwork)
source(here("scripts", "05b_map_variants.R"), local = TRUE)
save_fig <- function(p, name, h) {
  ggsave(here("outputs", "figures", paste0(name, ".png")), p, width = 200, height = h, units = "mm", dpi = 300, bg = "white")
  ggsave(here("outputs", "figures", paste0(name, ".pdf")), p, width = 200, height = h, units = "mm")
}
# Published figures carry no titles or subtitles (that information is in the
# figure legends); panels are labeled A and B only.
no_title <- function(p) p + labs(title = NULL, subtitle = NULL)
tagged <- function(p1, p2) {
  (no_title(p1) / no_title(p2)) + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 14))
}
save_fig(tagged(fig_july, pE), "figure1_july_wbgt_and_planned_capacity", h = 205)
save_fig(tagged(pA, pA_hi),    "figure2_wbgt_and_hi_days_maps",          h = 205)
message("Saved Figures 1-2 (two-panel maps).")

# ---- Figures 3-4 + monthly heatmap ----
# Built in 05c_monthly_variants.R (same month-by-month rule as script 04).
# Fig 3 = WBGT bars (77/82.4/90°F); Fig 4 = heat index bars (80/90°F = OSHA
# proposed-rule initial and high-heat triggers). Bars are nested, not stacked.
source(here("scripts", "05c_monthly_variants.R"), local = TRUE)
save_fig(no_title(pB4), "figure3_wbgt_monthly_panel", h = 215)
save_fig(no_title(pB3), "figure4_hi_monthly_panel",   h = 215)
mv <- here("outputs", "figures", "monthly_variants")
for (ext in c("png", "pdf")) {
  file.copy(file.path(mv, paste0("H_heatmap_top25.", ext)),
            here("outputs", "figures", paste0("figure_monthly_heatmap_top25.", ext)), overwrite = TRUE)
}
message("Saved Figures 3-4 and the monthly heatmap (figure_monthly_heatmap_top25, not in the paper).")

message("\n== All figures saved to outputs/figures/ ==")

# ============================================================
# 05b_map_variants.R
# Purpose: Builds the map panels used in Figures 1-2 (sourced by script 05)
#          and writes each panel to outputs/figures/map_variants/. Day-count
#          panels show days with daily-max 1-hour WBGT >= 77°F (or HI >= 80°F),
#          Apr-Oct 2025, county sensor mean.
#   Used in the paper: E = Figure 1B, A = Figure 2A, A_HI = Figure 2B.
#   Panels B, C, D and E2 are alternative layouts kept for reference.
#   A  outlines on the analyzed counties (planned MW > 0, complete sensor data)
#   B  outlines on the top-25 counties in Tables 1-2 only
#   C  circles sized by planned MW (current Figure 2)
#   D  no data-center markers
#   E  separate map of planned data-center capacity (greens)
#   E2 separate map of operating data-center capacity (purples)
# Output: outputs/figures/map_variants/
# ============================================================

library(tidyverse)
library(sf)
library(here)

source(here("scripts", "00_county_name_fixes.R"))
MAP_CRS <- 5070
N_SEASON_MONTHS <- 7
FONT <- ""          # leave "" for the system default font
OUT  <- here("outputs", "figures", "map_variants")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
county_days  <- readRDS(here("outputs", "county_days_above_threshold.rds"))
master_table <- readRDS(here("outputs", "master_table.rds"))
data_centers <- read_csv(here("data", "data_centers_by_county.csv"), show_col_types = FALSE)

dc_mw <- match_dc_to_counties(data_centers, counties_sf) %>%
  filter(!is.na(GEOID), planned_capacity_mw > 0) %>%
  group_by(GEOID) %>%
  summarise(planned_mw = sum(planned_capacity_mw), .groups = "drop")

top25 <- master_table %>% arrange(desc(observed_burden_2025_WBGT)) %>% head(25) %>% pull(GEOID)

complete <- county_days %>%
  filter(wbgt_months_covered == N_SEASON_MONTHS) %>%
  select(GEOID, days = days_ge_77_wbgt)

DAY_BREAKS <- c(-Inf, 60, 90, 120, 150, 180, Inf)
DAY_LABELS <- c("< 60", "60-89", "90-119", "120-149", "150-179", ">= 180")
NO_DATA    <- "No or incomplete sensor data"
DAY_COLORS <- setNames(c("#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026", "#d9d9d9"),
                       c(DAY_LABELS, NO_DATA))

polys <- counties_sf %>%
  left_join(complete, by = "GEOID") %>%
  mutate(day_bin = as.character(cut(days, DAY_BREAKS, labels = DAY_LABELS, right = FALSE)),
         day_bin = factor(coalesce(day_bin, NO_DATA), levels = c(DAY_LABELS, NO_DATA)))

states <- counties_sf %>% group_by(STATE_NAME) %>% summarise(geometry = st_union(geometry), .groups = "drop")

base_theme <- theme_void(base_size = 10, base_family = FONT) +
  theme(plot.title = element_text(face = "bold", size = 12, hjust = 0),
        plot.subtitle = element_text(size = 9, color = "gray30", hjust = 0),
        legend.position = "right",
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 8),
        plot.margin = margin(8, 8, 8, 8))

base_map <- function() {
  ggplot() +
    geom_sf(data = polys, aes(fill = day_bin), color = NA) +
    geom_sf(data = states, fill = NA, color = "white", linewidth = 0.25) +
    scale_fill_manual(values = DAY_COLORS, name = "Days with WBGT >= 77°F", drop = FALSE) +
    guides(fill = guide_legend(order = 1))
}
finish <- function(p, subtitle) {
  p + coord_sf(crs = MAP_CRS, datum = NA) +
    labs(title = "Days at or above the 77°F unacclimatized moderate-work WBGT limit, April-October 2025",
         subtitle = subtitle) + base_theme
}
save_map <- function(p, name) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = 200, height = 130, units = "mm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = 200, height = 130, units = "mm")
}

# A: outlines on all data-center counties
# Outline only the analyzed counties (planned MW > 0 AND a reporting
# sensor in every month Apr-Oct for both HI and WBGT), i.e. the 120 in master_table.
OUTL_LBL <- paste0("Analyzed county (n = ", nrow(master_table), ")")
outl_all <- counties_sf %>% filter(GEOID %in% master_table$GEOID) %>% mutate(lbl = OUTL_LBL)
pA <- base_map() +
  geom_sf(data = outl_all, aes(color = lbl), fill = NA, linewidth = 0.35) +
  scale_color_manual(values = setNames("black", OUTL_LBL), name = NULL)
pA <- finish(pA, "Black outlines = analyzed counties (planned data-center capacity and complete sensor data)")
save_map(pA, "A_outlines_all_dc_counties")

# B: outlines on top-25 counties only
outl_top <- counties_sf %>% filter(GEOID %in% top25) %>% mutate(lbl = "Top 25 counties (Tables 1-2)")
pB <- base_map() +
  geom_sf(data = outl_top, aes(color = lbl), fill = NA, linewidth = 0.6) +
  scale_color_manual(values = c("Top 25 counties (Tables 1-2)" = "black"), name = NULL)
save_map(finish(pB, "Black outlines = top 25 counties by sensor-observed worker-exposure burden (Tables 1-2)"), "B_outlines_top25")

# C: circles sized by planned MW
pts <- counties_sf %>% inner_join(dc_mw, by = "GEOID") %>% st_point_on_surface() %>%
  mutate(coverage = factor(if_else(GEOID %in% complete$GEOID, "Complete sensor coverage", "No or incomplete coverage"),
                           levels = c("Complete sensor coverage", "No or incomplete coverage")))
pC <- base_map() +
  geom_sf(data = pts, aes(size = planned_mw, shape = coverage), fill = "grey15", color = "black", alpha = 0.35, stroke = 0.5) +
  scale_size_area(max_size = 8, breaks = c(500, 2000, 5000, 10000), labels = scales::comma, name = "Planned capacity (MW)") +
  scale_shape_manual(values = c("Complete sensor coverage" = 21, "No or incomplete coverage" = 1), name = "Data-center county") +
  guides(size = guide_legend(order = 2), shape = guide_legend(order = 3, override.aes = list(size = 3)))
save_map(finish(pC, "Circles = planned data-center capacity (filled = complete sensor coverage)"), "C_circles_planned_MW")

# D: no markers
save_map(finish(base_map(), "Daily maximum 1-hour mean; county sensor mean"), "D_no_markers")

# E / E2: capacity maps with their own color scales
#   E  = planned (not yet operating) capacity, greens
#   E2 = operating capacity, purples (much smaller totals, so different bins)
#   Counties with listed facilities but 0 MW reported get their own category.
dc_all <- match_dc_to_counties(data_centers, counties_sf) %>%
  filter(!is.na(GEOID)) %>%
  group_by(GEOID) %>%
  summarise(planned_mw = sum(planned_capacity_mw), planned_n = sum(planned_count),
            operating_mw = sum(operating_capacity_mw), operating_n = sum(operating_count),
            .groups = "drop")

capacity_map <- function(mw_col, n_col, breaks, labels, colors, legend_title, title, subtitle, name) {
  NOT_REPORTED <- "Facilities listed, MW not reported"
  NONE         <- "None listed"
  pal <- setNames(c(colors, "#d9d9d9", "#f7f7f7"), c(labels, NOT_REPORTED, NONE))
  polys_c <- counties_sf %>%
    left_join(dc_all, by = "GEOID") %>%
    mutate(mw = .data[[mw_col]], n = .data[[n_col]],
           bin = case_when(
             !is.na(mw) & mw > 0 ~ as.character(cut(mw, breaks, labels = labels, right = FALSE)),
             !is.na(n) & n > 0   ~ NOT_REPORTED,
             TRUE                ~ NONE),
           bin = factor(bin, levels = c(labels, NOT_REPORTED, NONE)))
  p <- ggplot() +
    geom_sf(data = polys_c, aes(fill = bin), color = NA) +
    geom_sf(data = states, fill = NA, color = "grey60", linewidth = 0.25) +
    scale_fill_manual(values = pal, name = legend_title, drop = FALSE) +
    coord_sf(crs = MAP_CRS, datum = NA) +
    labs(title = title, subtitle = subtitle) +
    base_theme
  save_map(p, name)
  invisible(p)
}

pE <- capacity_map("planned_mw", "planned_n",
             breaks = c(0, 100, 500, 1000, 2500, 5000, Inf),
             labels = c("< 100", "100-499", "500-999", "1,000-2,499", "2,500-4,999", ">= 5,000"),
             colors = c("#edf8e9", "#c7e9c0", "#a1d99b", "#74c476", "#31a354", "#006d2c"),
             legend_title = "Planned capacity (MW)",
             title = "Planned data-center capacity by county",
             subtitle = "Planned (not yet operating) capacity; Cleanview export, March 2026",
             name = "E_planned_capacity_map")

capacity_map("operating_mw", "operating_n",
             breaks = c(0, 10, 50, 100, 250, 500, Inf),
             labels = c("< 10", "10-49", "50-99", "100-249", "250-499", ">= 500"),
             colors = c("#f2f0f7", "#dadaeb", "#bcbddc", "#9e9ac8", "#756bb1", "#54278f"),
             legend_title = "Operating capacity (MW)",
             title = "Operating data-center capacity by county",
             subtitle = "Capacity of operating facilities; Cleanview export, March 2026",
             name = "E2_operating_capacity_map")

# A_HI: heat-index companion to panel A. Days with daily-max
# 1-hour heat index >= 80°F (OSHA proposed-rule initial trigger), same bins,
# same outlines, counties with all 7 months of heat-index coverage.
complete_hi <- county_days %>%
  filter(hi_months_covered == N_SEASON_MONTHS) %>%
  select(GEOID, days = days_ge_80_hi)
polys_hi <- counties_sf %>%
  left_join(complete_hi, by = "GEOID") %>%
  mutate(day_bin = as.character(cut(days, DAY_BREAKS, labels = DAY_LABELS, right = FALSE)),
         day_bin = factor(coalesce(day_bin, NO_DATA), levels = c(DAY_LABELS, NO_DATA)))
pA_hi <- ggplot() +
  geom_sf(data = polys_hi, aes(fill = day_bin), color = NA) +
  geom_sf(data = states, fill = NA, color = "white", linewidth = 0.25) +
  scale_fill_manual(values = DAY_COLORS, name = "Days with HI >= 80°F", drop = FALSE) +
  guides(fill = guide_legend(order = 1)) +
  geom_sf(data = outl_all, aes(color = lbl), fill = NA, linewidth = 0.35) +
  scale_color_manual(values = setNames("black", OUTL_LBL), name = NULL) +
  coord_sf(crs = MAP_CRS, datum = NA) +
  labs(title = "Days at or above the 80°F heat-index trigger, April-October 2025",
       subtitle = "Black outlines = analyzed counties (planned data-center capacity and complete sensor data)") +
  base_theme
save_map(pA_hi, "A_HI_outlines_all_dc_counties")

message("Saved 7 map variants to ", OUT)

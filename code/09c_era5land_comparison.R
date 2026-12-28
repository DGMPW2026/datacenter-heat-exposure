# ============================================================
# 09c_era5land_comparison.R
# Purpose: Compare sensor-based heat exposure with ERA5-Land WBGT for the
#          same 120 counties, April-October 2025.
#
#   PRIMARY  - ERA5-Land county value from ALL grid cells in each county
#              (09a). Days at or above threshold are counted per cell and
#              averaged across the county's cells, parallel to the county
#              sensor mean. Represents the whole county, as gridded county
#              products do.
#   SECONDARY - Paired: each sensor against the grid cell it sits in, on the
#              days the sensor reported, run through the same month-by-month
#              rule as script 04 (>= 10 valid days per sensor-month; share of
#              days at or above threshold; mean across sensors; x days in month).
#
#   Difference decomposition per county (days >= 77 F):
#     sensor - paired   = data source (on-site sensor vs grid cell, same places)
#     paired - all cells = location (sensor sites vs whole county, both ERA5-Land)
#
# Inputs:  outputs/era5land_daily/*.csv.gz (09b), outputs/era5land_cells_*.csv (09a),
#          outputs/wbgt_clean.rds, outputs/master_table.rds
# Outputs: outputs/tables/era5land_comparison_county.csv  (all 120 counties; supplementary table)
#          outputs/tables/era5land_comparison_summary.csv (numbers for the text)
#          outputs/tables/era5land_paired_daily_stats.csv (sensor-day agreement)
#          outputs/figures/figure5_sensor_vs_era5land.png/.pdf (two panels)
#          outputs/tables/era5land_correlations.csv (Table 4)
# Author: David Martin, Perry Weather.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(patchwork)   # two-panel Figure 5 (install.packages("patchwork") once)
library(here)

MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
THRESHOLDS <- c(77, 82.4, 90)
PRIMARY <- 77
WORKDAY_FRACTION <- 250 / 365
BUILD_YEARS <- 730 / 365
TOP_N <- 25

era5 <- list.files(here("outputs", "era5land_daily"), pattern = "\\.csv\\.gz$", full.names = TRUE) %>%
  lapply(read_csv, show_col_types = FALSE) %>% bind_rows() %>%
  mutate(date = as.Date(date), month = as.integer(format(date, "%m")))
county_cells <- read_csv(here("outputs", "era5land_cells_county.csv"), col_types = cols(GEOID = col_character()))
sensor_cells <- read_csv(here("outputs", "era5land_cells_sensor.csv"), col_types = cols(GEOID = col_character()))
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
master_table <- readRDS(here("outputs", "master_table.rds"))
stopifnot(all(era5$month %in% 4:10), n_distinct(era5$date) == 214)

season_from_shares <- function(df) {           # df: GEOID, unit, month, share
  df %>% group_by(GEOID, month) %>% summarise(share = mean(share), .groups = "drop") %>%
    mutate(month_days = DAYS_IN_MONTH[as.character(month)]) %>%
    group_by(GEOID) %>% summarise(days = sum(share * month_days), .groups = "drop")
}

# ---- 1. PRIMARY: all grid cells in each county ----
cell_daily <- county_cells %>% inner_join(era5, by = c("lat" = "cell_lat", "lon" = "cell_lon"),
                                          relationship = "many-to-many")
primary <- lapply(THRESHOLDS, function(t) {
  cell_daily %>% group_by(GEOID, lat, lon, month) %>%
    summarise(share = mean(wbgt_max_F >= t), .groups = "drop") %>%
    season_from_shares() %>% mutate(threshold = t)
}) %>% bind_rows() %>%
  pivot_wider(names_from = threshold, values_from = days, names_prefix = "era5_all_days_ge_")
primary_july <- cell_daily %>% filter(month == 7) %>% group_by(GEOID, lat, lon) %>%
  summarise(m = mean(wbgt_max_F), .groups = "drop") %>%
  group_by(GEOID) %>% summarise(era5_all_july_mean = mean(m), era5_all_n_cells = n(), .groups = "drop")

# ---- 2. SECONDARY: paired sensor vs its grid cell, sensor-reporting days only ----
paired <- wbgt_clean %>%
  select(Id, date, month, sensor_wbgt = wbgt_max) %>%
  inner_join(sensor_cells %>% select(Id, GEOID, lat, lon), by = "Id") %>%
  inner_join(era5 %>% select(cell_lat, cell_lon, date, era5_wbgt = wbgt_max_F),
             by = c("lat" = "cell_lat", "lon" = "cell_lon", "date"))
paired_valid <- paired %>% group_by(Id, month) %>%
  filter(n() >= MIN_DAYS_PER_SENSOR_MONTH) %>% ungroup()

paired_days <- lapply(THRESHOLDS, function(t) {
  bind_rows(
    paired_valid %>% group_by(GEOID, Id, month) %>% summarise(share = mean(era5_wbgt >= t), .groups = "drop") %>%
      season_from_shares() %>% mutate(src = "era5_paired"),
    paired_valid %>% group_by(GEOID, Id, month) %>% summarise(share = mean(sensor_wbgt >= t), .groups = "drop") %>%
      season_from_shares() %>% mutate(src = "sensor_check")
  ) %>% mutate(threshold = t)
}) %>% bind_rows() %>%
  pivot_wider(names_from = c(src, threshold), values_from = days, names_glue = "{src}_days_ge_{threshold}")
paired_july <- paired_valid %>% filter(month == 7) %>% group_by(GEOID, Id) %>%
  summarise(e = mean(era5_wbgt), s = mean(sensor_wbgt), .groups = "drop") %>%
  group_by(GEOID) %>% summarise(era5_paired_july_mean = mean(e), .groups = "drop")

# The paired sensor counts must reproduce script 04 (same rule, same sensor-days)
chk <- paired_days %>% inner_join(master_table %>% select(GEOID, days_ge_77_wbgt), by = "GEOID")
message("Paired sensor-day check vs script 04 (days >= 77 F): max abs difference = ",
        round(max(abs(chk$sensor_check_days_ge_77 - chk$days_ge_77_wbgt)), 2), " days")

# ---- 3. County comparison table ----
cmp <- master_table %>%
  select(GEOID, NAME, STATE_NAME, planned_capacity_mw, avg_concurrent_workers,
         sensor_days_ge_77 = days_ge_77_wbgt, sensor_july_mean = wbgt_sensormean_avg,
         observed_burden_2025_WBGT) %>%
  left_join(primary, by = "GEOID") %>% left_join(primary_july, by = "GEOID") %>%
  left_join(paired_days, by = "GEOID") %>% left_join(paired_july, by = "GEOID") %>%
  mutate(
    diff_days_all_minus_sensor    = era5_all_days_ge_77 - sensor_days_ge_77,
    diff_days_paired_minus_sensor = era5_paired_days_ge_77 - sensor_days_ge_77,
    part_data_source = sensor_days_ge_77 - era5_paired_days_ge_77,
    part_location    = era5_paired_days_ge_77 - era5_all_days_ge_77,
    diff_july_all_minus_sensor = era5_all_july_mean - sensor_july_mean,
    burden_era5_all = avg_concurrent_workers * era5_all_days_ge_77 * WORKDAY_FRACTION * BUILD_YEARS,
    rank_sensor   = min_rank(desc(observed_burden_2025_WBGT)),
    rank_era5_all = min_rank(desc(burden_era5_all))
  ) %>% arrange(rank_sensor)
stopifnot(nrow(cmp) == 120, !anyNA(cmp$era5_all_days_ge_77), !anyNA(cmp$era5_paired_days_ge_77))

# ---- 4. Paired daily agreement ----
pd <- paired_valid %>% mutate(d = era5_wbgt - sensor_wbgt)
agree <- function(t) {
  s <- pd$sensor_wbgt >= t; e <- pd$era5_wbgt >= t
  po <- mean(s == e); pe <- mean(s) * mean(e) + mean(!s) * mean(!e)
  tibble(threshold = t, pct_agree = 100 * po, kappa = (po - pe) / (1 - pe),
         pct_sensor_only = 100 * mean(s & !e), pct_era5_only = 100 * mean(!s & e))
}
daily_stats <- bind_rows(
  tibble(threshold = NA_real_, n_sensor_days = nrow(pd), n_sensors = n_distinct(pd$Id),
         mean_bias_F = mean(pd$d), median_bias_F = median(pd$d), mae_F = mean(abs(pd$d)),
         rmse_F = sqrt(mean(pd$d^2)), r = cor(pd$era5_wbgt, pd$sensor_wbgt)),
  bind_rows(lapply(THRESHOLDS, agree))
)
july_pd <- pd %>% filter(month == 7)
daily_stats <- bind_rows(daily_stats,
  tibble(threshold = NA_real_, n_sensor_days = nrow(july_pd), mean_bias_F = mean(july_pd$d),
         median_bias_F = median(july_pd$d), mae_F = mean(abs(july_pd$d)), r = cor(july_pd$era5_wbgt, july_pd$sensor_wbgt)) %>%
    mutate(n_sensors = NA_integer_, rmse_F = sqrt(mean(july_pd$d^2)), note = "July only"))

# ---- 5. Summary numbers for the text ----
sp <- function(x, y) unname(suppressWarnings(cor(x, y, method = "spearman")))
top_s <- cmp$GEOID[cmp$rank_sensor <= TOP_N]; top_e <- cmp$GEOID[cmp$rank_era5_all <= TOP_N]
summary_tbl <- tribble(
  ~measure, ~value,
  "Counties", nrow(cmp),
  "ERA5-Land grid cells (all-cells comparison)", sum(primary_july$era5_all_n_cells),
  "Median sensor days >= 77F", median(cmp$sensor_days_ge_77),
  "Median ERA5-Land days >= 77F, all cells", median(cmp$era5_all_days_ge_77),
  "Median ERA5-Land days >= 77F, paired cells", median(cmp$era5_paired_days_ge_77),
  "Median difference (ERA5 all cells - sensor), days", median(cmp$diff_days_all_minus_sensor),
  "IQR low, difference all cells - sensor", quantile(cmp$diff_days_all_minus_sensor, 0.25),
  "IQR high, difference all cells - sensor", quantile(cmp$diff_days_all_minus_sensor, 0.75),
  "Counties where ERA5-Land all cells < sensor", sum(cmp$diff_days_all_minus_sensor < 0),
  "Median part from data source (sensor - paired), days", median(cmp$part_data_source),
  "Median part from location (paired - all cells), days", median(cmp$part_location),
  "Share of ERA5-Land counties with >= 100 days, all cells", mean(cmp$era5_all_days_ge_77 >= 100),
  "Share of sensor counties with >= 100 days", mean(cmp$sensor_days_ge_77 >= 100),
  "Spearman rho, county days: sensor vs ERA5 all cells", sp(cmp$sensor_days_ge_77, cmp$era5_all_days_ge_77),
  "Spearman rho, county days: sensor vs ERA5 paired", sp(cmp$sensor_days_ge_77, cmp$era5_paired_days_ge_77),
  "Median July mean daily-max WBGT, sensor (F)", median(cmp$sensor_july_mean),
  "Median July mean daily-max WBGT, ERA5 all cells (F)", median(cmp$era5_all_july_mean),
  "Median July difference ERA5 all cells - sensor (F)", median(cmp$diff_july_all_minus_sensor),
  "Spearman rho, burden ranking sensor vs ERA5 all cells", sp(cmp$rank_sensor, cmp$rank_era5_all),
  "Top-25 overlap, burden ranking", length(intersect(top_s, top_e)),
  "Total burden ERA5 all cells as % of sensor", 100 * sum(cmp$burden_era5_all) / sum(cmp$observed_burden_2025_WBGT)
)

# ---- 6. Save tables ----
write_csv(cmp %>% mutate(across(where(is.double), ~ round(.x, 2))),
          here("outputs", "tables", "era5land_comparison_county.csv"))
write_csv(summary_tbl, here("outputs", "tables", "era5land_comparison_summary.csv"))
write_csv(daily_stats, here("outputs", "tables", "era5land_paired_daily_stats.csv"))

# ---- 7. Figure 5: (A) county July mean daily-max WBGT, (B) county days >= 77 F ----
# Sensors on x, ERA5-Land (all grid cells in county) on y; dashed line = 1:1; red = top 25.
lab <- cmp %>% filter(rank_sensor <= TOP_N) %>%
  mutate(label = paste0(NAME, ", ", state.abb[match(STATE_NAME, state.name)]))
panel <- function(xvar, yvar, xlab, ylab, tag, pad, labels = TRUE) {
  r <- cor(cmp[[xvar]], cmp[[yvar]])
  lims <- range(c(cmp[[xvar]], cmp[[yvar]])) + c(-pad, pad)
  ggplot(cmp, aes(.data[[xvar]], .data[[yvar]])) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
    geom_point(colour = "grey60", size = 1.6) +
    geom_point(data = lab, colour = "#B23A2E", size = 2) +
    { if (labels) ggrepel::geom_text_repel(data = lab, aes(label = label), size = 2.2, max.overlaps = 40,
                                           min.segment.length = 0, colour = "grey15", seed = 1) } +
    annotate("text", x = lims[1] + 0.03 * diff(lims), y = lims[2] - 0.03 * diff(lims),
             label = sprintf("r = %.2f", r), hjust = 0, vjust = 1, size = 3.2) +
    coord_equal(xlim = lims, ylim = lims) +
    labs(x = xlab, y = ylab, tag = tag) +
    theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
}
p_a <- panel("sensor_july_mean", "era5_all_july_mean",
             "Sensor July mean daily-max WBGT (\u00B0F)", "ERA5-Land July mean daily-max WBGT (\u00B0F)", "A", 0.5,
             labels = FALSE)   # top-25 points are clustered; names are shown in panel B
p_b <- panel("sensor_days_ge_77", "era5_all_days_ge_77",
             "Sensor days at or above 77\u00B0F WBGT", "ERA5-Land days at or above 77\u00B0F WBGT", "B", 5)
fig5 <- p_a + p_b
dir.create(here("outputs", "figures"), showWarnings = FALSE)
ggsave(here("outputs", "figures", "figure5_sensor_vs_era5land.png"), fig5, width = 11, height = 5.6, dpi = 300)
ggsave(here("outputs", "figures", "figure5_sensor_vs_era5land.pdf"), fig5, width = 11, height = 5.6)
ggsave(here("outputs", "figures", "figure5_sensor_vs_era5land_days.png"), p_b, width = 6.5, height = 6.5, dpi = 300)

message("Saved era5land_comparison_county.csv, era5land_comparison_summary.csv, ",
        "era5land_paired_daily_stats.csv and Figure 5.")
print(as.data.frame(summary_tbl))
print(as.data.frame(daily_stats))

# ---- 8. Simple correlations between the two sources ----
ct_row <- function(level, x, y, n_label) {
  pr <- cor.test(x, y, method = "pearson")
  sr <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  fit <- lm(y ~ x)
  tibble(level = level, n = length(x), n_label = n_label,
         pearson_r = unname(pr$estimate), r_ci_low = pr$conf.int[1], r_ci_high = pr$conf.int[2],
         r_squared = unname(pr$estimate)^2, p_value = pr$p.value,
         spearman_rho = unname(sr$estimate),
         slope = unname(coef(fit)[2]), intercept = unname(coef(fit)[1]),
         mean_diff_era5_minus_sensor = mean(y - x), median_diff_era5_minus_sensor = median(y - x))
}
cors <- bind_rows(
  ct_row("Daily max WBGT (F), each sensor vs its grid cell, all sensor-days", pd$sensor_wbgt, pd$era5_wbgt, "sensor-days"),
  ct_row("Daily max WBGT (F), July sensor-days only", july_pd$sensor_wbgt, july_pd$era5_wbgt, "sensor-days"),
  ct_row("County July mean daily-max WBGT (F), sensors vs ERA5-Land all cells", cmp$sensor_july_mean, cmp$era5_all_july_mean, "counties"),
  ct_row("County days >= 77F, sensors vs ERA5-Land all cells", cmp$sensor_days_ge_77, cmp$era5_all_days_ge_77, "counties"),
  ct_row("County days >= 77F, sensors vs ERA5-Land paired cells", cmp$sensor_days_ge_77, cmp$era5_paired_days_ge_77, "counties")
)
write_csv(cors, here("outputs", "tables", "era5land_correlations.csv"))
print(as.data.frame(cors %>% mutate(across(where(is.double), ~ signif(.x, 4)))), width = 200)

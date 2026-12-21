# ============================================================
# 08_threshold_sensitivity.R
# Purpose: Threshold sensitivity analysis. Recounts days at or above threshold with the
#          WBGT limit shifted by -1 and +1 deg F (76, 77, 78 deg F) and the
#          heat-index trigger shifted the same way (79, 80, 81 deg F), then
#          recomputes worker-exposure burden and the county ranking.
#
# Uses the same rules as script 04:
#   - daily maximum 1-hour rolling mean (wbgt_max, heat_index_max)
#   - month-by-month rule (sensor-month counts with >= 10 valid days;
#     county-month share = mean across reporting sensors; season total =
#     sum over Apr-Oct of share x days in month)
#   - the same 120 analyzed counties and workforce as master_table.rds
#     (the completeness rule does not depend on the threshold)
#
# Inputs:  outputs/wbgt_clean.rds, outputs/heat_clean.rds,
#          outputs/counties_sf.rds, outputs/master_table.rds
#          (run scripts 01-04 first, or source run_all.R)
# Outputs: outputs/tables/sensitivity_threshold_county.csv   (all 120 counties)
#          outputs/tables/sensitivity_threshold_summary.csv  (numbers for the text)
#
# Author: David Martin, Perry Weather.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(sf)
library(here)

# ---- 1. Constants (must match script 04) ----
MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
WORKDAY_FRACTION <- 250 / 365
BUILD_YEARS      <- 730 / 365
TOP_N            <- 25

WBGT_THRESHOLDS <- c(76, 77, 78)   # primary = 77 deg F
HI_THRESHOLDS   <- c(79, 80, 81)   # primary = 80 deg F

# ---- 2. Load data ----
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
heat_clean   <- readRDS(here("outputs", "heat_clean.rds"))
counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
master_table <- readRDS(here("outputs", "master_table.rds"))

# ---- 3. Sensor-to-county lookup (same join as script 04) ----
sensor_lookup <- function(clean_df) {
  clean_df %>%
    distinct(Id, Latitude, Longitude) %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) %>%
    st_join(counties_sf, join = st_intersects, left = FALSE) %>%
    st_drop_geometry() %>%
    select(Id, GEOID) %>%
    distinct(Id, .keep_all = TRUE)
}
wbgt_sensor_county <- sensor_lookup(wbgt_clean)
heat_sensor_county <- sensor_lookup(heat_clean)

# ---- 4. Season days at or above a threshold (same rule as script 04) ----
season_days_above <- function(clean_df, value_col, threshold, sensor_county) {
  clean_df %>%
    inner_join(sensor_county, by = "Id") %>%
    group_by(Id, GEOID, month) %>%
    summarise(n_days  = n(),
              days_ge = sum({{ value_col }} >= threshold, na.rm = TRUE),
              .groups = "drop") %>%
    filter(n_days >= MIN_DAYS_PER_SENSOR_MONTH) %>%
    mutate(share_ge = days_ge / n_days) %>%
    group_by(GEOID, month) %>%
    summarise(share_ge = mean(share_ge), .groups = "drop") %>%
    mutate(month_days = DAYS_IN_MONTH[as.character(month)]) %>%
    group_by(GEOID) %>%
    summarise(season_days = sum(share_ge * month_days), .groups = "drop")
}

# ---- 5. Days, burden and rank at each threshold, analyzed counties only ----
base <- master_table %>% select(GEOID, NAME, STATE_NAME, avg_concurrent_workers)

run_threshold <- function(index, threshold, clean_df, value_col, sensor_county) {
  season_days_above(clean_df, {{ value_col }}, threshold, sensor_county) %>%
    inner_join(base, by = "GEOID") %>%
    mutate(index = index, threshold_F = threshold,
           burden = avg_concurrent_workers * season_days * WORKDAY_FRACTION * BUILD_YEARS)
}

county_long <- bind_rows(
  lapply(WBGT_THRESHOLDS, function(t) run_threshold("WBGT", t, wbgt_clean, wbgt_max, wbgt_sensor_county)),
  lapply(HI_THRESHOLDS,   function(t) run_threshold("HI",   t, heat_clean, heat_index_max, heat_sensor_county))
) %>%
  group_by(index, threshold_F) %>%
  mutate(rank = min_rank(desc(burden))) %>%
  ungroup()

stopifnot(n_distinct(county_long$GEOID) == nrow(master_table))

# Check: the primary thresholds reproduce script 04
chk <- county_long %>%
  filter((index == "WBGT" & threshold_F == 77) | (index == "HI" & threshold_F == 80)) %>%
  select(GEOID, index, season_days) %>%
  pivot_wider(names_from = index, values_from = season_days) %>%
  inner_join(master_table %>% select(GEOID, days_ge_77_wbgt, days_ge_80_hi), by = "GEOID")
stopifnot(isTRUE(all.equal(chk$WBGT, chk$days_ge_77_wbgt)),
          isTRUE(all.equal(chk$HI,   chk$days_ge_80_hi)))
message("Primary thresholds reproduce script 04 day counts.")

# ---- 6. Summary against the primary threshold ----
summarise_index <- function(idx, primary) {
  d <- county_long %>% filter(index == idx)
  p <- d %>% filter(threshold_F == primary)
  top_primary <- p %>% filter(rank <= TOP_N) %>% pull(GEOID)
  d %>%
    group_by(threshold_F) %>%
    group_modify(function(g, key) {
      m <- inner_join(g, p %>% select(GEOID, days_p = season_days, rank_p = rank), by = "GEOID")
      tibble(
        counties                 = nrow(g),
        median_days              = median(g$season_days),
        share_counties_ge_100    = mean(g$season_days >= 100),
        median_change_days_vs_primary = median(m$season_days - m$days_p),
        min_change_days_vs_primary    = min(m$season_days - m$days_p),
        max_change_days_vs_primary    = max(m$season_days - m$days_p),
        spearman_rank_vs_primary = suppressWarnings(cor(m$rank, m$rank_p, method = "spearman")),
        top25_overlap_with_primary = sum(g$GEOID[g$rank <= TOP_N] %in% top_primary),
        total_burden             = sum(g$burden),
        total_burden_pct_of_primary = 100 * sum(g$burden) / sum(p$burden)
      )
    }) %>%
    ungroup() %>%
    mutate(index = idx, primary_threshold_F = primary, .before = 1)
}

summary_tbl <- bind_rows(summarise_index("WBGT", 77), summarise_index("HI", 80))

county_wide <- county_long %>%
  select(GEOID, NAME, STATE_NAME, index, threshold_F, season_days, burden, rank) %>%
  mutate(season_days = round(season_days, 1), burden = round(burden)) %>%
  pivot_wider(names_from = c(index, threshold_F),
              values_from = c(season_days, burden, rank), names_sep = "_") %>%
  arrange(rank_WBGT_77)

# ---- 7. Save ----
write_csv(county_wide, here("outputs", "tables", "sensitivity_threshold_county.csv"))
write_csv(summary_tbl, here("outputs", "tables", "sensitivity_threshold_summary.csv"))
message("Saved outputs/tables/sensitivity_threshold_county.csv and sensitivity_threshold_summary.csv")
print(as.data.frame(summary_tbl))

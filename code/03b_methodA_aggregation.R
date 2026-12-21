# ============================================================
# 03b_methodA_aggregation.R
# Purpose: County-level aggregation using the COUNTY DAY MAX
#          (called "Method A" in file and variable names).
#          For each county-day, take the max reading across all
#          in-county sensors; then average those daily maxima over
#          the time window. Reported in Table 1 only, as an upper
#          bound next to the county sensor mean, because it rises
#          with the number of in-county sensors.
# Note:    Outputs carry a "_methodA" suffix; the county sensor mean
#          outputs ("Method B") come from 03_spatial_join.R.
# Sensors are assigned to counties with st_intersects (no sensor falls on a
#   county boundary, so st_within gives the same result).
# ============================================================

library(tidyverse)
library(sf)
library(here)

# ---- 1. Load cleaned per-day data + county polygons ----
heat_clean  <- readRDS(here("outputs", "heat_clean.rds"))
wbgt_clean  <- readRDS(here("outputs", "wbgt_clean.rds"))
counties_sf <- readRDS(here("outputs", "counties_sf.rds"))

message("Loaded:")
message("  heat_clean: ",  nrow(heat_clean),  " sensor-days")
message("  wbgt_clean: ",  nrow(wbgt_clean),  " sensor-days")
message("  counties_sf: ", nrow(counties_sf), " counties")

# ---- 2. Build sensor->county lookup (one spatial join, fast) ----
# Just unique sensors, not full per-day data
unique_heat_sensors <- heat_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

heat_sensor_county <- st_join(unique_heat_sensors, counties_sf,
                              join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  select(Id, GEOID, NAME, STATE_NAME) %>%
  distinct(Id, .keep_all = TRUE)   # drop boundary duplicates

unique_wbgt_sensors <- wbgt_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

wbgt_sensor_county <- st_join(unique_wbgt_sensors, counties_sf,
                              join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  select(Id, GEOID, NAME, STATE_NAME) %>%
  distinct(Id, .keep_all = TRUE)

message("Sensor->county mappings:")
message("  heat sensors mapped: ", nrow(heat_sensor_county))
message("  WBGT sensors mapped: ", nrow(wbgt_sensor_county))

# ---- 3. County day max — July (Table 1) ----
heat_county_day_july <- heat_clean %>%
  inner_join(heat_sensor_county, by = "Id") %>%
  filter(month == 7) %>%
  group_by(GEOID, NAME, STATE_NAME, date) %>%
  summarise(county_daily_max_hi = max(heat_index_max, na.rm = TRUE),
            .groups = "drop")

heat_per_county_july_methodA <- heat_county_day_july %>%
  group_by(GEOID, NAME, STATE_NAME) %>%
  summarise(
    avg_july_max_hi = mean(county_daily_max_hi, na.rm = TRUE),
    max_july_hi     = max(county_daily_max_hi,  na.rm = TRUE),
    n_july_days     = n(),
    .groups = "drop"
  )

wbgt_county_day_july <- wbgt_clean %>%
  inner_join(wbgt_sensor_county, by = "Id") %>%
  filter(month == 7) %>%
  group_by(GEOID, NAME, STATE_NAME, date) %>%
  summarise(county_daily_max_wbgt = max(wbgt_max, na.rm = TRUE),
            .groups = "drop")

wbgt_per_county_july_methodA <- wbgt_county_day_july %>%
  group_by(GEOID, NAME, STATE_NAME) %>%
  summarise(
    avg_july_max_wbgt = mean(county_daily_max_wbgt, na.rm = TRUE),
    max_july_wbgt     = max(county_daily_max_wbgt,  na.rm = TRUE),
    n_july_days       = n(),
    .groups = "drop"
  )

# ---- 4. County day max — Monthly (April-October; reference only) ----
heat_county_day_all <- heat_clean %>%
  inner_join(heat_sensor_county, by = "Id") %>%
  group_by(GEOID, NAME, STATE_NAME, month, date) %>%
  summarise(county_daily_max_hi = max(heat_index_max, na.rm = TRUE),
            .groups = "drop")

heat_per_county_monthly_methodA <- heat_county_day_all %>%
  group_by(GEOID, NAME, STATE_NAME, month) %>%
  summarise(
    avg_month_max_hi = mean(county_daily_max_hi, na.rm = TRUE),
    days_ge_80       = sum(county_daily_max_hi >= 80,  na.rm = TRUE),
    days_ge_85       = sum(county_daily_max_hi >= 85,  na.rm = TRUE),
    days_ge_90       = sum(county_daily_max_hi >= 90,  na.rm = TRUE),
    days_ge_103      = sum(county_daily_max_hi >= 103, na.rm = TRUE),
    n_days           = n(),
    .groups = "drop"
  )

wbgt_county_day_all <- wbgt_clean %>%
  inner_join(wbgt_sensor_county, by = "Id") %>%
  group_by(GEOID, NAME, STATE_NAME, month, date) %>%
  summarise(county_daily_max_wbgt = max(wbgt_max, na.rm = TRUE),
            .groups = "drop")

wbgt_per_county_monthly_methodA <- wbgt_county_day_all %>%
  group_by(GEOID, NAME, STATE_NAME, month) %>%
  summarise(
    avg_month_max_wbgt = mean(county_daily_max_wbgt, na.rm = TRUE),
    days_ge_80         = sum(county_daily_max_wbgt >= 80, na.rm = TRUE),
    days_ge_85         = sum(county_daily_max_wbgt >= 85, na.rm = TRUE),
    days_ge_88         = sum(county_daily_max_wbgt >= 88, na.rm = TRUE),
    days_ge_90         = sum(county_daily_max_wbgt >= 90, na.rm = TRUE),
    n_days             = n(),
    .groups = "drop"
  )

# ---- 5. Save outputs with _methodA suffix ----
saveRDS(heat_per_county_july_methodA,
        here("outputs", "heat_per_county_july_methodA.rds"))
saveRDS(wbgt_per_county_july_methodA,
        here("outputs", "wbgt_per_county_july_methodA.rds"))
saveRDS(heat_per_county_monthly_methodA,
        here("outputs", "heat_per_county_monthly_methodA.rds"))
saveRDS(wbgt_per_county_monthly_methodA,
        here("outputs", "wbgt_per_county_monthly_methodA.rds"))

message("Saved 4 county day max (methodA) county-level outputs to outputs/")

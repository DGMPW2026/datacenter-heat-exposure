# ============================================================
# 03_spatial_join.R
# Purpose: Spatially join Perry Weather sensors to US county
#          polygons and aggregate per-sensor metrics to county
#          level using the COUNTY SENSOR MEAN (average across
#          in-county sensors). Saves county-level outputs used by
#          the maps (Figures 1-2) and Table 1.
# Sensors are assigned to counties with st_intersects (no sensor falls on a
#   county boundary, so st_within gives the same result).
# ============================================================

# ---- 1. Load packages ----
library(tidyverse)
library(sf)
library(tigris)
library(here)

options(tigris_use_cache = TRUE)

# ---- 2. Load cleaned per-sensor data from Part 2 ----
heat_july    <- readRDS(here("outputs", "heat_per_sensor_july.rds"))
heat_monthly <- readRDS(here("outputs", "heat_per_sensor_monthly.rds"))
wbgt_july    <- readRDS(here("outputs", "wbgt_per_sensor_july.rds"))
wbgt_monthly <- readRDS(here("outputs", "wbgt_per_sensor_monthly.rds"))

message("Loaded per-sensor data:")
message("  heat July: ",    nrow(heat_july),    " sensors")
message("  heat monthly: ", nrow(heat_monthly), " sensor-months")
message("  WBGT July: ",    nrow(wbgt_july),    " sensors")
message("  WBGT monthly: ", nrow(wbgt_monthly), " sensor-months")

# ---- 3. Download US county polygons (cached after first run) ----
message("Downloading US county polygons (first run takes ~2 min, cached after)...")

counties_sf <- tigris::counties(
  cb = TRUE,            # cb = generalized boundaries (smaller file)
  resolution = "5m",    # 5-meter resolution; fine enough for our purpose
  year = 2020,          # 2020 Census vintage
  progress_bar = FALSE
) %>%
  st_transform(4326) %>%   # ensure WGS84 to match sensor lat/lon
  select(GEOID, NAME, STATE_NAME = STATE_NAME, geometry) %>%
  filter(!STATE_NAME %in% c("Alaska", "Hawaii", "Puerto Rico",
                            "American Samoa", "Guam",
                            "Commonwealth of the Northern Mariana Islands",
                            "United States Virgin Islands"))

message("Counties loaded: ", nrow(counties_sf), " counties (contiguous US)")

# ---- 4. Convert sensor July aggregates to sf points ----
heat_july_sf <- st_as_sf(
  heat_july,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE   # keeps the original lat/lon columns
)

wbgt_july_sf <- st_as_sf(
  wbgt_july,
  coords = c("Longitude", "Latitude"),
  crs = 4326,
  remove = FALSE
)

# ---- 5. Spatial join: sensors -> counties ----
heat_july_with_county <- st_join(
  heat_july_sf,
  counties_sf,
  join = st_intersects,
  left = FALSE
) %>%
  distinct(Id, .keep_all = TRUE)   # drop boundary duplicates

wbgt_july_with_county <- st_join(
  wbgt_july_sf,
  counties_sf,
  join = st_intersects,
  left = FALSE
) %>%
  distinct(Id, .keep_all = TRUE)

message("After spatial join:")
message("  heat sensors matched to a US county: ", nrow(heat_july_with_county))
message("  WBGT sensors matched to a US county: ", nrow(wbgt_july_with_county))

# ---- 6. Aggregate to county level (July) ----
heat_per_county_july <- heat_july_with_county %>%
  st_drop_geometry() %>%
  group_by(GEOID, NAME, STATE_NAME) %>%
  summarise(
    avg_july_max_hi = mean(july_avg_daily_max_hi, na.rm = TRUE),
    max_july_hi     = max(july_max_hi,            na.rm = TRUE),
    n_sensors       = n(),
    .groups = "drop"
  )

wbgt_per_county_july <- wbgt_july_with_county %>%
  st_drop_geometry() %>%
  group_by(GEOID, NAME, STATE_NAME) %>%
  summarise(
    avg_july_max_wbgt = mean(july_avg_daily_max_wbgt, na.rm = TRUE),
    max_july_wbgt     = max(july_max_wbgt,            na.rm = TRUE),
    n_sensors         = n(),
    .groups = "drop"
  )

# ---- 7. Aggregate monthly to county level (county sensor mean; reference only) ----
heat_monthly_sf <- st_as_sf(heat_monthly, coords = c("Longitude", "Latitude"),
                            crs = 4326, remove = FALSE)
heat_month_with_county <- st_join(heat_monthly_sf, counties_sf,
                                  join = st_intersects, left = FALSE) %>%
  distinct(Id, month, .keep_all = TRUE)   # one row per sensor per month
heat_per_county_monthly <- heat_month_with_county %>%
  st_drop_geometry() %>%
  group_by(GEOID, NAME, STATE_NAME, month) %>%
  summarise(
    avg_month_max_hi   = mean(avg_daily_max_hi, na.rm = TRUE),
    days_ge_80_per_sensor   = mean(days_ge_80,  na.rm = TRUE),
    days_ge_85_per_sensor   = mean(days_ge_85,  na.rm = TRUE),
    days_ge_90_per_sensor   = mean(days_ge_90,  na.rm = TRUE),
    days_ge_103_per_sensor  = mean(days_ge_103, na.rm = TRUE),
    n_sensors = n(),
    .groups = "drop"
  )

wbgt_monthly_sf <- st_as_sf(wbgt_monthly, coords = c("Longitude", "Latitude"),
                            crs = 4326, remove = FALSE)
wbgt_month_with_county <- st_join(wbgt_monthly_sf, counties_sf,
                                  join = st_intersects, left = FALSE) %>%
  distinct(Id, month, .keep_all = TRUE)
wbgt_per_county_monthly <- wbgt_month_with_county %>%
  st_drop_geometry() %>%
  group_by(GEOID, NAME, STATE_NAME, month) %>%
  summarise(
    avg_month_max_wbgt = mean(avg_daily_max_wbgt, na.rm = TRUE),
    days_ge_80_per_sensor = mean(days_ge_80, na.rm = TRUE),
    days_ge_85_per_sensor = mean(days_ge_85, na.rm = TRUE),
    days_ge_88_per_sensor = mean(days_ge_88, na.rm = TRUE),
    days_ge_90_per_sensor = mean(days_ge_90, na.rm = TRUE),
    n_sensors = n(),
    .groups = "drop"
  )

message("County-level aggregates:")
message("  heat counties (July): ", nrow(heat_per_county_july))
message("  WBGT counties (July): ", nrow(wbgt_per_county_july))
message("  heat county-months: ",   nrow(heat_per_county_monthly))
message("  WBGT county-months: ",   nrow(wbgt_per_county_monthly))

# ---- 8. Save county-level outputs ----
saveRDS(counties_sf,             here("outputs", "counties_sf.rds"))
saveRDS(heat_per_county_july,    here("outputs", "heat_per_county_july.rds"))
saveRDS(wbgt_per_county_july,    here("outputs", "wbgt_per_county_july.rds"))
saveRDS(heat_per_county_monthly, here("outputs", "heat_per_county_monthly.rds"))
saveRDS(wbgt_per_county_monthly, here("outputs", "wbgt_per_county_monthly.rds"))

message("Saved 5 county-level outputs to outputs/")
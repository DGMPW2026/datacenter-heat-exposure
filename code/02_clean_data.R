# ============================================================
# 02_clean_data.R
# Purpose: Load the Perry Weather daily heat-index and WBGT file,
#          attach sensor locations, convert to deg F, remove
#          implausible outliers, filter to April-October, and
#          aggregate to per-sensor monthly and July summaries.
#          Saves outputs as .rds files for downstream scripts.
#
# Input: Perry Weather export with the DAILY MAXIMUM 1-HOUR ROLLING MEAN
#   of WBGT and heat index per sensor, computed from 5-minute observations. ACGIH Action Limits and
#   NIOSH RALs are 1-hour time-weighted averages, so the 1-hour value is
#   the primary exposure metric. The daily maximum 5-minute value is
#   kept (wbgt_max_5min, heat_index_max_5min) for a sensitivity analysis
#   in script 04.
#   - Source values are in deg C and on UTC calendar days.
#   - Locations come from PivotLatLng.csv (one location per device).
# ============================================================

# ---- 1. Load packages ----
library(tidyverse)
library(lubridate)
library(here)

# ---- 2. Inputs and thresholds (single source of truth) ----
DATA_ZIP      <- here("data", "withOctober.csv.zip")
DATA_IN_ZIP   <- "withOctober.csv"
LOCATION_FILE <- here("data", "PivotLatLng.csv")

HI_MAX_PLAUSIBLE   <- 150   # heat index ceiling (deg F)
WBGT_MAX_PLAUSIBLE <- 100   # WBGT ceiling (deg F; world record ~95F)

c_to_f <- function(x) x * 9 / 5 + 32

# ---- 3. Load daily values and sensor locations ----
daily_raw <- read_csv(
  unz(DATA_ZIP, DATA_IN_ZIP),
  na = c("", "NA", "NULL"),
  col_types = cols(
    Id                = col_character(),
    ObservedAt        = col_datetime(format = ""),
    MaxWBGT_1h        = col_double(),
    HeatIndex_1h      = col_double(),
    raw_max_wbgt      = col_double(),
    raw_max_heatindex = col_double()
  )
)

locations <- read_csv(LOCATION_FILE, show_col_types = FALSE) %>%
  transmute(Id = tolower(Id), Latitude, Longitude)

daily <- daily_raw %>%
  mutate(Id = tolower(Id)) %>%
  inner_join(locations, by = "Id") %>%
  mutate(date  = as.Date(ObservedAt),
         month = month(date))

message("Daily file: ", nrow(daily_raw), " sensor-days, ",
        n_distinct(daily_raw$Id), " devices; ",
        n_distinct(daily$Id), " devices matched to a location.")

# ---- 4. Clean HEAT INDEX (primary = 1-hour; 5-min kept for sensitivity) ----
heat_clean <- daily %>%
  transmute(Latitude, Longitude, Id, ObservedAt, date, month,
            heat_index_max      = c_to_f(HeatIndex_1h),
            heat_index_max_5min = c_to_f(raw_max_heatindex)) %>%
  filter(
    !is.na(Latitude),
    !is.na(Longitude),
    !is.na(heat_index_max),
    heat_index_max >= 0,
    heat_index_max <= HI_MAX_PLAUSIBLE,
    month >= 4 & month <= 10
  ) %>%
  mutate(heat_index_max_5min = if_else(
    heat_index_max_5min >= 0 & heat_index_max_5min <= HI_MAX_PLAUSIBLE,
    heat_index_max_5min, NA_real_))

message("Heat index: ", nrow(heat_clean), " cleaned sensor-days (Apr-Oct).")

# ---- 5. Clean WBGT (primary = 1-hour; 5-min kept for sensitivity) ----
wbgt_clean <- daily %>%
  transmute(Latitude, Longitude, Id, ObservedAt, date, month,
            wbgt_max      = c_to_f(MaxWBGT_1h),
            wbgt_max_5min = c_to_f(raw_max_wbgt)) %>%
  filter(
    !is.na(Latitude),
    !is.na(Longitude),
    !is.na(wbgt_max),
    wbgt_max >= 0,
    wbgt_max <= WBGT_MAX_PLAUSIBLE,
    month >= 4 & month <= 10
  ) %>%
  mutate(wbgt_max_5min = if_else(
    wbgt_max_5min >= 0 & wbgt_max_5min <= WBGT_MAX_PLAUSIBLE,
    wbgt_max_5min, NA_real_))

message("WBGT: ", nrow(wbgt_clean), " cleaned sensor-days (Apr-Oct).")

# ---- 6. Per-sensor per-month aggregates ----
heat_per_sensor_monthly <- heat_clean %>%
  group_by(Id, Latitude, Longitude, month) %>%
  summarise(
    avg_daily_max_hi = mean(heat_index_max, na.rm = TRUE),
    days_ge_80  = sum(heat_index_max >= 80,  na.rm = TRUE),
    days_ge_85  = sum(heat_index_max >= 85,  na.rm = TRUE),
    days_ge_90  = sum(heat_index_max >= 90,  na.rm = TRUE),
    days_ge_103 = sum(heat_index_max >= 103, na.rm = TRUE),
    n_days      = n(),
    .groups = "drop"
  )

wbgt_per_sensor_monthly <- wbgt_clean %>%
  group_by(Id, Latitude, Longitude, month) %>%
  summarise(
    avg_daily_max_wbgt = mean(wbgt_max, na.rm = TRUE),
    days_ge_80 = sum(wbgt_max >= 80, na.rm = TRUE),  # internal summaries for script 03
    days_ge_85 = sum(wbgt_max >= 85, na.rm = TRUE),  # (figures and burden use wbgt_clean
    days_ge_88 = sum(wbgt_max >= 88, na.rm = TRUE),  #  directly in scripts 04 and 05)
    days_ge_90 = sum(wbgt_max >= 90, na.rm = TRUE),
    n_days     = n(),
    .groups = "drop"
  )

# ---- 7. Per-sensor July aggregates (maps + Table 1) ----
heat_per_sensor_july <- heat_clean %>%
  filter(month == 7) %>%
  group_by(Id, Latitude, Longitude) %>%
  summarise(
    july_avg_daily_max_hi = mean(heat_index_max, na.rm = TRUE),
    july_max_hi           = max(heat_index_max,  na.rm = TRUE),
    n_july_days = n(),
    .groups = "drop"
  )

wbgt_per_sensor_july <- wbgt_clean %>%
  filter(month == 7) %>%
  group_by(Id, Latitude, Longitude) %>%
  summarise(
    july_avg_daily_max_wbgt = mean(wbgt_max, na.rm = TRUE),
    july_max_wbgt           = max(wbgt_max,  na.rm = TRUE),
    n_july_days = n(),
    .groups = "drop"
  )

# ---- 8. Save outputs ----
saveRDS(heat_clean,              here("outputs", "heat_clean.rds"))
saveRDS(wbgt_clean,              here("outputs", "wbgt_clean.rds"))
saveRDS(heat_per_sensor_monthly, here("outputs", "heat_per_sensor_monthly.rds"))
saveRDS(heat_per_sensor_july,    here("outputs", "heat_per_sensor_july.rds"))
saveRDS(wbgt_per_sensor_monthly, here("outputs", "wbgt_per_sensor_monthly.rds"))
saveRDS(wbgt_per_sensor_july,    here("outputs", "wbgt_per_sensor_july.rds"))

message("Saved 6 files to outputs/ (heat_clean, wbgt_clean, monthly and July summaries).")
message("Heat sensors with July data: ", nrow(heat_per_sensor_july))
message("WBGT sensors with July data: ", nrow(wbgt_per_sensor_july))

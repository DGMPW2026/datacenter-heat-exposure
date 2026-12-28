# ============================================================
# 04_data_centers_and_burden.R
# Purpose: Count days at or above threshold per county (county sensor
#          mean, month-by-month rule), join the Cleanview data-center
#          pipeline, estimate the construction workforce and the
#          worker-exposure burden, and compare the sensor-based exposure
#          rate with Shkembi et al.'s county construction rates.
#
# Thresholds:
#   HI ≥ 80°F   = OSHA proposed heat rule (2024 NPRM) initial heat trigger
#   WBGT ≥ 77°F = unacclimatized moderate-work limit (NIOSH RAL at 300 W =
#                 ACGIH Action Limit, 75-100% work); same ACGIH criterion
#                 used by Shkembi et al. for unacclimatized workers
#
# Burden (worker-days) = average concurrent workers x days at or above
#   threshold x 250/365 (calendar to working days; assumes hot days fall
#   evenly across the week) x 2 build years.
#   Workers = planned MW x 0.7 peak workers/MW x 0.6 average-to-peak ratio
#   (Ryu & Hiatt, Hamm Institute for American Energy, Nov 2025).
#
# Shkembi et al.'s county Construction and Extraction (SOC 47) rates are used
#   as a benchmark only (section 9d; decomposed in script 10).
# Exposure metric: daily maximum 1-hour rolling mean (script 02); section 9b
#   repeats the burden with the daily maximum 5-minute value as a sensitivity check.
# Counties are ranked by sensor-observed WBGT-based burden
#   (observed_burden_2025_WBGT).
# Sensors are assigned to counties with st_intersects (no sensor falls on a
#   county boundary, so st_within gives the same result).
# ============================================================

library(tidyverse)
library(sf)
library(here)

# ---- 1. Constants ----
PEAK_WORKERS_PER_MW <- 0.7   # Hamm Institute 2025: lowest (hyperscale) peak on-site workers per MW
PEAK_TO_AVG_FACTOR  <- 0.6   # Hamm Institute 2025: average-to-peak workforce ratio (alpha)
BUILD_DAYS          <- 730   # 2-year build (Hamm: 18-24 months for hyperscale)
NATIONAL_CONS_RATE  <- 9.77  # Shkembi et al. national construction-and-extraction rate (check only)
HI_TRIGGER          <- 80    # OSHA proposed-rule initial heat trigger (°F)
WBGT_TRIGGER        <- 77    # unacclimatized moderate-work limit (°F)
BUILD_YEARS         <- BUILD_DAYS / 365  # ~2 warm seasons across the build
# Both burdens are put on the same working-day basis. Shkembi et al. rates are exposures per 100 workers per
# WORKING day (verified: rate = exp_n / (tot_emp * 250) * 100), so:
WORK_DAYS_PER_YEAR  <- 250               # 5-day weeks, matching Shkembi's denominator
WORKDAY_FRACTION    <- WORK_DAYS_PER_YEAR / 365  # share of calendar days worked

message("Constants set. HI threshold = ", HI_TRIGGER, "°F; WBGT threshold = ",
        WBGT_TRIGGER, "°F.")

# ---- 2. Load supporting data ----
counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
heat_clean   <- readRDS(here("outputs", "heat_clean.rds"))
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))

heat_daymax <- readRDS(here("outputs", "heat_per_county_july_daymax.rds"))
heat_sensormean <- readRDS(here("outputs", "heat_per_county_july.rds"))
wbgt_daymax <- readRDS(here("outputs", "wbgt_per_county_july_daymax.rds"))
wbgt_sensormean <- readRDS(here("outputs", "wbgt_per_county_july.rds"))

message("Loaded county and per-sensor data.")

# ---- 3. Sensor-to-county lookup (fresh spatial join) ----
unique_heat_sensors <- heat_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

heat_sensor_county <- st_join(unique_heat_sensors, counties_sf,
                              join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  select(Id, GEOID, NAME, STATE_NAME) %>%
  distinct(Id, .keep_all = TRUE)

unique_wbgt_sensors <- wbgt_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

wbgt_sensor_county <- st_join(unique_wbgt_sensors, counties_sf,
                              join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  select(Id, GEOID, NAME, STATE_NAME) %>%
  distinct(Id, .keep_all = TRUE)

message("Sensor-to-county lookups built: ",
        nrow(heat_sensor_county), " heat sensors / ",
        nrow(wbgt_sensor_county), " WBGT sensors.")

# ---- 4. Days above thresholds, month-by-month (April–October) ----
# Missing data must not count as "below threshold". Sensors installed mid-season are kept, but each sensor
# only contributes to the months it was reporting:
#   (a) a sensor-month counts if it has >= MIN_DAYS_PER_SENSOR_MONTH valid days;
#   (b) per sensor-month: share of valid days at/above threshold;
#   (c) per county-month: mean share across the sensors reporting that month;
#   (d) season total = sum over months of (county-month share x days in month);
#   (e) counties without a reporting sensor in EVERY month Apr–Oct are dropped
#       from the analytic sample (see section 7).
MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
N_SEASON_MONTHS <- length(DAYS_IN_MONTH)

season_days_above <- function(clean_df, value_col, threshold, sensor_county) {
  sensor_month <- clean_df %>%
    inner_join(sensor_county, by = "Id") %>%
    group_by(Id, GEOID, NAME, STATE_NAME, month) %>%
    summarise(
      n_days  = n(),
      days_ge = sum({{ value_col }} >= threshold, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    filter(n_days >= MIN_DAYS_PER_SENSOR_MONTH) %>%
    mutate(share_ge = days_ge / n_days)

  sensor_month %>%
    group_by(GEOID, NAME, STATE_NAME, month) %>%
    summarise(share_ge = mean(share_ge), .groups = "drop") %>%
    mutate(month_days = DAYS_IN_MONTH[as.character(month)]) %>%
    group_by(GEOID, NAME, STATE_NAME) %>%
    summarise(
      season_days    = sum(share_ge * month_days),
      months_covered = n_distinct(month),
      .groups = "drop"
    ) %>%
    left_join(
      sensor_month %>% group_by(GEOID) %>%
        summarise(n_sensors = n_distinct(Id), .groups = "drop"),
      by = "GEOID"
    )
}

hi_days_above_trigger <- season_days_above(heat_clean, heat_index_max,
                                           HI_TRIGGER, heat_sensor_county) %>%
  rename(days_ge_80_hi = season_days,
         hi_months_covered = months_covered,
         n_sensors_hi = n_sensors)

wbgt_days_above_trigger <- season_days_above(wbgt_clean, wbgt_max,
                                             WBGT_TRIGGER, wbgt_sensor_county) %>%
  rename(days_ge_77_wbgt = season_days,
         wbgt_months_covered = months_covered,
         n_sensors_wbgt = n_sensors)

# Save all-county day counts for the maps (script 05)
saveRDS(
  full_join(hi_days_above_trigger, wbgt_days_above_trigger,
            by = c("GEOID", "NAME", "STATE_NAME")),
  here("outputs", "county_days_above_threshold.rds")
)

message("Days above thresholds computed month-by-month (>= ",
        MIN_DAYS_PER_SENSOR_MONTH, " valid days per sensor-month).")

# ---- 5. Shkembi et al. county construction rates (benchmark only) ----
# County-level Construction & Extraction (SOC 47-0000) rates provided
# by A. Shkembi (personal communication), 2010-2019, ACGIH unacclimatized
# screening criteria. Pooled 10-year rate = sum of exposed worker-days /
# (sum of employment x 250 working days) x 100, i.e. exposures per 100 workers
# per working day (reproduces the published national 9.77). Missing n_exp
# (5,109 county-years, mostly cool counties) treated as 0 exposures; this is
# what reproduces 9.77 nationally (to confirm with A. Shkembi). Used as a
# county-level benchmark only (no projected burden).
shkembi_soc47 <- read_csv(here("data", "shkembi_soc47_county_year.csv"),
                          col_types = cols(GEOID = col_character()), show_col_types = FALSE,
                          name_repair = "unique_quiet")
shkembi_soc47_county <- shkembi_soc47 %>%
  group_by(GEOID) %>%
  summarise(soc47_rate_10yr    = sum(n_exp, na.rm = TRUE)    / (sum(employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100,
            soc47_rate_10yr_ll = sum(ll_n_exp, na.rm = TRUE) / (sum(employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100,
            soc47_rate_10yr_ul = sum(ul_n_exp, na.rm = TRUE) / (sum(employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100,
            .groups = "drop")
message("Shkembi SOC 47 national check: ",
        round(sum(shkembi_soc47$n_exp, na.rm = TRUE) / (sum(shkembi_soc47$employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100, 2),
        " per 100 workers per day (published 9.77).")

# ---- 6. Data centers, FIPS-matched ----
data_centers <- read_csv(here("data", "data_centers_by_county.csv"))

state_lookup <- tibble(
  state = c(state.abb, "DC"),
  STATE_NAME = c(state.name, "District of Columbia")
)

# County matching with name corrections (see 00_county_name_fixes.R)
source(here("scripts", "00_county_name_fixes.R"))
data_centers_geo <- match_dc_to_counties(data_centers, counties_sf)

n_matched   <- sum(!is.na(data_centers_geo$GEOID))
n_unmatched <- sum(is.na(data_centers_geo$GEOID))

message("Data centers FIPS-matched: ", n_matched, " of ", nrow(data_centers_geo),
        " (", n_unmatched, " unmatched)")

# Aggregate to one row per county
data_centers_by_county <- data_centers_geo %>%
  filter(!is.na(GEOID)) %>%
  group_by(GEOID) %>%
  summarise(
    planned_capacity_mw    = sum(planned_capacity_mw,    na.rm = TRUE),
    operating_capacity_mw  = sum(operating_capacity_mw,  na.rm = TRUE),
    planned_count          = sum(planned_count,          na.rm = TRUE),
    operating_count        = sum(operating_count,        na.rm = TRUE),
    .groups = "drop"
  )

# ---- 7. Build the master county-level burden table ----
# daymax = county day max; sensormean = county sensor mean (July means, Table 1)
master_table <- heat_daymax %>%
  select(GEOID, NAME, STATE_NAME,
         hi_daymax_avg = avg_july_max_hi,
         hi_daymax_max = max_july_hi) %>%
  left_join(
    heat_sensormean %>% select(GEOID, hi_sensormean_avg = avg_july_max_hi),
    by = "GEOID"
  ) %>%
  left_join(
    wbgt_daymax %>% select(GEOID,
                            wbgt_daymax_avg = avg_july_max_wbgt,
                            wbgt_daymax_max = max_july_wbgt),
    by = "GEOID"
  ) %>%
  left_join(
    wbgt_sensormean %>% select(GEOID, wbgt_sensormean_avg = avg_july_max_wbgt),
    by = "GEOID"
  ) %>%
  inner_join(data_centers_by_county, by = "GEOID") %>%
  filter(planned_capacity_mw > 0) %>%
  left_join(
    hi_days_above_trigger %>% select(GEOID, days_ge_80_hi, hi_months_covered, n_sensors_hi),
    by = "GEOID"
  ) %>%
  left_join(
    wbgt_days_above_trigger %>% select(GEOID, days_ge_77_wbgt, wbgt_months_covered, n_sensors_wbgt),
    by = "GEOID"
  ) %>%
  left_join(shkembi_soc47_county, by = "GEOID")

# Keep only counties with a reporting sensor in every month Apr–Oct
# for BOTH heat index and WBGT.
n_before_completeness <- nrow(master_table)
excluded_incomplete <- master_table %>%
  filter(is.na(hi_months_covered) | hi_months_covered < N_SEASON_MONTHS |
         is.na(wbgt_months_covered) | wbgt_months_covered < N_SEASON_MONTHS) %>%
  select(GEOID, NAME, STATE_NAME, planned_capacity_mw,
         hi_months_covered, wbgt_months_covered)
master_table <- master_table %>%
  filter(hi_months_covered == N_SEASON_MONTHS,
         wbgt_months_covered == N_SEASON_MONTHS)
message("Completeness filter: ", n_before_completeness, " -> ", nrow(master_table),
        " counties (", nrow(excluded_incomplete), " dropped for a month with no sensor data)")
write_csv(excluded_incomplete,
          here("outputs", "tables", "excluded_counties_incomplete_months.csv"))

# ---- 8. Workforce and burden columns ----
master_table <- master_table %>%
  mutate(
    # Workforce
    peak_workers            = planned_capacity_mw * PEAK_WORKERS_PER_MW,
    avg_concurrent_workers  = peak_workers * PEAK_TO_AVG_FACTOR,
    total_worker_days_build = avg_concurrent_workers * WORK_DAYS_PER_YEAR * BUILD_YEARS,  # 500 working days (was 730 calendar days)
    
    # Observed burdens (2025 sensor data)
    # calendar days at/above threshold x share of days worked (5-day weeks)
    observed_burden_2025_HI   = avg_concurrent_workers * days_ge_80_hi   * WORKDAY_FRACTION * BUILD_YEARS,
    observed_burden_2025_WBGT = avg_concurrent_workers * days_ge_77_wbgt * WORKDAY_FRACTION * BUILD_YEARS,
    
    # Sensor-based exposure rate in Shkembi units: share of days at or
    # above threshold x 100 = hazardous days per 100 workers per day, assuming
    # every worker is exposed on every day at or above threshold.
    sensor_rate_wbgt = days_ge_77_wbgt / 365 * 100,
    sensor_rate_hi   = days_ge_80_hi   / 365 * 100,

    # Burden per planned MW
    worker_days_per_mw_HI   = observed_burden_2025_HI   / planned_capacity_mw,
    worker_days_per_mw_WBGT = observed_burden_2025_WBGT / planned_capacity_mw
  ) %>%
  arrange(desc(observed_burden_2025_WBGT))

message("\nFinal master table: ", nrow(master_table),
        " counties with both heat sensor data AND planned MW > 0")

# ---- 9. Save outputs ----
saveRDS(master_table, here("outputs", "master_table.rds"))
write_csv(master_table, here("outputs", "tables", "master_county_burden.csv"))

# All 120 analyzed counties, ranked (the publication tables in script 06 show the top 25)
table1 <- master_table %>%
  select(
    County                       = NAME,
    State                        = STATE_NAME,
    HI_CountyDayMax_avg_July     = hi_daymax_avg,
    HI_CountySensorMean_avg_July = hi_sensormean_avg,
    WBGT_CountyDayMax_avg_July   = wbgt_daymax_avg,
    WBGT_CountySensorMean_avg_July = wbgt_sensormean_avg,
    Planned_MW                   = planned_capacity_mw,
    Operating_MW                 = operating_capacity_mw,
    Days_HI_ge_80                = days_ge_80_hi,
    Days_WBGT_ge_77              = days_ge_77_wbgt,
    Avg_Concurrent_Workers       = avg_concurrent_workers,
    Burden_HI_worker_days        = observed_burden_2025_HI,
    Burden_WBGT_worker_days      = observed_burden_2025_WBGT,
    Sensor_Rate_WBGT             = sensor_rate_wbgt,
    Shkembi_SOC47_Rate_2010_2019 = soc47_rate_10yr
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))

write_csv(table1, here("outputs", "tables", "table1_top_counties_ranked.csv"))

message("Saved:")
message("  outputs/master_table.rds")
message("  outputs/tables/master_county_burden.csv")
message("  outputs/tables/table1_top_counties_ranked.csv")

# ---- 9b. Sensitivity analysis: daily maximum 5-minute values ----
# The primary analysis uses the
# daily maximum 1-hour rolling mean (matching the 1-hour averaging of the
# ACGIH Action Limit / NIOSH RAL). Here the same burden is recomputed with
# the daily maximum 5-minute value to show how much the averaging choice matters.
hi_days_5min <- season_days_above(heat_clean, heat_index_max_5min,
                                  HI_TRIGGER, heat_sensor_county) %>%
  select(GEOID, days_ge_80_hi_5min = season_days)
wbgt_days_5min <- season_days_above(wbgt_clean, wbgt_max_5min,
                                    WBGT_TRIGGER, wbgt_sensor_county) %>%
  select(GEOID, days_ge_77_wbgt_5min = season_days)

sensitivity_5min <- master_table %>%
  left_join(hi_days_5min,   by = "GEOID") %>%
  left_join(wbgt_days_5min, by = "GEOID") %>%
  mutate(
    observed_burden_HI_5min   = avg_concurrent_workers * days_ge_80_hi_5min   * WORKDAY_FRACTION * BUILD_YEARS,
    observed_burden_WBGT_5min = avg_concurrent_workers * days_ge_77_wbgt_5min * WORKDAY_FRACTION * BUILD_YEARS,
    rank_WBGT_1h   = min_rank(desc(observed_burden_2025_WBGT)),
    rank_WBGT_5min = min_rank(desc(observed_burden_WBGT_5min))
  ) %>%
  arrange(rank_WBGT_1h) %>%
  transmute(GEOID, NAME, STATE_NAME,
            days_ge_77_wbgt_1h = round(days_ge_77_wbgt, 1),
            days_ge_77_wbgt_5min = round(days_ge_77_wbgt_5min, 1),
            days_ge_80_hi_1h = round(days_ge_80_hi, 1),
            days_ge_80_hi_5min = round(days_ge_80_hi_5min, 1),
            observed_burden_WBGT_1h = round(observed_burden_2025_WBGT),
            observed_burden_WBGT_5min = round(observed_burden_WBGT_5min),
            rank_WBGT_1h, rank_WBGT_5min)

write_csv(sensitivity_5min, here("outputs", "tables", "sensitivity_5min_vs_1h.csv"))
message("Sensitivity (5-min vs 1-hour) saved: outputs/tables/sensitivity_5min_vs_1h.csv")

# ---- 9c. Heat exposure by build size ----
# A comparison with counties without planned capacity would cover only counties
# where Perry Weather has sensors, so it could not say whether data centers are
# sited in hotter U.S. counties. Instead we describe, within the 120 analyzed counties, whether heat exposure varies with
# build size (quartiles of planned MW) and why burden tracks capacity.
cap_breaks <- unique(quantile(master_table$planned_capacity_mw, probs = seq(0, 1, 0.25)))

heat_by_capacity <- master_table %>%
  mutate(capacity_quartile = cut(planned_capacity_mw, breaks = cap_breaks,
                                 include.lowest = TRUE, dig.lab = 6)) %>%
  group_by(capacity_quartile) %>%
  summarise(counties               = n(),
            min_planned_mw         = min(planned_capacity_mw),
            max_planned_mw         = max(planned_capacity_mw),
            median_wbgt_days_ge77  = median(days_ge_77_wbgt),
            median_hi_days_ge80    = median(days_ge_80_hi),
            median_july_wbgt_B     = median(wbgt_sensormean_avg),
            .groups = "drop")

sp <- function(x, y, label) {
  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  tibble(test = label, estimate = unname(ct$estimate), p_value = ct$p.value)
}
capacity_correlations <- bind_rows(
  tibble(test = "Counties analyzed", estimate = nrow(master_table), p_value = NA_real_),
  sp(master_table$days_ge_77_wbgt, master_table$planned_capacity_mw, "Spearman rho: WBGT days >= 77F vs planned MW"),
  sp(master_table$days_ge_80_hi,   master_table$planned_capacity_mw, "Spearman rho: HI days >= 80F vs planned MW"),
  sp(master_table$wbgt_sensormean_avg, master_table$planned_capacity_mw, "Spearman rho: July mean daily-max WBGT (county sensor mean) vs planned MW"),
  sp(master_table$observed_burden_2025_WBGT, master_table$planned_capacity_mw, "Spearman rho: WBGT burden vs planned MW"),
  sp(master_table$observed_burden_2025_WBGT, master_table$days_ge_77_wbgt, "Spearman rho: WBGT burden vs WBGT days >= 77F"),
  tibble(test = "Median WBGT days >= 77F (all analyzed counties)", estimate = median(master_table$days_ge_77_wbgt), p_value = NA_real_),
  tibble(test = "Share of counties with >= 100 WBGT days", estimate = mean(master_table$days_ge_77_wbgt >= 100), p_value = NA_real_)
)

write_csv(heat_by_capacity,      here("outputs", "tables", "heat_by_capacity_quartile.csv"))
write_csv(capacity_correlations, here("outputs", "tables", "capacity_correlations.csv"))
message("\n== HEAT EXPOSURE BY BUILD SIZE (capacity quartiles, analyzed counties) ==")
print(heat_by_capacity, width = Inf)
print(capacity_correlations, n = Inf, width = Inf)

# ---- 9d. County benchmark against Shkembi SOC 47 rates ----
cmp <- master_table %>%
  select(GEOID, NAME, STATE_NAME, days_ge_77_wbgt, sensor_rate_wbgt,
         soc47_rate_10yr, soc47_rate_10yr_ll, soc47_rate_10yr_ul) %>%
  mutate(ratio_sensor_to_soc47 = if_else(soc47_rate_10yr > 0, sensor_rate_wbgt / soc47_rate_10yr, NA_real_))
write_csv(cmp, here("outputs", "tables", "shkembi_soc47_county_comparison.csv"))
ct <- suppressWarnings(cor.test(cmp$sensor_rate_wbgt, cmp$soc47_rate_10yr, method = "spearman", exact = FALSE))
soc47_summary <- tibble(
  measure = c("Counties compared", "Spearman rho: sensor WBGT rate vs SOC 47 rate", "Spearman p-value",
              "Median sensor WBGT rate (per 100 workers/day)", "Median SOC 47 rate (per 100 workers/day)",
              "Median ratio sensor/SOC 47 (SOC 47 > 0)", "Ratio 25th percentile", "Ratio 75th percentile",
              "Counties with sensor rate above SOC 47 upper bound", "Counties with SOC 47 rate = 0"),
  value = c(nrow(cmp), unname(ct$estimate), ct$p.value,
            median(cmp$sensor_rate_wbgt), median(cmp$soc47_rate_10yr),
            median(cmp$ratio_sensor_to_soc47, na.rm = TRUE),
            quantile(cmp$ratio_sensor_to_soc47, 0.25, na.rm = TRUE),
            quantile(cmp$ratio_sensor_to_soc47, 0.75, na.rm = TRUE),
            sum(cmp$sensor_rate_wbgt > cmp$soc47_rate_10yr_ul),
            sum(cmp$soc47_rate_10yr == 0)))
write_csv(soc47_summary, here("outputs", "tables", "shkembi_soc47_comparison_summary.csv"))
message("\n== SENSOR vs SHKEMBI SOC 47 COUNTY RATES ==")
print(soc47_summary, n = Inf, width = Inf)

# ---- 10. Sanity-check printouts ----
message("\n== TOP 10 BY OBSERVED WBGT-BASED BURDEN ==")
master_table %>%
  head(10) %>%
  select(NAME, STATE_NAME,
         hi_daymax_avg, wbgt_daymax_avg,
         planned_capacity_mw,
         days_ge_80_hi, days_ge_77_wbgt,
         observed_burden_2025_HI,
         observed_burden_2025_WBGT) %>%
  print()

message("\n== PRINCE WILLIAM, VA — full breakdown ==")
master_table %>%
  filter(STATE_NAME == "Virginia", NAME == "Prince William") %>%
  select(NAME,
         planned_capacity_mw,
         avg_concurrent_workers,
         days_ge_80_hi, days_ge_77_wbgt,
         observed_burden_2025_HI,
         observed_burden_2025_WBGT,
         sensor_rate_wbgt, soc47_rate_10yr) %>%
  print()

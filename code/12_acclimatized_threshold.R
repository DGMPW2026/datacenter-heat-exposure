# ============================================================
# 12_acclimatized_threshold.R
# Purpose: Acclimatized WBGT limit as a co-primary outcome.
#          77 deg F (25 C) = unacclimatized moderate-work limit (NIOSH RAL,
#          ACGIH Action Limit), as published.
#          82.4 deg F (28 C) = acclimatized moderate-work limit (ACGIH TLV;
#          NIOSH REL).
#          Counts county days at or above each limit, then burden, ranking
#          and top-25 overlap.
#
# Uses the same rules as scripts 04 and 08 (daily maximum 1-hour rolling
# mean; month-by-month rule with >= 10 valid days per sensor-month; county
# sensor mean; same 120 counties and workforce as master_table.rds).
#
# Inputs:  outputs/wbgt_clean.rds, outputs/counties_sf.rds, outputs/master_table.rds
# Outputs: outputs/tables/acclimatized_threshold_county.csv
#          outputs/tables/daily_max_timing_era5land.csv, daily_max_timing_by_hour_era5land.csv (needs 09b output)
#          outputs/tables/wbgt_hi_same_day_agreement.csv ()
#          outputs/tables/acclimatized_threshold_summary.csv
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

THRESHOLDS <- c(unacclimatized = 77, acclimatized = 82.4)

# ---- 2. Load data ----
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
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

# ---- 5. Days, burden and rank at each limit ----
base <- master_table %>% select(GEOID, NAME, STATE_NAME, planned_capacity_mw, avg_concurrent_workers)
county <- base
for (nm in names(THRESHOLDS)) {
  t <- THRESHOLDS[[nm]]
  d <- season_days_above(wbgt_clean, wbgt_max, t, wbgt_sensor_county)
  county <- county %>% left_join(d %>% rename(!!paste0("days_", nm) := season_days), by = "GEOID")
}
stopifnot(!anyNA(county$days_unacclimatized))
county <- county %>%
  mutate(days_acclimatized = coalesce(days_acclimatized, 0),
         burden_unacclimatized = avg_concurrent_workers * days_unacclimatized * WORKDAY_FRACTION * BUILD_YEARS,
         burden_acclimatized   = avg_concurrent_workers * days_acclimatized   * WORKDAY_FRACTION * BUILD_YEARS,
         rank_unacclimatized = min_rank(desc(burden_unacclimatized)),
         rank_acclimatized   = min_rank(desc(burden_acclimatized)),
         rate_acclimatized   = days_acclimatized / 365 * 100) %>%
  arrange(rank_unacclimatized)
stopifnot(isTRUE(all.equal(county$days_unacclimatized,
                           master_table$days_ge_77_wbgt[match(county$GEOID, master_table$GEOID)])))
message("77 deg F reproduces script 04 day counts.")

# ---- 6. Summary ----
top_u <- county$GEOID[county$rank_unacclimatized <= TOP_N]
top_a <- county$GEOID[county$rank_acclimatized   <= TOP_N]
q <- function(x, p) unname(quantile(x, p))
summary_tbl <- tibble(
  limit = c("77 F unacclimatized", "82.4 F acclimatized"),
  median_days = c(median(county$days_unacclimatized), median(county$days_acclimatized)),
  q25_days = c(q(county$days_unacclimatized, .25), q(county$days_acclimatized, .25)),
  q75_days = c(q(county$days_unacclimatized, .75), q(county$days_acclimatized, .75)),
  min_days = c(min(county$days_unacclimatized), min(county$days_acclimatized)),
  max_days = c(max(county$days_unacclimatized), max(county$days_acclimatized)),
  counties_ge_100_days = c(sum(county$days_unacclimatized >= 100), sum(county$days_acclimatized >= 100)),
  counties_ge_30_days  = c(sum(county$days_unacclimatized >= 30), sum(county$days_acclimatized >= 30)),
  counties_zero_days   = c(sum(county$days_unacclimatized == 0), sum(county$days_acclimatized == 0)),
  total_burden = c(sum(county$burden_unacclimatized), sum(county$burden_acclimatized)),
  spearman_burden_rank_vs_77 = c(1, cor(county$rank_acclimatized, county$rank_unacclimatized, method = "spearman")),
  spearman_days_vs_77 = c(1, cor(county$days_acclimatized, county$days_unacclimatized, method = "spearman")),
  top25_overlap_with_77 = c(TOP_N, sum(top_a %in% top_u))
)
write_csv(county, here("outputs", "tables", "acclimatized_threshold_county.csv"))
write_csv(summary_tbl, here("outputs", "tables", "acclimatized_threshold_summary.csv"))
print(as.data.frame(summary_tbl), digits = 4)
cat("\nEntering top 25 at 82.4 F:\n"); print(county %>% filter(GEOID %in% setdiff(top_a, top_u)) %>% select(NAME, STATE_NAME, rank_unacclimatized, rank_acclimatized, days_acclimatized))
cat("\nLeaving top 25 at 82.4 F:\n");  print(county %>% filter(GEOID %in% setdiff(top_u, top_a)) %>% select(NAME, STATE_NAME, rank_unacclimatized, rank_acclimatized, days_acclimatized))
cat("\nTop 25 (77 F order):\n"); print(county %>% filter(rank_unacclimatized <= TOP_N) %>% transmute(NAME, STATE_NAME, d77 = round(days_unacclimatized), d82 = round(days_acclimatized), b82 = round(burden_acclimatized), rank_acclimatized), n = 25)

# ---- 7. Timing of the daily maximum (supports using the daily maximum as a
#         work-hour metric). Uses ERA5-Land hourly-derived
#         daily files from 09b (hour_of_max_utc). Local time is approximated
#         from longitude bands (Eastern/Central/Mountain/Pacific) plus 1 h for
#         daylight saving time (April-October); Arizona's lack of DST is ignored.
library(readr)
cells <- read_csv(here("outputs", "era5land_cells_county.csv"), col_types = cols(GEOID = col_character())) %>%
  distinct(lat, lon)
era5_t <- list.files(here("outputs", "era5land_daily"), pattern = "\\.csv\\.gz$", full.names = TRUE) %>%
  lapply(read_csv, show_col_types = FALSE, col_select = c(cell_lat, cell_lon, wbgt_max_F, hour_of_max_utc)) %>%
  bind_rows() %>%
  inner_join(cells, by = c("cell_lat" = "lat", "cell_lon" = "lon")) %>%
  filter(wbgt_max_F >= 77) %>%
  mutate(std_offset = case_when(cell_lon > -82.5 ~ -5, cell_lon > -97.5 ~ -6, cell_lon > -112.5 ~ -7, TRUE ~ -8),
         local_hour = (hour_of_max_utc + std_offset + 1) %% 24)
timing <- tibble(
  cell_days_ge_77      = nrow(era5_t),
  share_1pm_to_4pm     = mean(era5_t$local_hour >= 13 & era5_t$local_hour < 16),
  share_7am_to_5pm     = mean(era5_t$local_hour >= 7  & era5_t$local_hour < 17),
  share_6am_to_3pm     = mean(era5_t$local_hour >= 6  & era5_t$local_hour < 15),
  modal_local_hour     = as.integer(names(which.max(table(era5_t$local_hour))))
)
write_csv(timing, here("outputs", "tables", "daily_max_timing_era5land.csv"))
write_csv(era5_t %>% count(local_hour) %>% mutate(share = n / sum(n)),
          here("outputs", "tables", "daily_max_timing_by_hour_era5land.csv"))
print(as.data.frame(timing))

# ---- 8. Same-day agreement between WBGT >= 77 F and heat index >= 80 F.
#         Sensor-days in the 120 analyzed counties; percent agreement and
#         Cohen's kappa.
heat_clean <- readRDS(here("outputs", "heat_clean.rds"))
agree_days <- wbgt_clean %>% select(Id, date, wbgt_max) %>%
  inner_join(heat_clean %>% select(Id, date, heat_index_max), by = c("Id", "date")) %>%
  inner_join(wbgt_sensor_county, by = "Id") %>%
  filter(GEOID %in% master_table$GEOID, !is.na(wbgt_max), !is.na(heat_index_max))
kappa_tbl <- function(df, group) {
  a <- df$wbgt_max >= 77; b <- df$heat_index_max >= 80
  po <- mean(a == b); pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  tibble(group = group, sensor_days = nrow(df), pct_agree = 100 * po, kappa = (po - pe) / (1 - pe),
         pct_both = 100 * mean(a & b), pct_wbgt_only = 100 * mean(a & !b), pct_hi_only = 100 * mean(!a & b))
}
top25 <- master_table %>% arrange(desc(observed_burden_2025_WBGT)) %>% head(TOP_N) %>% pull(GEOID)
arid  <- master_table %>% filter(NAME %in% c("Maricopa", "Pinal", "Reeves", "Nolan", "Lea")) %>% pull(GEOID)
agreement <- bind_rows(
  kappa_tbl(agree_days, "All 120 analyzed counties"),
  kappa_tbl(agree_days %>% filter(GEOID %in% top25, !GEOID %in% arid), "Top 25, excluding arid counties"),
  kappa_tbl(agree_days %>% filter(GEOID %in% arid), "Arid counties (Maricopa, Pinal, Reeves, Nolan, Lea)"))
write_csv(agreement, here("outputs", "tables", "wbgt_hi_same_day_agreement.csv"))
print(as.data.frame(agreement), digits = 3)

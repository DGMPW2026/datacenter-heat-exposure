# ============================================================
# 10_shkembi_decomposition.R
# Purpose: Decompose the ratio between the sensor-based WBGT exposure rate
#          and the Shkembi et al. (2025) county Construction & Extraction
#          rate.
#
# The two rates differ in several ways at once:
#   (1) data source        - on-site sensors vs gridded reanalysis
#   (2) daily metric       - daily maximum 1-hour WBGT vs daily mean WBGT
#   (3) outdoor work       - all workers assumed outdoors every day vs an
#                            occupation-specific probability of outdoor work
#   (4) thresholds         - one 77 F limit vs occupation-specific ACGIH limits
#   (5) year               - 2025 vs 2010-2019
#   (6) day basis / season - calendar days Apr-Oct / 365 vs working days all year
#
# Steps change one feature at a time, from the sensor rate toward Shkembi's
# method, and report the median county ratio (rate / Shkembi rate) after each:
#   Step 0  sensor daily-max days >= 77 F (county sensor mean)       [as published]
#   Step 1  ERA5-Land daily-max days >= 77 F (all cells)             -> isolates (1)
#   Step 2  ERA5-Land daily-MEAN days >= 77 F (all cells)            -> isolates (2)
#   Remaining ratio after Step 2 = combined (3)-(6), which cannot be separated
#   with the data available (occupation-level outdoor probabilities and
#   thresholds are not in the county files; ERA5-Land is available for 2025 only).
# Rates: days >= threshold / 365 x 100 (exposures per 100 workers per day,
#   assuming every worker is exposed on each such day), as in script 04.
#   Working-day conversion (x 250/365, / 250) gives the same value, so the day
#   basis does not change the rate if hot days fall evenly across the week.
#
# Inputs:  outputs/master_table.rds (script 04; includes soc47_rate_10yr),
#          outputs/era5land_daily/*.csv.gz (09b; includes wbgt_mean_F),
#          outputs/era5land_cells_county.csv (09a)
# Outputs: outputs/tables/shkembi_decomposition_steps.csv
#          outputs/tables/shkembi_decomposition_county.csv
# Author: David Martin, Perry Weather.
# ============================================================

library(dplyr)
library(tidyr)
library(readr)
library(here)

DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
THRESHOLD <- 77

master_table <- readRDS(here("outputs", "master_table.rds"))
county_cells <- read_csv(here("outputs", "era5land_cells_county.csv"), col_types = cols(GEOID = col_character()))
era5 <- list.files(here("outputs", "era5land_daily"), pattern = "\\.csv\\.gz$", full.names = TRUE) %>%
  lapply(read_csv, show_col_types = FALSE) %>% bind_rows() %>%
  mutate(date = as.Date(date), month = as.integer(format(date, "%m")))
stopifnot("wbgt_mean_F" %in% names(era5), n_distinct(era5$date) == 214)

all_cell_days <- function(col) {
  county_cells %>%
    inner_join(era5, by = c("lat" = "cell_lat", "lon" = "cell_lon"), relationship = "many-to-many") %>%
    group_by(GEOID, lat, lon, month) %>%
    summarise(share = mean(.data[[col]] >= THRESHOLD), .groups = "drop") %>%
    group_by(GEOID, month) %>% summarise(share = mean(share), .groups = "drop") %>%
    mutate(md = DAYS_IN_MONTH[as.character(month)]) %>%
    group_by(GEOID) %>% summarise(days = sum(share * md), .groups = "drop")
}

d <- master_table %>%
  select(GEOID, NAME, STATE_NAME, shkembi_rate = soc47_rate_10yr, step0_days = days_ge_77_wbgt) %>%
  left_join(all_cell_days("wbgt_max_F")  %>% rename(step1_days = days), by = "GEOID") %>%
  left_join(all_cell_days("wbgt_mean_F") %>% rename(step2_days = days), by = "GEOID") %>%
  mutate(across(ends_with("_days"), ~ .x / 365 * 100, .names = "{sub('_days', '_rate', .col)}"),
         across(ends_with("_rate") & !matches("shkembi"), ~ if_else(shkembi_rate > 0, .x / shkembi_rate, NA_real_),
                .names = "{sub('_rate', '_ratio', .col)}"))
stopifnot(nrow(d) == 120, !anyNA(d$step2_days))

n_pos <- sum(d$shkembi_rate > 0)
med_ratio <- function(r) median(r, na.rm = TRUE)
log_share <- function(a, b, total) median(log(a / b), na.rm = TRUE)   # helper not used for headline
steps <- tibble(
  step = c("Step 0", "Step 1", "Step 2", "Shkembi et al."),
  description = c("Sensor rate: daily maximum 1-hour WBGT, on-site sensors (as published)",
                  "Change data source: ERA5-Land, daily maximum (all grid cells)",
                  "Change daily metric: ERA5-Land, daily mean WBGT (all grid cells)",
                  "Shkembi et al. county Construction and Extraction rate, 2010-2019"),
  median_days_ge_77 = c(median(d$step0_days), median(d$step1_days), median(d$step2_days), NA),
  median_rate_per100 = c(median(d$step0_rate), median(d$step1_rate), median(d$step2_rate), median(d$shkembi_rate)),
  median_ratio_to_shkembi = c(med_ratio(d$step0_ratio), med_ratio(d$step1_ratio), med_ratio(d$step2_ratio), 1),
  ratio_q25 = c(quantile(d$step0_ratio, .25, na.rm = TRUE), quantile(d$step1_ratio, .25, na.rm = TRUE), quantile(d$step2_ratio, .25, na.rm = TRUE), NA),
  ratio_q75 = c(quantile(d$step0_ratio, .75, na.rm = TRUE), quantile(d$step1_ratio, .75, na.rm = TRUE), quantile(d$step2_ratio, .75, na.rm = TRUE), NA),
  spearman_with_shkembi = c(cor(d$step0_rate, d$shkembi_rate, method = "spearman"),
                            cor(d$step1_rate, d$shkembi_rate, method = "spearman"),
                            cor(d$step2_rate, d$shkembi_rate, method = "spearman"), NA)
)
# Share of the (log) ratio explained by each step, using the median of county-level log ratios
lr0 <- median(log(d$step0_ratio), na.rm = TRUE); lr1 <- median(log(d$step1_ratio), na.rm = TRUE); lr2 <- median(log(d$step2_ratio), na.rm = TRUE)
shares <- tibble(component = c("Data source (step 0 -> 1)", "Daily max -> daily mean (step 1 -> 2)", "Remaining: outdoor probability, thresholds, year, season"),
                 multiplicative_factor = exp(c(lr0 - lr1, lr1 - lr2, lr2)),
                 pct_of_log_ratio = 100 * c(lr0 - lr1, lr1 - lr2, lr2) / lr0)

write_csv(bind_rows(steps, shares %>% rename(description = component)), here("outputs", "tables", "shkembi_decomposition_steps.csv"))
write_csv(d %>% mutate(across(where(is.double), ~ round(.x, 3))), here("outputs", "tables", "shkembi_decomposition_county.csv"))
message("Counties with Shkembi rate > 0: ", n_pos, " of ", nrow(d))
print(as.data.frame(steps), digits = 3)
print(as.data.frame(shares), digits = 3)

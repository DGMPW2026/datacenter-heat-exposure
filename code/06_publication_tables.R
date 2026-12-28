# ============================================================
# 06_publication_tables.R
# Purpose: Produce Tables 1 and 2 of the paper from master_table.rds.
#
#   Table 1 — Heat exposure and construction activity (top 25)
#   Table 2 — Estimated worker-exposure burden (top 25)
#
# Both tables share the same top-25 ordering (by sensor-observed
# WBGT-based burden) so readers can cross-reference row-by-row.
# Counties are ranked by sensor-observed WBGT-based burden
#   (observed_burden_2025_WBGT). In master_table, "daymax" = county day max
#   and "sensormean" = county sensor mean.
#
# Outputs:
#   outputs/tables/table1_heat_and_construction.csv
#   outputs/tables/table2_worker_exposure_burden.csv
#   outputs/tables/table1_and_table2_preview.txt (console-friendly)
# ============================================================

library(tidyverse)
library(here)

TOP_N <- 25   # rows in each publication table

# ---- 1. Load master analytic table ----
master_table <- readRDS(here("outputs", "master_table.rds"))

message("Loaded master_table: ", nrow(master_table), " counties.")

# ---- 2. Rank by sensor-observed WBGT-based burden, take top N ----
ranked <- master_table %>%
  arrange(desc(observed_burden_2025_WBGT)) %>%
  head(TOP_N) %>%
  mutate(state_abbr = state.abb[match(STATE_NAME, state.name)],
         county_state = paste0(NAME, " (", state_abbr, ")"))

# ---- 3. Number formatters (for the console preview only; CSVs stay numeric) ----
fmt_deg <- function(x) sprintf("%.1f", x)
fmt_int <- function(x) format(round(x), big.mark = ",")
fmt_dec <- function(x) sprintf("%.1f", x)

# ---- 4. Table 1: Heat exposure and construction activity ----
table1_heat_and_construction <- ranked %>%
  select(
    `County`                        = county_state,
    `Sensors (n)`                   = n_sensors_hi,
    `Avg HI, County Day Max (°F)`         = hi_daymax_avg,
    `Avg HI, County Sensor Mean (°F)`         = hi_sensormean_avg,
    `Avg WBGT, County Day Max (°F)`       = wbgt_daymax_avg,
    `Avg WBGT, County Sensor Mean (°F)`       = wbgt_sensormean_avg,
    `Planned Data-Center Capacity (MW)` = planned_capacity_mw
  ) %>%
  mutate(
    `Avg HI, County Day Max (°F)`   = round(`Avg HI, County Day Max (°F)`,   1),
    `Avg HI, County Sensor Mean (°F)`   = round(`Avg HI, County Sensor Mean (°F)`,   1),
    `Avg WBGT, County Day Max (°F)` = round(`Avg WBGT, County Day Max (°F)`, 1),
    `Avg WBGT, County Sensor Mean (°F)` = round(`Avg WBGT, County Sensor Mean (°F)`, 1),
    `Planned Data-Center Capacity (MW)` =
      round(`Planned Data-Center Capacity (MW)`)
  )

# ---- 5. Table 2: Estimated worker-exposure burden ----
# Values are rounded to avoid false precision. Workers to the nearest 100; days and rates to whole numbers
# (rates below 1 shown as "<1"); burden in thousands of worker-days. Ranking
# uses the unrounded burden (the table is already sorted on it).
# Days and burden at the acclimatized limit
# (82.4 F) come from script 12 (outputs/tables/acclimatized_threshold_county.csv).
# run_all.R re-runs this script after script 12 so the columns are filled.
acc_path <- here("outputs", "tables", "acclimatized_threshold_county.csv")
if (file.exists(acc_path)) {
  acc <- read_csv(acc_path, col_types = cols(GEOID = col_character())) %>%
    select(GEOID, days_acclimatized, burden_acclimatized)
} else {
  message("acclimatized_threshold_county.csv not found; run script 12, then re-run this script.")
  acc <- tibble(GEOID = character(), days_acclimatized = numeric(), burden_acclimatized = numeric())
}
round_rate <- function(x) ifelse(x < 1, "<1", format(round(x), trim = TRUE))

table2_worker_exposure_burden <- ranked %>%
  left_join(acc, by = "GEOID") %>%
  transmute(
    `County`                                                = county_state,
    `Est. Avg Concurrent Workers`                           = round(avg_concurrent_workers / 100) * 100,
    `Mean Days ≥ HI 80°F (County Sensor Mean)`              = round(days_ge_80_hi),
    `Mean Days ≥ WBGT 77°F (County Sensor Mean)`            = round(days_ge_77_wbgt),
    `Observed Burden, HI (thousand worker-days)`            = round(observed_burden_2025_HI / 1000),
    `Observed Burden, WBGT (thousand worker-days)`          = round(observed_burden_2025_WBGT / 1000),
    `Mean Days ≥ WBGT 82.4°F (County Sensor Mean)`          = round(days_acclimatized),
    `Observed Burden, WBGT 82.4°F (thousand worker-days)`   = round(burden_acclimatized / 1000),
    `Sensor Rate, WBGT ≥ 77°F (per 100 workers/day)`        = round_rate(sensor_rate_wbgt),
    `Shkembi 2010–2019 Construction Rate (per 100 workers/day)` = round_rate(soc47_rate_10yr)
  )

# ---- 6. Write CSVs ----
write_csv(table1_heat_and_construction,
          here("outputs", "tables", "table1_heat_and_construction.csv"))
write_csv(table2_worker_exposure_burden,
          here("outputs", "tables", "table2_worker_exposure_burden.csv"))

# ---- 7. Console-friendly preview (also written to a text file) ----
preview_path <- here("outputs", "tables", "table1_and_table2_preview.txt")

sink(preview_path)
cat("========================================================\n")
cat("TABLE 1 — Heat exposure and construction activity (top ", TOP_N, ")\n", sep = "")
cat("Sorted by sensor-observed WBGT-based burden (see Table 2)\n")
cat("========================================================\n\n")
print(table1_heat_and_construction, n = TOP_N, width = Inf)
cat("\n\n========================================================\n")
cat("TABLE 2 — Estimated worker-exposure burden (top ", TOP_N, ")\n", sep = "")
cat("Sorted by sensor-observed WBGT-based burden (descending)\n")
cat("========================================================\n\n")
print(table2_worker_exposure_burden, n = TOP_N, width = Inf)
sink()

# Also print to console when the script runs
message("\n== TABLE 1 — Heat exposure and construction activity (top ", TOP_N, ") ==\n")
print(table1_heat_and_construction, n = TOP_N, width = Inf)

message("\n\n== TABLE 2 — Estimated worker-exposure burden (top ", TOP_N, ") ==\n")
print(table2_worker_exposure_burden, n = TOP_N, width = Inf)

message("\n\nSaved:")
message("  outputs/tables/table1_heat_and_construction.csv")
message("  outputs/tables/table2_worker_exposure_burden.csv")
message("  outputs/tables/table1_and_table2_preview.txt")

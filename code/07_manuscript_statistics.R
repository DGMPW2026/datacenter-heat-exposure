# ============================================================
# 07_manuscript_statistics.R
# Purpose: Reproduce every summary number quoted in the text of the
#          manuscript (Abstract, Methods, Results, Discussion) that
#          is not read directly off a table or figure, in one place.
#          Run after scripts 02-06.
#
# Output:  outputs/tables/manuscript_statistics.csv
#          columns: section, statistic, value
#
# Conventions (same as scripts 04-06):
#   county sensor mean ("sensormean") = average across in-county sensors
#   county day max     ("daymax") = highest in-county sensor each day
#   days at or above threshold use the month-by-month rule in script 04
# ============================================================

library(tidyverse)
library(sf)
library(here)

source(here("scripts", "00_county_name_fixes.R"))

MIN_DAYS_PER_SENSOR_MONTH <- 10
DAYS_IN_MONTH <- c(`4` = 30, `5` = 31, `6` = 30, `7` = 31, `8` = 31, `9` = 30, `10` = 31)
TOP_N <- 25
WORK_DAYS_PER_YEAR <- 250

master_table <- readRDS(here("outputs", "master_table.rds"))
counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
heat_clean   <- readRDS(here("outputs", "heat_clean.rds"))
data_centers <- read_csv(here("data", "data_centers_by_county.csv"), show_col_types = FALSE)
excluded     <- read_csv(here("outputs", "tables", "excluded_counties_incomplete_months.csv"),
                         col_types = cols(GEOID = col_character()), show_col_types = FALSE)
sens_5min    <- read_csv(here("outputs", "tables", "sensitivity_5min_vs_1h.csv"),
                         col_types = cols(GEOID = col_character()), show_col_types = FALSE)
soc47        <- read_csv(here("data", "shkembi_soc47_county_year.csv"),
                         col_types = cols(GEOID = col_character()), show_col_types = FALSE,
                         name_repair = "unique_quiet")

stats <- list()
add <- function(section, statistic, value) {
  stats[[length(stats) + 1]] <<- tibble(section = section, statistic = statistic,
                                        value = as.character(value))
}
r1 <- function(x) round(x, 1)
r2 <- function(x) round(x, 2)
spearman <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))

ranked <- master_table %>% arrange(desc(observed_burden_2025_WBGT))
top    <- ranked %>% head(TOP_N)

# ---- 1. Data-center inventory (Introduction / Methods) ----
dc_geo <- match_dc_to_counties(data_centers, counties_sf)
add("Inventory", "Planned facilities in Cleanview inventory", sum(data_centers$planned_count, na.rm = TRUE))
add("Inventory", "County rows with planned capacity > 0 MW in the Cleanview file (as listed)",
    nrow(distinct(filter(data_centers, planned_capacity_mw > 0), county, state)))
add("Inventory", "Counties with planned capacity > 0 MW after matching to Census GEOIDs",
    n_distinct(dc_geo$GEOID[!is.na(dc_geo$GEOID) & dc_geo$planned_capacity_mw > 0]))
add("Inventory", "Total planned capacity, all counties (GW)",
    r1(sum(data_centers$planned_capacity_mw, na.rm = TRUE) / 1000))

# ---- 2. Analytic sample and sensor coverage (Methods / Results) ----
add("Sample", "Counties with planned capacity and an in-county sensor", nrow(master_table) + nrow(excluded))
add("Sample", "Counties excluded for a month without a qualifying sensor", nrow(excluded))
add("Sample", "Counties analyzed", nrow(master_table))
add("Sample", "Planned capacity in analyzed counties (MW)", round(sum(master_table$planned_capacity_mw)))
add("Sample", "Share of inventory planned capacity in analyzed counties (%)",
    r1(100 * sum(master_table$planned_capacity_mw) / sum(data_centers$planned_capacity_mw, na.rm = TRUE)))

sensor_county <- wbgt_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) %>%
  st_join(counties_sf, join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  distinct(Id, .keep_all = TRUE) %>%
  select(Id, GEOID)

wbgt_in <- wbgt_clean %>% inner_join(sensor_county, by = "Id") %>%
  filter(GEOID %in% master_table$GEOID)
qual_sm <- wbgt_in %>% count(GEOID, Id, month, name = "n_days") %>%
  filter(n_days >= MIN_DAYS_PER_SENSOR_MONTH)
county_month <- wbgt_in %>%
  semi_join(qual_sm, by = c("GEOID", "Id", "month")) %>%
  group_by(GEOID, month) %>%
  summarise(days_covered = n_distinct(date), .groups = "drop") %>%
  mutate(days_in_month = DAYS_IN_MONTH[as.character(month)],
         frac = days_covered / days_in_month)
county_cov <- county_month %>% group_by(GEOID) %>%
  summarise(min_frac = min(frac), any_gap = any(days_covered < days_in_month), .groups = "drop")

add("Sample", "WBGT sensors contributing in analyzed counties", n_distinct(qual_sm$Id))
add("Sample", "Share of county-days with at least one reporting sensor (%)",
    r1(100 * sum(county_month$days_covered) / sum(county_month$days_in_month)))
add("Sample", "Counties with >= 90% of days covered in every month", sum(county_cov$min_frac >= 0.9))
add("Sample", "Counties with any day lacking a reporting sensor", sum(county_cov$any_gap))
add("Sample", "Top-25 counties with any day lacking a reporting sensor",
    sum(county_cov$any_gap & county_cov$GEOID %in% top$GEOID))

# ---- 3. Heat exposure (Abstract / Results) ----
add("Heat", "Median WBGT days >= 77F (county sensor mean)", r1(median(master_table$days_ge_77_wbgt)))
add("Heat", "Share of counties with >= 100 WBGT days (%)", r1(100 * mean(master_table$days_ge_77_wbgt >= 100)))
add("Heat", "Median HI days >= 80F (county sensor mean)", r1(median(master_table$days_ge_80_hi)))
add("Heat", "Top-25 counties with > 140 HI days >= 80F", sum(top$days_ge_80_hi > 140))

# Limitations: county day max minus county sensor mean (July), by in-county sensor count
gaps <- master_table %>%
  transmute(hi_gap = hi_daymax_avg - hi_sensormean_avg, n_hi = n_sensors_hi,
            wbgt_gap = wbgt_daymax_avg - wbgt_sensormean_avg, n_wbgt = n_sensors_wbgt) %>%
  mutate(bin = cut(n_hi, c(0, 1, 3, 9, Inf), labels = c("1", "2-3", "4-9", "10+")))
for (b in levels(gaps$bin)) {
  g <- gaps %>% filter(bin == b)
  add("Heat", paste0("Mean July gap, county day max minus sensor mean, ", b, " sensors: HI / WBGT (F)"),
      paste0(r1(mean(g$hi_gap)), " / ", r1(mean(g$wbgt_gap))))
}
add("Heat", "Spearman rho: July HI gap vs number of in-county sensors", r2(spearman(gaps$hi_gap, gaps$n_hi)$estimate))
add("Heat", "Spearman rho: July WBGT gap vs number of in-county sensors", r2(spearman(gaps$wbgt_gap, gaps$n_wbgt)$estimate))

# ---- 4. Build size and burden (Abstract / Results, Table 3) ----
ct <- function(x, y) spearman(x, y)
c1 <- ct(master_table$days_ge_77_wbgt, master_table$planned_capacity_mw)
c2 <- ct(master_table$observed_burden_2025_WBGT, master_table$planned_capacity_mw)
c3 <- ct(master_table$observed_burden_2025_WBGT, master_table$days_ge_77_wbgt)
add("Burden", "Spearman rho: WBGT days vs planned MW", r2(c1$estimate))
add("Burden", "p-value: WBGT days vs planned MW", r2(c1$p.value))
add("Burden", "Spearman rho: WBGT burden vs planned MW", r2(c2$estimate))
add("Burden", "Spearman rho: WBGT burden vs WBGT days", r2(c3$estimate))

cap_breaks <- unique(quantile(master_table$planned_capacity_mw, probs = seq(0, 1, 0.25)))
q <- master_table %>%
  mutate(qt = cut(planned_capacity_mw, cap_breaks, include.lowest = TRUE, labels = FALSE)) %>%
  group_by(qt) %>%
  summarise(n = n(), lo = min(planned_capacity_mw), hi = max(planned_capacity_mw),
            med = median(days_ge_77_wbgt), .groups = "drop")
for (i in seq_len(nrow(q))) {
  add("Burden", sprintf("Capacity quartile %d (%s-%s MW, n = %d): median WBGT days", i,
                        format(round(q$lo[i]), big.mark = ","), format(round(q$hi[i]), big.mark = ","), q$n[i]),
      r1(q$med[i]))
}

sp_5 <- spearman(sens_5min$observed_burden_WBGT_1h, sens_5min$observed_burden_WBGT_5min)
add("Burden", "Spearman rho: burden ranking, 1-hour vs 5-minute maximum", round(sp_5$estimate, 3))
d5 <- sens_5min$days_ge_77_wbgt_5min - sens_5min$days_ge_77_wbgt_1h
add("Burden", "Extra WBGT days >= 77F with 5-minute maximum: median (range)",
    paste0(r1(median(d5)), " (", r1(min(d5)), "-", r1(max(d5)), ")"))

# ---- 5. Top 25 counties (Results / Discussion) ----
add("Top 25", "Planned capacity in top 25 (MW)", round(sum(top$planned_capacity_mw)))
add("Top 25", "Share of analyzed planned capacity in top 25 (%)",
    r1(100 * sum(top$planned_capacity_mw) / sum(master_table$planned_capacity_mw)))
add("Top 25", "Share of total WBGT burden in top 25 (%)",
    r1(100 * sum(top$observed_burden_2025_WBGT) / sum(master_table$observed_burden_2025_WBGT)))
add("Top 25", "Top-25 counties with no operating capacity in Cleanview", sum(top$operating_capacity_mw == 0))

for (st in c("Texas", "Virginia")) {
  s <- top %>% filter(STATE_NAME == st)
  add("Top 25", paste0(st, ": counties in top 25"), nrow(s))
  add("Top 25", paste0(st, ": planned MW in top 25"), round(sum(s$planned_capacity_mw)))
  add("Top 25", paste0(st, ": median WBGT days, top-25 counties"), r1(median(s$days_ge_77_wbgt)))
  add("Top 25", paste0(st, ": July mean daily-max HI range, county sensor mean (F)"),
      paste0(r1(min(s$hi_sensormean_avg)), "-", r1(max(s$hi_sensormean_avg))))
}

lg <- ranked %>% slice_max(planned_capacity_mw, n = 1)
add("Top 25", "Largest planned capacity among analyzed counties",
    paste0(lg$NAME, ", ", lg$STATE_NAME, " (", round(lg$planned_capacity_mw), " MW)"))
bigger <- dc_geo %>% filter(!is.na(GEOID)) %>%
  group_by(GEOID, NAME, state) %>% summarise(mw = sum(planned_capacity_mw), .groups = "drop") %>%
  filter(mw > lg$planned_capacity_mw, !GEOID %in% master_table$GEOID) %>% arrange(desc(mw))
add("Top 25", "Counties larger than that but not analyzed (no complete sensor data)",
    paste0(bigger$NAME, " ", bigger$state, " (", round(bigger$mw), " MW)", collapse = "; "))

# ---- 6. Shkembi et al. benchmark (Methods / Results / Discussion) ----
add("Shkembi", "National SOC 47 rate reproduced (per 100 workers/day; published 9.77)",
    r2(sum(soc47$n_exp, na.rm = TRUE) / (sum(soc47$employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100))
cmp <- master_table %>%
  mutate(ratio = if_else(soc47_rate_10yr > 0, sensor_rate_wbgt / soc47_rate_10yr, NA_real_))
c4 <- spearman(cmp$sensor_rate_wbgt, cmp$soc47_rate_10yr)
add("Shkembi", "Counties where sensor rate exceeds 2010-2019 rate", sum(cmp$sensor_rate_wbgt > cmp$soc47_rate_10yr))
add("Shkembi", "Counties where sensor rate exceeds 2010-2019 upper bound", sum(cmp$sensor_rate_wbgt > cmp$soc47_rate_10yr_ul))
add("Shkembi", "Median ratio, sensor / 2010-2019 rate", r1(median(cmp$ratio, na.rm = TRUE)))
add("Shkembi", "Ratio interquartile range",
    paste0(r1(quantile(cmp$ratio, 0.25, na.rm = TRUE)), "-", r1(quantile(cmp$ratio, 0.75, na.rm = TRUE))))
add("Shkembi", "Spearman rho: sensor rate vs 2010-2019 rate", r2(c4$estimate))
z <- cmp %>% filter(soc47_rate_10yr == 0)
add("Shkembi", "Counties with a 2010-2019 rate of 0",
    paste0(nrow(z), ": ", paste0(z$NAME, " (", state.abb[match(z$STATE_NAME, state.name)], ")", collapse = ", ")))
add("Shkembi", "Sensor rate range in those counties", paste0(r1(min(z$sensor_rate_wbgt)), "-", r1(max(z$sensor_rate_wbgt))))

# Additional check (not in the paper): against the most recent year and the worst single year
yr <- soc47 %>% group_by(GEOID, year) %>%
  summarise(rate = sum(n_exp, na.rm = TRUE) / (sum(employment_est, na.rm = TRUE) * WORK_DAYS_PER_YEAR) * 100,
            .groups = "drop")
r2019  <- yr %>% filter(year == 2019) %>% select(GEOID, rate_2019 = rate)
rworst <- yr %>% group_by(GEOID) %>% summarise(rate_max = max(rate), .groups = "drop")
bk <- cmp %>% left_join(r2019, by = "GEOID") %>% left_join(rworst, by = "GEOID")
add("Shkembi (backup)", "Median ratio, sensor / 2019 rate",
    r1(median(bk$sensor_rate_wbgt[bk$rate_2019 > 0] / bk$rate_2019[bk$rate_2019 > 0], na.rm = TRUE)))
add("Shkembi (backup)", "Median ratio, sensor / worst single-year rate",
    r1(median(bk$sensor_rate_wbgt[bk$rate_max > 0] / bk$rate_max[bk$rate_max > 0], na.rm = TRUE)))

# ---- 6b. Why burden tracks capacity: variance partition of log burden ----
# Burden = capacity x days x constants, so log(burden) = log(MW) + log(days) +
# log(constants), and var(log burden) = var(log MW) + var(log days) +
# 2 cov(log MW, log days). The covariance is split equally between the two:
#   capacity share = [var(log MW) + cov] / var(log burden)
#   days share     = [var(log days) + cov] / var(log burden)
vp <- master_table %>%
  transmute(l_mw = log(planned_capacity_mw), l_days = log(days_ge_77_wbgt),
            l_burden = log(observed_burden_2025_WBGT))
v_mw <- var(vp$l_mw); v_days <- var(vp$l_days); cv <- cov(vp$l_mw, vp$l_days)
v_b  <- var(vp$l_burden)
stopifnot(abs(v_b - (v_mw + v_days + 2 * cv)) < 1e-8)
add("Burden vs capacity", "var(log MW), var(log days), cov, var(log burden)",
    paste(round(c(v_mw, v_days, cv, v_b), 3), collapse = ", "))
add("Burden vs capacity", "Share of var(log burden) from capacity (%)", r1(100 * (v_mw + cv) / v_b))
add("Burden vs capacity", "Share of var(log burden) from days (%)",     r1(100 * (v_days + cv) / v_b))

# ---- 7. Save ----
out <- bind_rows(stats)
write_csv(out, here("outputs", "tables", "manuscript_statistics.csv"))
print(out, n = Inf, width = Inf)
message("\nSaved outputs/tables/manuscript_statistics.csv")

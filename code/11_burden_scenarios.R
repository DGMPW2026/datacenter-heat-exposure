# ============================================================
# 11_burden_scenarios.R
# Purpose: Scenario ranges for county heat-exposure burden over the
#          construction-workforce and project-completion assumptions.
#
# Published burden (script 04), per county:
#   burden = MW x Wc x alpha x days_ge_threshold x 250/365 x seasons
#   with Wc = 0.7 workers/MW, alpha = 0.6 (average-to-peak), seasons = 2
#   (2-year build), and all planned capacity assumed built (share = 1).
#
# Scenario values (low / central / high):
#   Wc      0.6 / 0.7 / size-specific (Hamm 2025 by average facility size:
#           >=100 MW 0.7; 50-100 MW 1.0 [low end of Hamm "medium", our
#           assumption, size class not covered by Hamm]; 20-50 MW 1.3; <20 MW 2.0)
#   alpha   0.5 / 0.6 / 0.7
#   share   0.50 / 0.75 / 1.00 of planned capacity built in the window
#           (central: about one quarter of 2025 capacity missed projected
#           completion; low: 30-50% of 2026 capacity expected to be delayed)
#   seasons 1 / 2 / 3 heat seasons per build (12 / 24 / 36 months;
#           modular builds to Hamm enterprise upper end)
# Following Hamm, the average annual workforce is held fixed, so burden
# scales with the number of heat seasons a build spans.
# Average facility size = planned MW / planned facility count (Cleanview gives
# county totals only, not facility sizes).
#
# Reported:
#   - Published estimate (all built, central workforce values)
#   - Central scenario (share 0.75)
#   - One-at-a-time ranges (one assumption at low/high, others central)
#   - Combined low (all low) and combined high (all high)
#   - Ranking stability: Spearman rho and top-25 overlap vs published ranking
#     (uniform multipliers cannot change ranks; only the size-specific Wc can)
#
# Inputs:  outputs/master_table.rds (script 04)
# Outputs: outputs/tables/burden_scenarios_summary.csv
#          outputs/tables/burden_scenarios_county.csv
# Author: David Martin, Perry Weather.
# ============================================================

library(dplyr)
library(readr)
library(here)

mt <- readRDS(here("outputs", "master_table.rds"))

size_wc <- function(avg_mw) {
  case_when(avg_mw >= 100 ~ 0.7,
            avg_mw >= 50  ~ 1.0,
            avg_mw >= 20  ~ 1.3,
            TRUE          ~ 2.0)
}

d <- mt %>%
  transmute(GEOID, NAME, STATE_NAME, planned_capacity_mw, planned_count,
            avg_facility_mw = planned_capacity_mw / planned_count,
            wc_size = size_wc(avg_facility_mw),
            days_wbgt = days_ge_77_wbgt, days_hi = days_ge_80_hi,
            pub_wbgt = observed_burden_2025_WBGT, pub_hi = observed_burden_2025_HI)

burden <- function(wc, alpha, share, seasons, days) {
  d$planned_capacity_mw * share * wc * alpha * days * 250 / 365 * seasons
}

# check: published estimate is reproduced
stopifnot(isTRUE(all.equal(burden(0.7, 0.6, 1, 2, d$days_wbgt), d$pub_wbgt)),
          isTRUE(all.equal(burden(0.7, 0.6, 1, 2, d$days_hi),   d$pub_hi)))

C <- list(wc = 0.7, alpha = 0.6, share = 0.75, seasons = 2)
scen <- list(
  "Published estimate (all capacity built)" = modifyList(C, list(share = 1)),
  "Central scenario"                        = C,
  "Workers per MW: low (0.6)"               = modifyList(C, list(wc = 0.6)),
  "Workers per MW: high (size-specific)"    = modifyList(C, list(wc = d$wc_size)),
  "Average-to-peak ratio: low (0.5)"        = modifyList(C, list(alpha = 0.5)),
  "Average-to-peak ratio: high (0.7)"       = modifyList(C, list(alpha = 0.7)),
  "Capacity built: low (50%)"               = modifyList(C, list(share = 0.5)),
  "Capacity built: high (100%)"             = modifyList(C, list(share = 1)),
  "Heat seasons per build: low (1)"         = modifyList(C, list(seasons = 1)),
  "Heat seasons per build: high (3)"        = modifyList(C, list(seasons = 3)),
  "Combined low (all low)"                  = list(wc = 0.6, alpha = 0.5, share = 0.5, seasons = 1),
  "Combined high (all high)"                = list(wc = d$wc_size, alpha = 0.7, share = 1, seasons = 3)
)

pub_rank <- rank(-d$pub_wbgt)
top25_pub <- d$GEOID[pub_rank <= 25]
county_out <- d
summary_out <- bind_rows(lapply(names(scen), function(nm) {
  s <- scen[[nm]]
  bw <- burden(s$wc, s$alpha, s$share, s$seasons, d$days_wbgt)
  bh <- burden(s$wc, s$alpha, s$share, s$seasons, d$days_hi)
  county_out[[paste0("wbgt__", nm)]] <<- bw
  tibble(scenario = nm,
         total_wbgt_million_worker_days = sum(bw) / 1e6,
         total_hi_million_worker_days   = sum(bh) / 1e6,
         ratio_to_published = sum(bw) / sum(d$pub_wbgt),
         spearman_vs_published = cor(bw, d$pub_wbgt, method = "spearman"),
         top25_shared_with_published = sum(d$GEOID[rank(-bw) <= 25] %in% top25_pub))
}))

dir.create(here("outputs", "tables"), showWarnings = FALSE, recursive = TRUE)
write_csv(summary_out, here("outputs", "tables", "burden_scenarios_summary.csv"))
write_csv(county_out,  here("outputs", "tables", "burden_scenarios_county.csv"))

print(as.data.frame(summary_out), digits = 3)
cat("\nCounties by average facility size class (size-specific Wc):\n")
print(table(d$wc_size))
cat("\nCounties entering the top 25 under size-specific Wc:\n")
bs <- county_out[["wbgt__Workers per MW: high (size-specific)"]]
print(d %>% mutate(r = rank(-bs)) %>% filter(r <= 25, !GEOID %in% top25_pub) %>%
        select(NAME, STATE_NAME, planned_capacity_mw, planned_count, avg_facility_mw, wc_size))

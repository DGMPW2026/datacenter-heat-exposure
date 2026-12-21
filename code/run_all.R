# ============================================================
# run_all.R
# Runs the full analysis in order, from the cleaned input files to every
# table, figure and in-text statistic in the manuscript.
# Open PerryWeather_HeatPaper.Rproj in RStudio, then source this file.
# Script 03 downloads U.S. county boundaries the first time (tigris).
# ============================================================

library(here)

scripts <- c(
  "01_setup.R",                    # packages + session info
  "02_clean_data.R",               # daily max 1-hour WBGT / HI, Apr-Oct 2025, cleaning
  "03_spatial_join.R",             # sensors -> counties; county sensor mean (July)
  "03b_methodA_aggregation.R",     # county day max (July), Table 1 upper bound
  "04_data_centers_and_burden.R",  # days >= threshold, workforce, burden, Table 3, Shkembi benchmark
  "05_maps_and_figures.R",         # Figures 1-6 (sources 05b and 05c)
  "06_publication_tables.R",       # Tables 1-2
  "07_manuscript_statistics.R",    # every summary number quoted in the text
  "08_threshold_sensitivity.R",    # +/-1 deg F threshold sensitivity
  "09a_era5land_cells.R",          # ERA5-Land grid cells for the gridded comparison
  "11_burden_scenarios.R",         # burden scenario ranges (needs 04 only)
  "12_acclimatized_threshold.R",   # acclimatized 82.4 F limit as co-primary outcome
  "06_publication_tables.R"        # re-run so Table 2 includes the 82.4 F columns from script 12
  # Then run scripts/09b_era5land_wbgt.py in a terminal (one run per month, reads the Backup Plus drive),
  # and source scripts/09c_era5land_comparison.R (ERA5-Land vs sensor comparison, Figure 5).
  # Then source scripts/10_shkembi_decomposition.R (step-by-step decomposition of the Shkembi et al. ratio).
)

for (s in scripts) {
  message("\n==================== ", s, " ====================")
  source(here("scripts", s), local = new.env())
}
message("\nAll scripts finished. See outputs/tables and outputs/figures.")

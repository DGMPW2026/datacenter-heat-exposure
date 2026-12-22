# Sensor-based occupational heat exposure in U.S. counties with planned data-center construction

Code and county-level data for:

> Martin DG, Antonios I, Eason CM, Morrissey MC. Sensor-based occupational heat exposure in U.S. counties with planned data-center construction: county-level analysis and estimated worker-exposure burden. *Frontiers in Environmental Health* (under review).

Archived version: https://doi.org/10.5281/zenodo.XXXXXXX (fill in after release)

## Methods in brief

- **Exposure metric.** For each Perry Weather sensor, the daily maximum of the 1-hour rolling mean of WBGT and heat index (from 5-minute observations), April–October 2025. WBGT is calculated on the device from measured air temperature, humidity, wind and black-globe temperature (natural wet bulb from RCC WP-25-001 Equation 8; 90-mm globe converted to the 150-mm standard with ISO 7243).
- **Thresholds.** WBGT 77°F (25°C; unacclimatized moderate-work limit, NIOSH RAL and ACGIH Action Limit), WBGT 82.4°F (28°C; ACGIH TLV for acclimatized moderate work, co-primary), and heat index 80°F (initial trigger in OSHA's proposed heat rule). Sensitivity checks at ±1°F.
- **County day counts.** Month-by-month rule: a sensor-month counts if it has at least 10 valid days; the share of days at or above threshold is averaged across the county's reporting sensors and multiplied by the days in the month, then summed over April–October. Counties need a qualifying sensor in every month for both metrics (120 counties).
- **Burden.** Average concurrent construction workers (planned MW × 0.7 peak workers per MW × 0.6 average-to-peak ratio) × days at or above threshold × 250/365 × 2 build years. Scenario ranges vary the workforce coefficient, average-to-peak ratio, share of capacity built and build duration (script 11).
- **Comparisons.** ERA5-Land WBGT for the same counties and season (scripts 09a–09c), and a step-by-step decomposition of the difference from the county construction rates of Shkembi et al. (script 10).

## What is here

| Folder | Contents |
|---|---|
| `code/` | All R and Python scripts used for the analysis, figures and tables (scripts 00–13 and `run_all.R`). |
| `data/county_heat_exposure_2025.csv` | County-level heat-exposure aggregates from Perry Weather sensors for the 120 analyzed counties (April–October 2025). |

## What is not here, and why

| Input | Why it is not shared | How to obtain |
|---|---|---|
| Perry Weather sensor observations (5-minute and daily values, sensor locations) | Proprietary; stations are on customer sites. | Not available. County aggregates are provided in `data/`. |
| Cleanview U.S. data-center inventory (county planned capacity) | Licensed third-party data. | https://cleanview.co/data-centers/us |
| County workforce and burden estimates | Derived directly from the Cleanview capacity values. | Workers = planned MW × 0.7 × 0.6; burden = workers × days at or above threshold × 250/365 × 2. Combine Cleanview capacity with the day counts in `data/`. |
| Shkembi et al. county Construction and Extraction rates | Shared privately by the authors of Shkembi et al. | Contact the authors of that study. |
| ERA5-Land hourly fields and derived WBGT | Large public dataset. | Copernicus Climate Data Store (reanalysis-era5-land); `code/09a`–`09c` reproduce the ERA5-Land WBGT and comparison from the downloaded files. |

## Data dictionary: `data/county_heat_exposure_2025.csv`

One row per analyzed county (n = 120). Temperatures in °F. Day counts are season totals for April–October 2025 (214 days), using the daily maximum 1-hour rolling mean on UTC calendar days and the month-by-month rule described in the paper (a sensor-month counts if it has at least 10 valid days; the share of days at or above threshold is averaged across reporting sensors and multiplied by the days in the month).

| Column | Description |
|---|---|
| `GEOID` | 5-digit county FIPS code |
| `county`, `state` | County and state name |
| `n_sensors_wbgt`, `n_sensors_hi` | Perry Weather sensors contributing to the county WBGT and heat-index estimates |
| `wbgt_months_covered`, `hi_months_covered` | Months (of 7) with at least one qualifying sensor |
| `wbgt_july_mean_dailymax_F` | County sensor mean of July mean daily-maximum 1-hour WBGT (maps, Table 1) |
| `wbgt_july_county_daymax_F` | July mean of the daily county maximum across sensors (Table 1 upper bound) |
| `hi_july_mean_dailymax_F`, `hi_july_county_daymax_F` | Same for heat index |
| `days_wbgt_ge_76`, `days_wbgt_ge_77`, `days_wbgt_ge_78` | Days at or above 76, 77 (primary, unacclimatized limit) and 78°F WBGT |
| `days_wbgt_ge_82.4` | Days at or above 82.4°F WBGT (acclimatized limit, co-primary) |
| `days_hi_ge_79`, `days_hi_ge_80`, `days_hi_ge_81` | Days at or above 79, 80 (primary) and 81°F heat index |

## Reproducing the analysis

Requirements: R 4.5 (tidyverse, sf, tigris, here, patchwork, ggrepel) and Python 3 (netCDF4, NumPy, pandas) for script 09b.

The full pipeline (`code/run_all.R`) starts from the proprietary sensor export and the licensed Cleanview file, so it cannot be run end to end without those inputs. Scripts that need only public inputs or the files in `data/` can be adapted directly:

- ERA5-Land WBGT (public input): `09a_era5land_cells.R`, `09b_era5land_wbgt.py` and `09c_era5land_comparison.R` (run once per month, for example `python3 09b_era5land_wbgt.py --era5-dir <path to ERA5-Land files> --month 7`).
- Burden for any county: combine Cleanview planned capacity with `days_wbgt_ge_77` or `days_wbgt_ge_82.4` using the formula above.
- Scenario ranges (`11_burden_scenarios.R`) and the acclimatized-limit analysis (`12_acclimatized_threshold.R`) use the same day counts.

## Script overview

Run the scripts in numerical order, or source `code/run_all.R` from the project root (the scripts use the `here` package and expect `data/` and `outputs/` folders next to `code/`, named `scripts/` in the original project).

| Script | Purpose | Main outputs |
|---|---|---|
| `00_county_name_fixes.R` | Matches Cleanview county names to Census GEOIDs (sourced by 04 and 05) | — |
| `01_setup.R` | Packages and session information | — |
| `02_clean_data.R` | Loads the daily sensor export, converts to °F, removes implausible values, restricts to April–October | `wbgt_clean.rds`, `heat_clean.rds` |
| `03_spatial_join.R`, `03b_methodA_aggregation.R` | Sensor-to-county join; county sensor mean and county day max (July) | county July summaries |
| `04_data_centers_and_burden.R` | Days at or above threshold, Cleanview join, workforce, burden, 5-minute sensitivity, Shkembi et al. benchmark | `master_table.rds`, Table 3 inputs |
| `05_maps_and_figures.R` (+ `05b`, `05c`) | Figures 1–4 | `outputs/figures/` |
| `06_publication_tables.R` | Tables 1 and 2 (Table 2 rounded; includes the 82.4°F columns from script 12) | `table1_*.csv`, `table2_*.csv` |
| `07_manuscript_statistics.R` | Every summary number quoted in the text, including the variance partition of log burden into capacity and days | `manuscript_statistics.csv` |
| `08_threshold_sensitivity.R` | ±1°F threshold sensitivity | `sensitivity_threshold_*.csv` |
| `09a_era5land_cells.R` | ERA5-Land grid cells for each county and sensor | `era5land_cells_*.csv` |
| `09b_era5land_wbgt.py` | Hourly ERA5-Land WBGT and daily maximum per cell (Python; run once per month) | `outputs/era5land_daily/` |
| `09c_era5land_comparison.R` | Sensor vs ERA5-Land comparison (Table 4, Figure 5) | `era5land_*.csv`, Figure 5 |
| `10_shkembi_decomposition.R` | Decomposition of the ratio to Shkembi et al. (Table 5) | `shkembi_decomposition_*.csv` |
| `11_burden_scenarios.R` | Burden scenario ranges (Table 6) | `burden_scenarios_*.csv` |
| `12_acclimatized_threshold.R` | Acclimatized limit (82.4°F), timing of the daily maximum, same-day agreement of the WBGT and heat-index triggers (Cohen's κ) | `acclimatized_threshold_*.csv`, `daily_max_timing_*.csv`, `wbgt_hi_same_day_agreement.csv` |
| `13_spearman_ci.R` | 95% confidence intervals (Fisher z) for the main Spearman correlations | `spearman_ci.csv` |
| `run_all.R` | Runs the R scripts in order (09b is run separately in Python) | — |

Input files expected in `data/` (not included; see above): `withOctober.csv.zip` (sensor export), `PivotLatLng.csv` (sensor locations), `data_centers_by_county.csv` (Cleanview export) and `shkembi_soc47_county_year.csv` (Shkembi et al. county rates).

## Licenses

Code: MIT (`LICENSE`). Data: CC BY 4.0 (`LICENSE-DATA.md`).

## Competing interest

David G. Martin is employed by Perry Weather, which manufactures and operates the sensor network used in this analysis. See the article for full declarations.

## Contact

David G. Martin, david@perryweather.com

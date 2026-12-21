# ============================================================
# 01_setup.R
# Project: Sensor-based occupational heat exposure in U.S. counties
#          with planned data-center construction
# Purpose: Install required packages (once per machine) and record the
#          R session used for the analysis.
# Author:  David Martin, Perry Weather
# Analysis run with R 4.5.2 (2025-10-31) in RStudio.
# ============================================================

# ---- 1. Install packages (run ONCE, then leave commented out) ----
# install.packages(c("tidyverse", "sf", "tigris", "lubridate", "scales", "here", "patchwork"))

# ---- 2. Load packages ----
library(tidyverse)   # dplyr, ggplot2, readr, etc.
library(sf)          # spatial features (polygons, points)
library(tigris)      # U.S. Census county boundaries (script 03)
library(lubridate)   # date handling
library(scales)      # number formatting for plots
library(here)        # project-relative file paths

options(tigris_use_cache = TRUE)   # cache county shapefile after first download

# ---- 3. Record the session ----
message("Setup complete. R version: ", R.version.string)
message("Project root: ", here())
sessionInfo()

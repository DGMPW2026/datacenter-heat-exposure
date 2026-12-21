# ============================================================
# 09a_era5land_cells.R
# Purpose: List the ERA5-Land grid cells needed for the gridded-product
#          comparison.
#          (1) County cells (PRIMARY comparison): every 0.1-degree ERA5-Land
#              cell whose center falls inside each of the 120 analyzed
#              counties. A county with no cell center inside it gets the
#              cell containing its centroid.
#          (2) Sensor cells (SECONDARY, paired comparison): the cell that
#              contains each in-county WBGT sensor in the 120 counties.
# Inputs:  outputs/counties_sf.rds, outputs/wbgt_clean.rds, outputs/master_table.rds
# Outputs: outputs/era5land_cells_county.csv, outputs/era5land_cells_sensor.csv
#          (read by scripts/09b_era5land_wbgt.py)
# Author: David Martin, Perry Weather.
# ============================================================

library(dplyr)
library(readr)
library(sf)
library(here)

GRID_RES <- 0.1                       # ERA5-Land grid spacing (degrees)
LAT_RANGE <- c(24, 50); LON_RANGE <- c(-125, -66)   # extent of the CONUS files

counties_sf  <- readRDS(here("outputs", "counties_sf.rds"))
wbgt_clean   <- readRDS(here("outputs", "wbgt_clean.rds"))
master_table <- readRDS(here("outputs", "master_table.rds"))

analyzed <- counties_sf %>%
  filter(GEOID %in% master_table$GEOID) %>%
  st_transform(4326) %>%
  select(GEOID)
stopifnot(nrow(analyzed) == nrow(master_table))

snap <- function(x) round(round(x / GRID_RES) * GRID_RES, 1)

# ---- 1. County cells ----
bb <- st_bbox(analyzed)
grid_pts <- expand.grid(
  lon = seq(snap(bb["xmin"]) - GRID_RES, snap(bb["xmax"]) + GRID_RES, by = GRID_RES),
  lat = seq(snap(bb["ymin"]) - GRID_RES, snap(bb["ymax"]) + GRID_RES, by = GRID_RES)
) %>%
  mutate(lon = round(lon, 1), lat = round(lat, 1)) %>%
  filter(between(lat, LAT_RANGE[1], LAT_RANGE[2]), between(lon, LON_RANGE[1], LON_RANGE[2])) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE)

sf_use_s2(FALSE)
county_cells <- st_join(grid_pts, analyzed, join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  distinct(GEOID, lat, lon)

missing <- setdiff(analyzed$GEOID, county_cells$GEOID)
if (length(missing) > 0) {
  cen <- suppressWarnings(st_centroid(analyzed %>% filter(GEOID %in% missing)))
  xy  <- st_coordinates(cen)
  county_cells <- bind_rows(county_cells,
                            tibble(GEOID = cen$GEOID, lat = snap(xy[, 2]), lon = snap(xy[, 1])))
}
message("County cells: ", nrow(county_cells), " cells in ", n_distinct(county_cells$GEOID),
        " counties (", length(missing), " small counties used the centroid cell).")

# ---- 2. Sensor cells (same sensor-to-county join as script 04) ----
sensor_cells <- wbgt_clean %>%
  distinct(Id, Latitude, Longitude) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) %>%
  st_join(counties_sf %>% st_transform(4326) %>% select(GEOID), join = st_intersects, left = FALSE) %>%
  st_drop_geometry() %>%
  distinct(Id, .keep_all = TRUE) %>%
  filter(GEOID %in% master_table$GEOID) %>%
  transmute(Id, GEOID, sensor_lat = Latitude, sensor_lon = Longitude,
            lat = snap(Latitude), lon = snap(Longitude))
message("Sensor cells: ", nrow(sensor_cells), " sensors in ",
        n_distinct(sensor_cells$GEOID), " counties, ",
        nrow(distinct(sensor_cells, lat, lon)), " distinct cells.")

write_csv(county_cells, here("outputs", "era5land_cells_county.csv"))
write_csv(sensor_cells, here("outputs", "era5land_cells_sensor.csv"))
message("Saved outputs/era5land_cells_county.csv and outputs/era5land_cells_sensor.csv")

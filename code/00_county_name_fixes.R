# ============================================================
# 00_county_name_fixes.R
# Purpose: Match rows of data/data_centers_by_county.csv (Cleanview export,
#          March 2026) to Census county GEOIDs. Sourced by scripts 04 and 05.
#
# Matching on county name alone drops 19 rows (typos, "Parish"/"County"
# suffixes, independent cities; 6,580 planned MW) and double-counts two rows
# whose names match both a county and an independent city (Baltimore, MD and
# Fairfax, VA). The overrides below handle both cases. In the Cleanview file, "Baltimore" and "Fairfax" are the counties
# (independent cities are listed separately).
# ============================================================

DC_COUNTY_OVERRIDES <- tibble::tribble(
  ~county,                         ~state, ~GEOID_override,
  "Richland Parish",               "LA",   "22083",  # Richland Parish, LA
  "West Feliciana Parish",         "LA",   "22125",
  "Caddo Parish / Bossier Parish", "LA",   "22017",  # assigned to Caddo (0 MW)
  "Dona Ana",                      "NM",   "35013",  # Doña Ana
  "Genese",                        "NY",   "36037",  # Genesee
  "Richmond (City)",               "VA",   "51760",
  "Whiefield",                     "GA",   "13313",  # Whitfield
  "Salt Lake County",              "UT",   "49035",
  "Miami Dade",                    "FL",   "12086",
  "New Kent",                      "KS",   "51127",  # New Kent, VA (state miscoded)
  "Hannepin",                      "MN",   "27053",  # Hennepin
  "St Louis (City)",               "MO",   "29510",
  "David\\son",                    "TN",   "47037",  # Davidson
  "Summer",                        "TN",   "47165",  # Sumner
  "Harrisonburg City",             "VA",   "51660",
  "Norfolk City",                  "VA",   "51710",
  "Norfolk (City)",                "VA",   "51710",
  "Portsmouth (city)",             "VA",   "51740",
  "Virginia Beach City",           "VA",   "51810",
  "Baltimore",                     "MD",   "24005",  # Baltimore County (not city 24510)
  "Fairfax",                       "VA",   "51059"   # Fairfax County (not city 51600)
)

match_dc_to_counties <- function(data_centers, counties_sf) {
  state_lookup <- tibble::tibble(
    state      = c(state.abb, "DC"),
    STATE_NAME = c(state.name, "District of Columbia")
  )
  county_names <- counties_sf %>%
    sf::st_drop_geometry() %>%
    dplyr::select(GEOID_name = GEOID, county = NAME, STATE_NAME)

  out <- data_centers %>%
    dplyr::mutate(.row = dplyr::row_number()) %>%
    dplyr::left_join(state_lookup, by = "state") %>%
    dplyr::left_join(DC_COUNTY_OVERRIDES, by = c("county", "state")) %>%
    dplyr::left_join(county_names, by = c("county", "STATE_NAME"),
                     relationship = "many-to-many") %>%
    dplyr::mutate(GEOID = dplyr::coalesce(GEOID_override, GEOID_name)) %>%
    dplyr::distinct(.row, .keep_all = TRUE) %>%   # one GEOID per input row
    dplyr::select(-.row, -GEOID_override, -GEOID_name) %>%
    dplyr::rename(NAME = county)

  stopifnot(nrow(out) == nrow(data_centers))
  out
}

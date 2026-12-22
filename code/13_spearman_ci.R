# =========================================================
# 13_spearman_ci.R
# 95% confidence intervals for the main Spearman correlations in the
# Results. Reads the coefficients written by scripts 04 and 12, so run
# it after those.
# Inputs:  outputs/tables/capacity_correlations.csv,
#          outputs/tables/acclimatized_threshold_summary.csv,
#          outputs/tables/shkembi_soc47_comparison_summary.csv
# Output:  outputs/tables/spearman_ci.csv
# ============================================================

library(dplyr)
library(readr)
library(here)

# Fisher z interval for a Spearman coefficient, with the Bonett-Wright
# standard error sqrt((1 + rho^2 / 2) / (n - 3)).
rho_ci <- function(rho, n, level = 0.95) {
  se <- sqrt((1 + rho^2 / 2) / (n - 3))
  z  <- qnorm(1 - (1 - level) / 2)
  tanh(atanh(rho) + c(-1, 1) * z * se)
}

tab <- function(f) read_csv(here("outputs", "tables", f), show_col_types = FALSE)

cap   <- tab("capacity_correlations.csv")
accl  <- tab("acclimatized_threshold_summary.csv")
shk   <- tab("shkembi_soc47_comparison_summary.csv")

n_counties <- cap$estimate[cap$test == "Counties analyzed"]

rhos <- tibble(
  correlation = c("WBGT days >= 77F vs planned MW",
                  "WBGT burden vs planned MW",
                  "Burden ranking, 82.4F vs 77F",
                  "Sensor WBGT rate vs Shkembi et al. 2010-2019 rate"),
  rho = c(cap$estimate[cap$test == "Spearman rho: WBGT days >= 77F vs planned MW"],
          cap$estimate[cap$test == "Spearman rho: WBGT burden vs planned MW"],
          accl$spearman_burden_rank_vs_77[grepl("82.4", accl$limit)],
          as.numeric(shk$value[grepl("^Spearman rho", shk$measure)]))
)
stopifnot(nrow(rhos) == 4, !anyNA(rhos$rho))

out <- rhos %>%
  rowwise() %>%
  mutate(n = n_counties,
         ci_low  = rho_ci(rho, n)[1],
         ci_high = rho_ci(rho, n)[2]) %>%
  ungroup()

print(out %>% mutate(across(c(rho, ci_low, ci_high), ~ round(.x, 2))))
write_csv(out, here("outputs", "tables", "spearman_ci.csv"))

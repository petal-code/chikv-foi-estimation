library(tidyverse)
library(sf)

source("R/constants.R")
source("R/draws.R")
source("R/data_population.R")

results               <- readRDS("results/chikv_results.rds")
results_full_surveil  <- readRDS("results/chikv_national_full_surveil.rds")
anchor_draws          <- readRDS("results/chikv_anchor_draws.rds")
national_draws        <- readRDS("results/chikv_national_draws_surveil.rds")

overlap_check <- intersect(names(results_full_surveil), names(results))
if (length(overlap_check) > 0) {
  stop(length(overlap_check), " municipalities found in both results sets")
}

results_merged_surveil <- c(results, results_full_surveil)
cat("results_merged_surveil municipalities:", length(results_merged_surveil), "\n\n")

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_muni_total <- build_pop_muni_total(pop_raw)

all_munis_full <- pop_muni_total %>% select(co_municipio)

draws_list <- c(anchor_draws, national_draws)
stopifnot(setequal(names(draws_list), names(results_merged_surveil)))

cat("Draws per municipality:", draws_count_summary(draws_list), "\n")
draws_list <- harmonise_draws(draws_list)

muni_summary <- municipality_summary_draws(
  draws_list,
  pop_muni_total$pop_total[match(as.integer(names(draws_list)),
                                 pop_muni_total$co_municipio)]
)
stopifnot(!anyNA(muni_summary))

# Municipalities never fitted are fully susceptible, with no uncertainty.
sero_final_full <- all_munis_full %>%
  left_join(pop_muni_total, by = "co_municipio") %>%
  left_join(muni_summary,   by = "co_municipio") %>%
  mutate(
    across(starts_with("seroprevalence_final"),  ~ replace_na(.x, 0)),
    across(starts_with("susceptible_population"), ~ coalesce(.x, pop_total))
  )

cat("Total municipalities:", nrow(sero_final_full), "\n")
cat("  - fit (case data available):", n_distinct(names(results_merged_surveil)), "\n")
cat("  - no cases (FOI = 0):",
    sum(!(sero_final_full$co_municipio %in% as.integer(names(draws_list)))),
    "\n\n")

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  st_drop_geometry() %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  select(co_municipio, name_muni)

suscept_muni_export <- sero_final_full %>%
  left_join(muni_geo, by = "co_municipio") %>%
  filter(!is.na(pop_total)) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  transmute(
    co_municipio,
    municipality_name         = name_muni,
    state                     = abbrev_state,
    region,
    population_2015           = round(pop_total),
    seroprevalence_final      = round(seroprevalence_final, 4),
    seroprevalence_final_lo   = round(seroprevalence_final_lo, 4),
    seroprevalence_final_hi   = round(seroprevalence_final_hi, 4),
    susceptible_population    = round(susceptible_population),
    susceptible_population_lo = round(susceptible_population_lo),
    susceptible_population_hi = round(susceptible_population_hi)
  ) %>%
  arrange(co_municipio)

cat("Susceptible population summed over the column:",
    format(sum(suscept_muni_export$susceptible_population), big.mark = ","),
    "- must match the national mean in 41_aggregate_susceptible.R\n")

cat("Rows exported:", nrow(suscept_muni_export), "\n")
cat("Missing region:", sum(is.na(suscept_muni_export$region)), "\n\n")

dir.create("results", showWarnings = FALSE)
write_csv(suscept_muni_export, "results/susceptible_population_municipality_surveil.csv")
cat("Saved to results/susceptible_population_municipality_surveil.csv\n")

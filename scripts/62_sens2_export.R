library(tidyverse)
library(sf)

source("R/constants.R")
source("R/draws.R")
source("R/data_population.R")

results               <- readRDS("results/chikv_results.rds")
results_full_cohort8  <- readRDS("results/chikv_national_full_cohort8.rds")
anchor_draws          <- readRDS("results/chikv_anchor_draws.rds")
national_draws        <- readRDS("results/chikv_national_draws_cohort8.rds")

results_cohort8_only <- results[as.character(cohort8_muni_codes)]

overlap_check <- intersect(names(results_full_cohort8), names(results_cohort8_only))
if (length(overlap_check) > 0) {
  stop(length(overlap_check), " municipalities found in both results sets")
}

results_merged_cohort8 <- c(results_cohort8_only, results_full_cohort8)
cat("results_merged_cohort8 municipalities:", length(results_merged_cohort8), "\n\n")

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_muni_total <- build_pop_muni_total(pop_raw)

all_munis_full <- pop_muni_total %>% select(co_municipio)

draws_list <- c(anchor_draws[intersect(as.character(cohort8_muni_codes),
                                       names(anchor_draws))],
                national_draws)
stopifnot(setequal(names(draws_list), names(results_merged_cohort8)))

cat("Draws per municipality:", draws_count_summary(draws_list), "\n")
draws_list <- harmonise_draws(draws_list)

muni_summary <- municipality_summary_draws(
  draws_list,
  pop_muni_total$pop_total[match(as.integer(names(draws_list)),
                                 pop_muni_total$co_municipio)]
)
stopifnot(!anyNA(muni_summary))

# Municipalities never fitted are fully susceptible, with no uncertainty.
# The flag has to be set before the columns are filled, because afterwards a
# structural zero is indistinguishable from an estimate of zero.
sero_final_full <- all_munis_full %>%
  left_join(pop_muni_total, by = "co_municipio") %>%
  left_join(muni_summary,   by = "co_municipio") %>%
  mutate(
    fitted = co_municipio %in% as.integer(names(draws_list)),
    across(starts_with("seroprevalence_final"),  ~ replace_na(.x, 0)),
    across(starts_with("susceptible_population"), ~ coalesce(.x, pop_total))
  )

cat("Total municipalities:", nrow(sero_final_full), "\n")
cat("  - fit (case data available):", n_distinct(names(results_merged_cohort8)), "\n")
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
    municipality_name           = name_muni,
    state                       = abbrev_state,
    region,
    population_2015             = round(pop_total),
    fitted,
    seroprevalence_final        = round(seroprevalence_final, 4),
    seroprevalence_final_lo     = round(seroprevalence_final_lo, 4),
    seroprevalence_final_hi     = round(seroprevalence_final_hi, 4),
    seroprevalence_final_lo95   = round(seroprevalence_final_lo95, 4),
    seroprevalence_final_hi95   = round(seroprevalence_final_hi95, 4),
    susceptible_population      = round(susceptible_population),
    susceptible_population_lo   = round(susceptible_population_lo),
    susceptible_population_hi   = round(susceptible_population_hi),
    susceptible_population_lo95 = round(susceptible_population_lo95),
    susceptible_population_hi95 = round(susceptible_population_hi95)
  ) %>%
  arrange(co_municipio)

big <- function(x) format(round(sum(x)), big.mark = ",")
cat("Municipalities fitted:", sum(suscept_muni_export$fitted),
    "| not fitted, held at fully susceptible:", sum(!suscept_muni_export$fitted), "\n")
cat("Susceptible population summed over the column:",
    big(suscept_muni_export$susceptible_population),
    "- must match the national mean in 41_aggregate_susceptible.R\n")
cat("  90% bounds summed:", big(suscept_muni_export$susceptible_population_lo),
    "to", big(suscept_muni_export$susceptible_population_hi), "\n")
cat("  95% bounds summed:", big(suscept_muni_export$susceptible_population_lo95),
    "to", big(suscept_muni_export$susceptible_population_hi95),
    "- must match the interval 41 reports\n")

cat("Rows exported:", nrow(suscept_muni_export), "\n")
cat("Missing region:", sum(is.na(suscept_muni_export$region)), "\n\n")

dir.create("results", showWarnings = FALSE)
write_csv(suscept_muni_export, "results/susceptible_population_municipality_cohort8.csv")
cat("Saved to results/susceptible_population_municipality_cohort8.csv\n")

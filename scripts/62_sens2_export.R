library(tidyverse)
library(sf)

years <- 2015:2025

results               <- readRDS("results/chikv_results.rds")
results_full_cohort8  <- readRDS("results/chikv_national_full_cohort8.rds")

cohort_muni_codes <- c(310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340)

results_cohort8_only <- results[as.character(cohort_muni_codes)]

overlap_check <- intersect(names(results_full_cohort8), names(results_cohort8_only))
if (length(overlap_check) > 0) {
  stop(length(overlap_check), " municipalities found in both results sets")
}

results_merged_cohort8 <- c(results_cohort8_only, results_full_cohort8)
cat("results_merged_cohort8 municipalities:", length(results_merged_cohort8), "\n\n")

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_muni_total <- pop_raw %>%
  filter(year == 2015, age_group != "Total") %>%
  mutate(co_municipio = as.integer(code_muni)) %>%
  group_by(co_municipio) %>%
  summarise(pop_total = sum(pop, na.rm = TRUE), .groups = "drop")

all_munis_full <- pop_muni_total %>% select(co_municipio)

sero_final_full <- all_munis_full %>%
  left_join(
    map_dfr(results_merged_cohort8, function(res) {
      res$lambda %>%
        arrange(year) %>%
        mutate(
          cum_foi_mean = cumsum(mean),
          cum_foi_q5   = cumsum(q5),
          cum_foi_q95  = cumsum(q95)
        ) %>%
        filter(year == max(years)) %>%
        transmute(co_municipio, cum_foi_mean, cum_foi_q5, cum_foi_q95)
    }),
    by = "co_municipio"
  ) %>%
  mutate(
    cum_foi_mean = replace_na(cum_foi_mean, 0),
    cum_foi_q5   = replace_na(cum_foi_q5, 0),
    cum_foi_q95  = replace_na(cum_foi_q95, 0)
  )

cat("Total municipalities:", nrow(sero_final_full), "\n")
cat("  - fit (case data available):", n_distinct(names(results_merged_cohort8)), "\n")
cat("  - no cases (FOI = 0):", sum(sero_final_full$cum_foi_mean == 0 &
                                     !(sero_final_full$co_municipio %in% as.integer(names(results_merged_cohort8)))),
    "\n\n")

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  st_drop_geometry() %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  select(co_municipio, name_muni)

uf_map <- tibble(
  uf_code = c(11,12,13,14,15,16,17,
              21,22,23,24,25,26,27,28,29,
              31,32,33,35,
              41,42,43,
              50,51,52,53),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF")
)

region_map <- tibble(
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF"),
  region = c(rep("North",        7),
             rep("Northeast",    9),
             rep("Southeast",    4),
             rep("South",        3),
             rep("Central-West", 4))
)

suscept_muni_export <- sero_final_full %>%
  left_join(pop_muni_total, by = "co_municipio") %>%
  left_join(muni_geo,       by = "co_municipio") %>%
  filter(!is.na(pop_total)) %>%
  mutate(
    seroprevalence_final       = 1 - exp(-cum_foi_mean),
    seroprevalence_final_lo    = 1 - exp(-cum_foi_q5),
    seroprevalence_final_hi    = 1 - exp(-cum_foi_q95),
    susceptible_population      = pop_total * exp(-cum_foi_mean),
    susceptible_population_lo   = pop_total * exp(-cum_foi_q95),
    susceptible_population_hi   = pop_total * exp(-cum_foi_q5)
  ) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  transmute(
    co_municipio,
    municipality_name        = name_muni,
    state                    = abbrev_state,
    region,
    population_2015           = round(pop_total),
    seroprevalence_final       = round(seroprevalence_final, 4),
    seroprevalence_final_lo    = round(seroprevalence_final_lo, 4),
    seroprevalence_final_hi    = round(seroprevalence_final_hi, 4),
    susceptible_population    = round(susceptible_population),
    susceptible_population_lo = round(susceptible_population_lo),
    susceptible_population_hi = round(susceptible_population_hi)
  ) %>%
  arrange(co_municipio)

cat("Rows exported:", nrow(suscept_muni_export), "\n")
cat("Missing region:", sum(is.na(suscept_muni_export$region)), "\n\n")

dir.create("results", showWarnings = FALSE)
write_csv(suscept_muni_export, "results/susceptible_population_municipality_cohort8.csv")
cat("Saved to results/susceptible_population_municipality_cohort8.csv\n")
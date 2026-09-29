library(tidyverse)
library(patchwork)

source("R/constants.R")
source("R/supplementary.R")
source("R/draws.R")
source("R/data_population.R")

load("data/cohort/Brazil_CHIKV serology survey_Nov 2023.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2024.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2025.RData")
load("data/cohort/Brazil_CHIKV serology survey_Cuiabá.RData")

parse_sero_df <- function(df, municipality, survey_year) {
  df <- df %>% rename_with(~ gsub("CHKG[-.]1_", "CHKG1_", .x))
  df %>%
    transmute(
      region      = municipality,
      survey_year = survey_year,
      age_int     = as.integer(floor(
        as.numeric(difftime(as.Date(DONATION_DATE),
                            as.Date(BIRTH_DATE),
                            units = "days")) / 365.25
      )),
      sero_pos = as.integer(CHKG1_INTERPRETATION == "Positivo")
    ) %>%
    filter(!is.na(age_int), !is.na(sero_pos), age_int >= 0)
}

parse_sero_cuiaba <- function(df, survey_year) {
  df %>%
    filter(interpretacao %in% c(0, 1)) %>%
    transmute(
      region      = "Cuiabá",
      survey_year = survey_year,
      age_int     = as.integer(idade),
      sero_pos    = as.integer(interpretacao == 1)
    ) %>%
    filter(!is.na(age_int), !is.na(sero_pos), age_int >= 0)
}

survey_years <- c(2023, 2024, 2025)

sero_individual <- bind_rows(
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Nov23")), .x, 2023)),
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun24")), .x, 2024)),
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun25")), .x, 2025)),
  parse_sero_cuiaba(df_Cuiabá_2024, 2024),
  parse_sero_cuiaba(df_Cuiabá_2025, 2025)
) %>%
  left_join(cohort_muni_info %>% select(region_label, co_municipio),
            by = c("region" = "region_label"))

sero_a_binned <- sero_individual %>%
  mutate(
    age_grp = cut(age_int,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  filter(!is.na(age_grp)) %>%
  group_by(co_municipio, survey_year, age_grp) %>%
  summarise(pos = sum(sero_pos), tested = n(), .groups = "drop")

ref_serodata_raw <- read_csv("data/ref_serodata.csv",
                             locale = locale(encoding = "UTF-8")) %>%
  mutate(co_municipio = as.integer(co_municipio),
         age_lo       = as.integer(round(age_lo)),
         age_hi       = as.integer(round(age_hi)))

lit_sero <- ref_serodata_raw %>%
  mutate(co_municipio = if_else(co_municipio == 355030L &
                                  grepl("Sebasti", Municipality),
                                355250L, co_municipio)) %>%
  mutate(
    age_lo = case_when(is.na(age_lo) | (age_lo == 0L & age_hi == 0L) ~ 5L,
                       TRUE ~ age_lo),
    age_hi = case_when(is.na(age_hi) | age_hi == 0L ~ 49L,
                       TRUE ~ age_hi)
  ) %>%
  mutate(survey_yr = as.integer(round(year_model)),
         age_hi    = pmin(age_hi, 80L)) %>%
  filter(!is.na(co_municipio), !is.na(pos), !is.na(tested),
         tested > 0, pos <= tested, age_lo <= age_hi, age_lo >= 0,
         survey_yr >= year_start, survey_yr <= max(years)) %>%
  select(-any_of("Municipality")) %>%
  left_join(unified_muni_info, by = "co_municipio") %>%
  filter(!is.na(Municipality)) %>%
  group_by(co_municipio, Municipality, survey_yr) %>%
  summarise(pos = sum(pos), tested = sum(tested),
            age_lo = min(age_lo), age_hi = max(age_hi),
            .groups = "drop")

results <- readRDS("results/chikv_results.rds")

lambda_all        <- map_dfr(results, ~ .x$lambda)
rho_all           <- map_dfr(results, ~ .x$rho)
rho_hosp_all      <- map_dfr(results, ~ .x$rho_hosp)
rho_death_all     <- map_dfr(results, ~ .x$rho_death)
pi_pop_all        <- map_dfr(results, ~ .x$pi_pop)
cases_pred_all    <- map_dfr(results, ~ .x$cases_pred)
cases_obs_all     <- map_dfr(results, ~ .x$cases_obs)
hosp_pred_all     <- map_dfr(results, ~ .x$hosp_pred)
hosp_obs_all      <- map_dfr(results, ~ .x$hosp_obs)
death_pred_all    <- map_dfr(results, ~ .x$death_pred)
death_obs_all     <- map_dfr(results, ~ .x$death_obs)
cases_cum_age_all <- map_dfr(results, ~ .x$cases_cum_age)
hosp_cum_age_all  <- map_dfr(results, ~ .x$hosp_cum_age)
death_cum_age_all <- map_dfr(results, ~ .x$death_cum_age)
cases_obs_age_all <- map_dfr(results, ~ .x$cases_obs_age)
hosp_obs_age_all  <- map_dfr(results, ~ .x$hosp_obs_age)
death_obs_age_all <- map_dfr(results, ~ .x$death_obs_age)
sero_a_pred_all   <- map_dfr(results, ~ .x$sero_a_pred)
target_munis      <- as.integer(names(results))

cat("Convergence summary:\n")
walk2(results, names(results), function(res, name) {
  cat(" ", res$lambda$Municipality[1],
      "| max Rhat lambda:", round(max(res$lambda$rhat, na.rm = TRUE), 3),
      "| Sero-A:", res$has_sero_a,
      "| Sero-B:", res$has_sero_b, "\n")
})

survey_colors <- c("2023" = "#A1D99B", "2024" = "#41AB5D", "2025" = "#00441B")

color_case  <- "#4575B4"
color_hosp  <- "#6A3D9A"
color_death <- "#000000"
color_sero  <- "#1B9E77"

theme_strip <- theme_bw(base_size = fig_base_size) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

p_case_ppc <- ggplot() +
  geom_ribbon(data = cases_pred_all,
              aes(x = year, ymin = `pred_q2.5`, ymax = `pred_q97.5`),
              fill = color_case, alpha = 0.25) +
  geom_line(data = cases_pred_all,
            aes(x = year, y = pred_median),
            color = color_case, linewidth = 0.7) +
  geom_point(data = cases_obs_all,
             aes(x = year, y = incidence),
             color = "black", size = 1.0) +
  scale_x_continuous(breaks = c(2015, 2020, 2025)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Cases per 100,000") +
  theme_strip

p_hosp_ppc <- ggplot() +
  geom_ribbon(data = hosp_pred_all,
              aes(x = year, ymin = `pred_q2.5`, ymax = `pred_q97.5`),
              fill = color_hosp, alpha = 0.25) +
  geom_line(data = hosp_pred_all,
            aes(x = year, y = pred_median),
            color = color_hosp, linewidth = 0.7) +
  geom_point(data = hosp_obs_all,
             aes(x = year, y = hosp_inc),
             color = "black", size = 1.0) +
  scale_x_continuous(breaks = c(2015, 2020, 2025)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Hospitalizations per 100,000") +
  theme_strip

p_death_ppc <- ggplot() +
  geom_ribbon(data = death_pred_all,
              aes(x = year, ymin = `pred_q2.5`, ymax = `pred_q97.5`),
              fill = color_death, alpha = 0.25) +
  geom_line(data = death_pred_all,
            aes(x = year, y = pred_median),
            color = color_death, linewidth = 0.7) +
  geom_point(data = death_obs_all,
             aes(x = year, y = death_inc),
             color = "black", size = 1.0) +
  scale_x_continuous(breaks = c(2015, 2020, 2025)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Deaths per 100,000") +
  theme_strip

p_foi <- lambda_all %>%
  ggplot(aes(x = year, y = median, ymin = `q2.5`, ymax = `q97.5`)) +
  geom_ribbon(fill = "#D73027", alpha = 0.2) +
  geom_line(color = "#D73027", linewidth = 0.7) +
  scale_x_continuous(breaks = c(2015, 2020, 2025)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::number_format(accuracy = 0.001)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Force of infection (FOI)") +
  theme_strip

p_rho <- rho_all %>%
  ggplot(aes(x = year, y = median, ymin = `q2.5`, ymax = `q97.5`)) +
  geom_ribbon(fill = color_case, alpha = 0.2) +
  geom_line(color = color_case, linewidth = 0.7) +
  scale_x_continuous(breaks = c(2015, 2020, 2025)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::number_format(accuracy = 0.01)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Case underreporting factor") +
  theme_strip

p_rho_hosp <- rho_hosp_all %>%
  ggplot(aes(x = Municipality, y = median, ymin = `q2.5`, ymax = `q97.5`)) +
  geom_pointrange(color = color_hosp, size = 0.6) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::number_format(accuracy = 0.001)) +
  labs(x = NULL, y = "Hospitalization underreporting factor") +
  theme_bw(base_size = fig_base_size) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1))

p_rho_death <- rho_death_all %>%
  ggplot(aes(x = Municipality, y = median, ymin = `q2.5`, ymax = `q97.5`)) +
  geom_pointrange(color = color_death, size = 0.6) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::number_format(accuracy = 0.0001)) +
  labs(x = NULL, y = "Death underreporting factor") +
  theme_bw(base_size = fig_base_size) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1))

sero_type_colors <- c("Sero-A (blood donor)" = "#3F007D",
                      "Sero-B (literature)"  = "#D73027")

sero_obs_a <- sero_a_binned %>%
  filter(co_municipio %in% target_munis) %>%
  group_by(co_municipio, survey_year) %>%
  summarise(obs_prev = sum(pos) / sum(tested), .groups = "drop") %>%
  left_join(cohort_muni_info %>% select(co_municipio, Municipality),
            by = "co_municipio") %>%
  mutate(sero_type = "Sero-A (blood donor)")

sero_obs_b <- lit_sero %>%
  filter(co_municipio %in% target_munis) %>%
  mutate(obs_prev = pos / tested, survey_year = survey_yr) %>%
  select(co_municipio, Municipality, survey_year, obs_prev) %>%
  mutate(sero_type = "Sero-B (literature)")

sero_obs_target <- bind_rows(sero_obs_a, sero_obs_b)

p_sero_pop <- ggplot() +
  geom_ribbon(data = pi_pop_all,
              aes(x = year, ymin = `q2.5`, ymax = `q97.5`),
              fill = color_sero, alpha = 0.25) +
  geom_line(data = pi_pop_all,
            aes(x = year, y = median),
            color = color_sero, linewidth = 0.7) +
  geom_point(data = sero_obs_target,
             aes(x = survey_year, y = obs_prev, color = sero_type),
             size = 2.0) +
  scale_color_manual(values = sero_type_colors, name = NULL) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(limits = c(0, 1),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Seroprevalence") +
  theme_strip +
  theme(legend.position = "none")

sero_a_obs_age <- sero_a_binned %>%
  filter(co_municipio %in% target_munis) %>%
  mutate(obs_prev    = pos / tested,
         age_grp     = factor(age_grp, levels = age_labels),
         survey_year = factor(survey_year)) %>%
  left_join(cohort_muni_info %>% select(co_municipio, Municipality),
            by = "co_municipio")

p_sero_a_age <- ggplot() +
  geom_ribbon(data = sero_a_pred_all %>%
                mutate(survey_year = factor(survey_year)),
              aes(x = age_grp, ymin = `pred_prev_q2.5`, ymax = `pred_prev_q97.5`,
                  fill = survey_year, group = survey_year),
              alpha = 0.2) +
  geom_line(data = sero_a_pred_all %>%
              mutate(survey_year = factor(survey_year)),
            aes(x = age_grp, y = pred_prev_median,
                color = survey_year, group = survey_year),
            linewidth = 0.7) +
  geom_point(data = sero_a_obs_age,
             aes(x = age_grp, y = obs_prev,
                 color = survey_year, group = survey_year),
             size = 2.0, shape = 16) +
  scale_color_manual(values = survey_colors, name = "Survey year") +
  scale_fill_manual(values  = survey_colors, name = "Survey year") +
  scale_x_discrete(breaks = age_labels[c(1, 5, 9, 13, 17)]) +
  scale_y_continuous(limits = c(0, 1),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ Municipality, ncol = 4) +
  labs(x = "Age group", y = "Seroprevalence") +
  theme_bw(base_size = fig_base_size) +
  theme(panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0),
        axis.text.x        = element_text(angle = 45, hjust = 1),
        legend.position    = "bottom")

p_case_age_cum <- ggplot() +
  geom_col(data = cases_obs_age_all,
           aes(x = age_grp, y = obs_cases),
           fill = color_case, alpha = 0.5, width = 0.8) +
  geom_ribbon(data = cases_cum_age_all,
              aes(x = age_grp, ymin = `q2.5`, ymax = `q97.5`, group = 1),
              fill = color_case, alpha = 0.3) +
  geom_line(data = cases_cum_age_all,
            aes(x = age_grp, y = median, group = 1),
            color = color_case, linewidth = 0.8) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = "Age group", y = "Cumulative cases (2015–2025)") +
  theme_strip +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

p_hosp_age_cum <- ggplot() +
  geom_col(data = hosp_obs_age_all,
           aes(x = age_grp, y = obs_hosp),
           fill = color_hosp, alpha = 0.5, width = 0.8) +
  geom_ribbon(data = hosp_cum_age_all,
              aes(x = age_grp, ymin = `q2.5`, ymax = `q97.5`, group = 1),
              fill = color_hosp, alpha = 0.3) +
  geom_line(data = hosp_cum_age_all,
            aes(x = age_grp, y = median, group = 1),
            color = color_hosp, linewidth = 0.8) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = "Age group", y = "Cumulative hospitalizations (2017–2025)") +
  theme_strip +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

p_death_age_cum <- ggplot() +
  geom_col(data = death_obs_age_all,
           aes(x = age_grp, y = obs_death),
           fill = color_death, alpha = 0.5, width = 0.8) +
  geom_ribbon(data = death_cum_age_all,
              aes(x = age_grp, ymin = `q2.5`, ymax = `q97.5`, group = 1),
              fill = color_death, alpha = 0.3) +
  geom_line(data = death_cum_age_all,
            aes(x = age_grp, y = median, group = 1),
            color = color_death, linewidth = 0.8) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = "Age group", y = "Cumulative deaths (2015–2025)") +
  theme_strip +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

anchor_draws <- readRDS("results/chikv_anchor_draws.rds")
pop_muni_total <- build_pop_muni_total(readRDS("data/pop/pop_all_raw_datasus.rds"))

anchor_codes <- names(results)
reporting_frac_cum <- reported_fraction_summary(
    anchor_draws,
    pop_total = pop_muni_total$pop_total[match(as.integer(anchor_codes),
                                               pop_muni_total$co_municipio)],
    obs_cases = vapply(anchor_codes,
                       function(mc) sum(results[[mc]]$cases_obs$obs_cases),
                       numeric(1)),
    muni_codes = anchor_codes) %>%
  mutate(Municipality = vapply(anchor_codes,
                               function(mc) results[[mc]]$lambda$Municipality[1],
                               character(1)))

p_rep_frac_cum <- reporting_frac_cum %>%
  ggplot(aes(x = Municipality, y = rep_frac,
             ymin = rep_frac_lo, ymax = rep_frac_hi)) +
  geom_pointrange(color = color_case, size = 0.6) +
  scale_y_continuous(
    limits = c(0, NA),
    labels = scales::number_format(accuracy = 0.01)
  ) +
  labs(x = NULL, y = "[Total cases] / [Total true infections]") +
  theme_bw(base_size = fig_base_size) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1)
  )

dir.create("figures/C2", showWarnings = FALSE, recursive = TRUE)

# ── Supplementary figures ───────────────────────────────────────────

cat("\nSupplementary figures:\n")

save_supp(1,  p_case_ppc,      width = 11, height = 8,   tag = FALSE)
save_supp(2,  p_hosp_ppc,      width = 11, height = 8,   tag = FALSE)
save_supp(3,  p_death_ppc,     width = 11, height = 8,   tag = FALSE)
save_supp(4,  p_case_age_cum,  width = 11, height = 8,   tag = FALSE)
save_supp(5,  p_hosp_age_cum,  width = 11, height = 8,   tag = FALSE)
save_supp(6,  p_death_age_cum, width = 11, height = 8,   tag = FALSE)
save_supp(7,  p_sero_pop,      width = 11, height = 8,   tag = FALSE)
save_supp(8,  p_sero_a_age,    width = 11, height = 8,   tag = FALSE)
save_supp(9,  p_foi,           width = 11, height = 8,   tag = FALSE)
save_supp(10, p_rho / (p_rho_hosp | p_rho_death) +
              plot_layout(heights = c(2, 1)),
          width = 11, height = 12)
save_supp(11, p_rep_frac_cum,  width = 7,  height = 4.5, tag = FALSE)

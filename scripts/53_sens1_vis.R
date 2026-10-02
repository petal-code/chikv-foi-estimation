library(tidyverse)
library(scales)
library(sf)
library(viridis)
library(gganimate)
library(gifski)
library(patchwork)

source("R/constants.R")
source("R/plotting.R")
source("R/supplementary.R")
source("R/draws.R")
source("R/data_population.R")
source("R/data_gal.R")
source("R/data_sinan.R")
source("R/age_multipliers.R")

results_full_surveil <- readRDS("results/chikv_national_full_surveil.rds")
prior_tbl             <- readRDS("results/prior_rho_surveil.rds")
stopifnot(all(c("prior_rho_median", "prior_rho_hosp_median",
                "prior_rho_death_median") %in% names(prior_tbl)))

results     <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

overlap_check <- intersect(names(results_full_surveil), names(results))
if (length(overlap_check) > 0) {
  stop(length(overlap_check), " municipalities found in both results_full_surveil and results")
}
cat("Sanity check passed: results_full_surveil excludes all",
    length(fitted_muni_codes), "gold-standard municipalities\n\n")

results_merged_surveil <- c(results, results_full_surveil)
draws_full_surveil   <- readRDS("results/chikv_national_draws_surveil.rds")
draws_merged_surveil <- c(readRDS("results/chikv_anchor_draws.rds"),
                          draws_full_surveil)
stopifnot(setequal(names(draws_merged_surveil), names(results_merged_surveil)))
cat("results_merged_surveil municipalities:", length(results_merged_surveil), "\n\n")

valid_years <- years[years >= 2017]

# Inputs for the calibration panel's predictive interval, which is rebuilt from
# the parameter draws rather than averaged across the per-year intervals. The
# age profiles and the initial susceptible counts are assembled exactly as
# R/stan_data.R assembles them for the fit.
pop_raw  <- readRDS(pop_path)
age_mult <- build_age_multipliers(load_df_gal(), load_df_national(),
                                  build_pop_national_age(pop_raw))
stopifnot(length(age_mult$q) == A_age, length(age_mult$h) == A_age,
          length(age_mult$d) == A_age,
          identical(names(age_mult$q), age_labels))

pop_age <- build_pop_muni_age(pop_raw) %>%
  mutate(a = match(as.character(age_grp), age_labels)) %>%
  filter(!is.na(a))
muni_ids   <- sort(unique(pop_age$co_municipio))
n_init_mat <- matrix(0, nrow = length(muni_ids), ncol = A_age,
                     dimnames = list(as.character(muni_ids), age_labels))
n_init_mat[cbind(match(pop_age$co_municipio, muni_ids), pop_age$a)] <- pop_age$pop
# build_stan_data floors the initial susceptible count at one
n_init_mat <- pmax(n_init_mat, 1)

# ══════════════════════════════════════════════════════════════════
# Calibration plot
# ══════════════════════════════════════════════════════════════════

# rpois is drawn for the predictive, so the stream is fixed once for the pass.
set.seed(42)

plot_df <- map_dfr(results_full_surveil, function(res) {
  mc <- res$cases_obs$co_municipio[1]

  N_total <- res$cases_obs %>%
    filter(obs_cases > 0) %>%
    summarise(N = mean(obs_cases / incidence * 1e5)) %>%
    pull(N)

  n_init <- n_init_mat[as.character(mc), ]
  # the observed incidence was stored against this denominator; if the two
  # disagree the predicted and observed axes are on different scales
  stopifnot(abs(sum(n_init) - N_total) < 1)

  bind_cols(
    tibble(
      co_municipio      = mc,
      obs_per100k       = sum(res$cases_obs$obs_cases)   / N_total * 1e5 /
                            length(years),
      obs_hosp_per100k  = sum(res$hosp_obs$obs_hosp)     / N_total * 1e5 /
                            length(valid_years),
      obs_death_per100k = sum(res$death_obs$obs_death)   / N_total * 1e5 /
                            length(years)
    ),
    calibration_draws(res, draws_full_surveil[[as.character(mc)]], n_init, age_mult,
                      years) %>% select(-co_municipio)
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order))

# A correct reconstruction leaves only the Monte Carlo noise of the generated
# quantity, largest where counts are smallest. A systematic offset would mean
# the closed form no longer matches the Stan model.
cat("\nPredictive mean rebuilt from the draws, against the mean the fit recorded:\n")
report_reconstruction(plot_df)

plot_df_long <- bind_rows(
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Case",
    obs         = obs_per100k,
    pred_mean = pred_mean,
    pred_lo     = pred_lo,
    pred_hi     = pred_hi
  ),
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Hospitalization",
    obs         = obs_hosp_per100k,
    pred_mean = hosp_pred_mean,
    pred_lo     = hosp_pred_lo,
    pred_hi     = hosp_pred_hi
  ),
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Death",
    obs         = obs_death_per100k,
    pred_mean = death_pred_mean,
    pred_lo     = death_pred_lo,
    pred_hi     = death_pred_hi
  )
) %>%
  mutate(type = factor(type, levels = c("Case", "Hospitalization", "Death")))

plot_df_long <- plot_df_long %>%
  group_by(type) %>%
  mutate(axis_max = max(c(obs, pred_hi), na.rm = TRUE)) %>%
  ungroup()

p_calib <- ggplot(plot_df_long) +
  geom_abline(slope = 1, intercept = 0,
              color = "grey40", linewidth = 0.5, linetype = "dashed") +
  geom_linerange(
    aes(x = obs, ymin = pred_lo, ymax = pred_hi, color = region),
    alpha = 0.25, linewidth = 0.4
  ) +
  geom_point(
    aes(x = obs, y = pred_mean, color = region),
    size = 0.8, alpha = 0.8
  ) +
  geom_blank(aes(x = axis_max, y = axis_max)) +
  scale_color_manual(values = region_colors, name = "Region") +
  facet_wrap(~ type, scales = "free") +
  labs(
    x = "Observed (per 100,000, annual average)",
    y = "Model mean (per 100,000, annual average)"
  ) +
  theme_bw(base_size = fig_base_size) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "bottom"
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1, linewidth = 0)
  ))

# ══════════════════════════════════════════════════════════════════
# Shared strip-plot machinery
# ══════════════════════════════════════════════════════════════════

# ══════════════════════════════════════════════════════════════════
# Case / Hosp / Death underreporting factor — ascending within region
# ══════════════════════════════════════════════════════════════════

prior_case  <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_median)
prior_hosp  <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_hosp_median)
prior_death <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_death_median)

uf_all <- uf_summary(draws_merged_surveil[names(results_full_surveil)])

case_uf <- uf_all %>%
  transmute(co_municipio, uf_mean = case, uf_lo = case_lo, uf_hi = case_hi) %>%
  left_join(prior_case, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

hosp_uf <- uf_all %>%
  transmute(co_municipio, uf_mean = hosp, uf_lo = hosp_lo, uf_hi = hosp_hi) %>%
  left_join(prior_hosp, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

death_uf <- uf_all %>%
  transmute(co_municipio, uf_mean = death, uf_lo = death_lo, uf_hi = death_hi) %>%
  left_join(prior_death, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

p_uf_case <- make_uf_strip(
  case_uf, "Case underreporting factor",
  number_format(accuracy = 0.01), c(0, NA)
)

p_uf_hosp <- make_uf_strip(
  hosp_uf, "Hospitalization underreporting factor",
  number_format(accuracy = 0.001), c(0, 0.075)
)

p_uf_death <- make_uf_strip(
  death_uf, "Death underreporting factor",
  number_format(accuracy = 0.0001), c(0, NA)
)

# ══════════════════════════════════════════════════════════════════
# Reporting fraction (case / true infection) and its inverse
# — full coverage (results_merged_surveil)
# ══════════════════════════════════════════════════════════════════

pop_muni_total <- build_pop_muni_total(readRDS("data/pop/pop_all_raw_datasus.rds"))
merged_codes   <- names(results_merged_surveil)

reporting_uf <- reported_fraction_summary(
    draws_merged_surveil,
    pop_total = pop_muni_total$pop_total[match(as.integer(merged_codes),
                                               pop_muni_total$co_municipio)],
    obs_cases = vapply(merged_codes,
                       function(mc) sum(results_merged_surveil[[mc]]$cases_obs$obs_cases),
                       numeric(1)),
    muni_codes = merged_codes) %>%
  transmute(co_municipio, uf_mean = rep_frac,
            uf_lo = rep_frac_lo, uf_hi = rep_frac_hi) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

p_uf_reporting <- make_uf_strip(
  reporting_uf, "[Total cases] / [Total true infections]",
  number_format(accuracy = 0.01), c(0, NA)
)


# ══════════════════════════════════════════════════════════════════
# Seroprevalence and FOI — municipality-year data
# ══════════════════════════════════════════════════════════════════

sero_full <- sero_by_year_draws(draws_merged_surveil, years)

foi_annual_df <- map_dfr(results_merged_surveil, function(res) {
  res$lambda %>%
    select(co_municipio, year, foi_mean = mean)
})

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

state_geo <- state_outline(muni_geo)

muni_year_grid <- expand_grid(
  co_municipio = muni_geo$co_municipio,
  year         = years
)

# Two kinds of municipality go unfitted here and they must not be drawn alike.
# One has no confirmed case, so a force of infection of zero is the estimate and
# it belongs in the lowest category. The other has no surveillance capacity
# index, so no prior could be built and nothing was estimated at all; filling
# those with zero would draw them as fully susceptible. They are left missing
# and the fill scales render them as not estimated.
no_index_codes <- setdiff(muni_geo$co_municipio, prior_tbl$co_municipio)
cat("Municipalities with no surveillance index, drawn as not estimated:",
    length(no_index_codes), "\n\n")

map_sero_df <- muni_geo %>%
  left_join(
    muni_year_grid %>%
      left_join(
        sero_full %>% select(co_municipio, year, seroprev = seroprev_mean),
        by = c("co_municipio", "year")
      ) %>%
      mutate(seroprev = if_else(co_municipio %in% no_index_codes,
                                NA_real_, replace_na(seroprev, 0))),
    by = "co_municipio"
  )

map_sero_df <- map_sero_df %>%
  mutate(seroprev_bin = cut(seroprev, breaks = sero_breaks, labels = sero_labels,
                            include.lowest = TRUE))

map_foi_df <- muni_geo %>%
  left_join(
    muni_year_grid %>%
      left_join(foi_annual_df, by = c("co_municipio", "year")) %>%
      mutate(foi_mean = if_else(co_municipio %in% no_index_codes,
                                NA_real_, replace_na(foi_mean, 0))),
    by = "co_municipio"
  )

foi_limits <- range(pmax(map_foi_df$foi_mean, 1e-5), na.rm = TRUE)

theme_map <- theme_map_facet

# ══════════════════════════════════════════════════════════════════
# Seroprevalence strip plot — final year, ascending within region
# ══════════════════════════════════════════════════════════════════

sero_uf <- sero_full %>%
  filter(year == max(years)) %>%
  rename(uf_mean = seroprev_mean, uf_lo = seroprev_lo, uf_hi = seroprev_hi) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

p_uf_sero <- make_uf_strip(
  sero_uf, "Population seroprevalence",
  percent_format(accuracy = 1), c(0, 1)
)

# ══════════════════════════════════════════════════════════════════
# FOI strip plot — time-averaged, ascending within region
# ══════════════════════════════════════════════════════════════════

foi_uf <- mean_foi_summary(draws_merged_surveil) %>%
  transmute(co_municipio, uf_mean = foi, uf_lo = foi_lo, uf_hi = foi_hi) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

p_uf_foi <- make_uf_strip(
  foi_uf, "Force of infection",
  number_format(accuracy = 0.0001), c(0, NA)
)

# ══════════════════════════════════════════════════════════════════
# Seroprevalence — annual multi-panel map (2015–2025, 2x6)
# ══════════════════════════════════════════════════════════════════

p_sero_map <- ggplot(map_sero_df) +
  geom_sf(aes(fill = seroprev_bin, colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  coord_sf(xlim = c(-75, -34)) +
  facet_wrap(~ year, ncol = 6) +
  scale_fill_manual(
    values = sero_colors, name = "Seroprevalence",
    drop = FALSE, na.value = "grey85"
  ) +
  theme_map +
  theme(legend.position = "right")


# ══════════════════════════════════════════════════════════════════
# FOI — annual multi-panel map (2015–2025, 2x6, log scale)
# ══════════════════════════════════════════════════════════════════

p_foi_map <- ggplot(map_foi_df) +
  geom_sf(aes(fill = pmax(foi_mean, 1e-5), colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  coord_sf(xlim = c(-75, -34)) +
  facet_wrap(~ year, ncol = 6) +
  scale_fill_viridis_c(
    option = "plasma",
    trans  = "log10",
    name   = "FOI",
    labels = number_format(accuracy = 0.0001),
    limits = foi_limits, na.value = "grey85"
  ) +
  theme_map +
  theme(legend.position = "right")


# ══════════════════════════════════════════════════════════════════
# GIF versions — seroprevalence and FOI, one frame per year
# ══════════════════════════════════════════════════════════════════

dir.create("figures/C3_surveil", showWarnings = FALSE, recursive = TRUE)

p_sero_anim <- ggplot(map_sero_df) +
  geom_sf(aes(fill = seroprev_bin, colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_manual(
    values = sero_colors, name = "Seroprevalence",
    drop = FALSE, na.value = "grey85"
  ) +
  labs(title = "{current_frame}") +
  theme_map +
  theme(
    legend.position = "right",
    plot.title      = element_text(hjust = 0.5, face = "bold")
  ) +
  transition_manual(year)

anim_sero <- animate(
  p_sero_anim, nframes = length(years), fps = 1,
  width = 600, height = 500, renderer = gifski_renderer()
)
anim_save("figures/C3_surveil/seroprevalence_annual.gif", anim_sero)

p_foi_anim <- ggplot(map_foi_df) +
  geom_sf(aes(fill = pmax(foi_mean, 1e-5), colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", trans = "log10", name = "FOI",
    labels = number_format(accuracy = 0.0001), limits = foi_limits,
    na.value = "grey85"
  ) +
  labs(title = "{current_frame}") +
  theme_map +
  theme(
    legend.position = "right",
    plot.title      = element_text(hjust = 0.5, face = "bold")
  ) +
  transition_manual(year)

anim_foi <- animate(
  p_foi_anim, nframes = length(years), fps = 1,
  width = 600, height = 500, renderer = gifski_renderer()
)
anim_save("figures/C3_surveil/foi_annual.gif", anim_foi)

# ══════════════════════════════════════════════════════════════════
# Save static figures
# ══════════════════════════════════════════════════════════════════

# ── Supplementary figures ───────────────────────────────────────────

cat("\nSupplementary figures:\n")

save_supp(22, p_calib,                            width = 12, height = 4, tag = FALSE)
save_supp(23, p_uf_case / p_uf_hosp / p_uf_death, width = 12, height = 9)
save_supp(24, p_uf_reporting,                     width = 12, height = 3, tag = FALSE)
save_supp(25, p_uf_sero / p_uf_foi,               width = 12, height = 6)
save_supp(26, p_sero_map,                         width = 12, height = 4, tag = FALSE)
save_supp(27, p_foi_map,                          width = 12, height = 4, tag = FALSE)

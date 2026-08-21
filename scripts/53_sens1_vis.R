library(tidyverse)
library(scales)
library(sf)
library(viridis)
library(patchwork)
library(gganimate)
library(gifski)

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

results_full_surveil <- readRDS("results/chikv_national_full_surveil.rds")
prior_tbl             <- readRDS("results/prior_rho_surveil.rds")

results     <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

overlap_check <- intersect(names(results_full_surveil), names(results))
if (length(overlap_check) > 0) {
  stop(length(overlap_check), " municipalities found in both results_full_surveil and results")
}
cat("Sanity check passed: results_full_surveil excludes all",
    length(fitted_muni_codes), "gold-standard municipalities\n\n")

results_merged_surveil <- c(results, results_full_surveil)
cat("results_merged_surveil municipalities:", length(results_merged_surveil), "\n\n")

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

region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)

region_order <- c("North", "Northeast", "Central-West", "Southeast", "South")

valid_years <- years[years >= 2017]

# ══════════════════════════════════════════════════════════════════
# Calibration plot
# ══════════════════════════════════════════════════════════════════

plot_df <- map_dfr(results_full_surveil, function(res) {
  mc <- res$cases_obs$co_municipio[1]
  
  N_total <- res$cases_obs %>%
    filter(obs_cases > 0) %>%
    summarise(N = mean(obs_cases / incidence * 1e5)) %>%
    pull(N)
  
  obs_per100k <- sum(res$cases_obs$obs_cases) / N_total * 1e5 / length(years)
  pred_median <- mean(res$cases_pred$pred_median)
  pred_lo     <- mean(res$cases_pred$pred_q5)
  pred_hi     <- mean(res$cases_pred$pred_q95)
  
  obs_hosp_per100k <- sum(res$hosp_obs$obs_hosp) / N_total * 1e5 /
    length(valid_years)
  hosp_pred_valid  <- res$hosp_pred %>% filter(year >= 2017)
  hosp_pred_median <- mean(hosp_pred_valid$pred_median)
  hosp_pred_lo     <- mean(hosp_pred_valid$pred_q5)
  hosp_pred_hi     <- mean(hosp_pred_valid$pred_q95)
  
  obs_death_per100k <- sum(res$death_obs$obs_death) / N_total * 1e5 / length(years)
  death_pred_median <- mean(res$death_pred$pred_median)
  death_pred_lo     <- mean(res$death_pred$pred_q5)
  death_pred_hi     <- mean(res$death_pred$pred_q95)
  
  tibble(
    co_municipio      = mc,
    obs_per100k       = obs_per100k,
    pred_median       = pred_median,
    pred_lo           = pred_lo,
    pred_hi           = pred_hi,
    obs_hosp_per100k  = obs_hosp_per100k,
    hosp_pred_median  = hosp_pred_median,
    hosp_pred_lo      = hosp_pred_lo,
    hosp_pred_hi      = hosp_pred_hi,
    obs_death_per100k = obs_death_per100k,
    death_pred_median = death_pred_median,
    death_pred_lo     = death_pred_lo,
    death_pred_hi     = death_pred_hi
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order))

plot_df_long <- bind_rows(
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Case",
    obs         = obs_per100k,
    pred_median = pred_median,
    pred_lo     = pred_lo,
    pred_hi     = pred_hi
  ),
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Hospitalization",
    obs         = obs_hosp_per100k,
    pred_median = hosp_pred_median,
    pred_lo     = hosp_pred_lo,
    pred_hi     = hosp_pred_hi
  ),
  plot_df %>% transmute(
    co_municipio, region,
    type        = "Death",
    obs         = obs_death_per100k,
    pred_median = death_pred_median,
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
    aes(x = obs, y = pred_median, color = region),
    size = 0.8, alpha = 0.8
  ) +
  geom_blank(aes(x = axis_max, y = axis_max)) +
  scale_color_manual(values = region_colors, name = "Region") +
  facet_wrap(~ type, scales = "free") +
  labs(
    x = "Observed (per 100,000, annual average)",
    y = "Model median (per 100,000, annual average)"
  ) +
  theme_bw(base_size = 11) +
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

make_region_annot <- function(df) {
  df %>%
    group_by(region) %>%
    summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")
}

make_uf_strip <- function(df, y_label, y_labels_fn, y_limits) {
  region_annot <- make_region_annot(df)
  has_prior    <- "prior_median" %in% names(df)
  
  p <- ggplot(df, aes(x = x_order)) +
    geom_linerange(
      aes(ymin = uf_lo, ymax = uf_hi, color = region),
      alpha = 0.3, linewidth = 0.4
    ) +
    geom_point(
      aes(y = uf_median, color = region),
      size = 0.6, alpha = 0.8
    )
  
  if (has_prior) {
    p <- p + geom_point(
      aes(y = prior_median),
      color = "grey50", size = 0.1, alpha = 0.4
    )
  }
  
  p +
    geom_vline(
      data = region_annot %>% filter(x_end < max(df$x_order)),
      aes(xintercept = x_end + 0.5),
      color = "grey60", linewidth = 0.4, linetype = "dashed"
    ) +
    geom_text(
      data = region_annot,
      aes(x = x_mid, y = Inf, label = region, color = region),
      size = 3, fontface = "bold", vjust = 1.5
    ) +
    scale_color_manual(values = region_colors, guide = "none") +
    scale_y_continuous(labels = y_labels_fn, limits = y_limits) +
    scale_x_continuous(breaks = NULL) +
    labs(
      x = paste0("Municipality (n = ", nrow(df), ")"),
      y = y_label
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.subtitle      = element_text(size = 9, color = "grey40")
    )
}

# ══════════════════════════════════════════════════════════════════
# Case / Hosp / Death underreporting factor — ascending within region
# ══════════════════════════════════════════════════════════════════

prior_case  <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_median)
prior_hosp  <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_hosp_median)
prior_death <- prior_tbl %>% select(co_municipio, prior_median = prior_rho_death_median)

case_uf <- map_dfr(results_full_surveil, function(res) {
  mc <- res$rho$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_median    = mean(res$rho$median),
    uf_lo        = mean(res$rho$q5),
    uf_hi        = mean(res$rho$q95)
  )
}) %>%
  left_join(prior_case, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

hosp_uf <- map_dfr(results_full_surveil, function(res) {
  mc <- res$rho_hosp$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_median    = res$rho_hosp$median,
    uf_lo        = res$rho_hosp$q5,
    uf_hi        = res$rho_hosp$q95
  )
}) %>%
  left_join(prior_hosp, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

death_uf <- map_dfr(results_full_surveil, function(res) {
  mc <- res$rho_death$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_median    = res$rho_death$median,
    uf_lo        = res$rho_death$q5,
    uf_hi        = res$rho_death$q95
  )
}) %>%
  left_join(prior_death, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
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

reporting_uf <- map_dfr(results_merged_surveil, function(res) {
  total_true_median <- sum(res$true_inf$median)
  total_true_q5      <- sum(res$true_inf$q5)
  total_true_q95      <- sum(res$true_inf$q95)
  total_obs           <- sum(res$cases_obs$obs_cases)
  
  tibble(
    co_municipio = res$true_inf$co_municipio[1],
    uf_median    = total_obs / total_true_median,
    uf_lo        = total_obs / total_true_q95,
    uf_hi        = total_obs / total_true_q5
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

p_uf_reporting <- make_uf_strip(
  reporting_uf, "[Total cases] / [Total true infections]",
  number_format(accuracy = 0.01), c(0, NA)
)

inverse_uf <- map_dfr(results_merged_surveil, function(res) {
  total_true_median <- sum(res$true_inf$median)
  total_true_q5      <- sum(res$true_inf$q5)
  total_true_q95      <- sum(res$true_inf$q95)
  total_obs           <- sum(res$cases_obs$obs_cases)
  
  tibble(
    co_municipio = res$true_inf$co_municipio[1],
    uf_median    = total_true_median / total_obs,
    uf_lo        = total_true_q5 / total_obs,
    uf_hi        = total_true_q95 / total_obs
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

p_uf_inverse <- make_uf_strip(
  inverse_uf, "[Total true infections] / [Total cases]",
  number_format(accuracy = 0.1), c(0, NA)
)

# ══════════════════════════════════════════════════════════════════
# Seroprevalence and FOI — municipality-year data
# ══════════════════════════════════════════════════════════════════

sero_full <- map_dfr(results_merged_surveil, function(res) {
  res$lambda %>%
    arrange(year) %>%
    mutate(
      cum_foi_median  = cumsum(median),
      cum_foi_q5      = cumsum(q5),
      cum_foi_q95     = cumsum(q95),
      seroprev_median = 1 - exp(-cum_foi_median),
      seroprev_q5     = 1 - exp(-cum_foi_q5),
      seroprev_q95    = 1 - exp(-cum_foi_q95)
    ) %>%
    select(co_municipio, year, seroprev_median, seroprev_q5, seroprev_q95)
})

foi_annual_df <- map_dfr(results_merged_surveil, function(res) {
  res$lambda %>%
    select(co_municipio, year, foi_median = median)
})

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

muni_year_grid <- expand_grid(
  co_municipio = muni_geo$co_municipio,
  year         = years
)

map_sero_df <- muni_geo %>%
  left_join(
    muni_year_grid %>%
      left_join(
        sero_full %>% select(co_municipio, year, seroprev = seroprev_median),
        by = c("co_municipio", "year")
      ) %>%
      mutate(seroprev = replace_na(seroprev, 0)),
    by = "co_municipio"
  )

sero_limits <- range(map_sero_df$seroprev, na.rm = TRUE)

map_foi_df <- muni_geo %>%
  left_join(
    muni_year_grid %>%
      left_join(foi_annual_df, by = c("co_municipio", "year")) %>%
      mutate(foi_median = replace_na(foi_median, 0)),
    by = "co_municipio"
  )

foi_limits <- range(pmax(map_foi_df$foi_median, 1e-5), na.rm = TRUE)

theme_map <- theme_void(base_size = 10) +
  theme(
    strip.text = element_text(face = "bold", size = 9)
  )

# ══════════════════════════════════════════════════════════════════
# Seroprevalence strip plot — final year, ascending within region
# ══════════════════════════════════════════════════════════════════

sero_uf <- sero_full %>%
  filter(year == max(years)) %>%
  rename(uf_median = seroprev_median, uf_lo = seroprev_q5, uf_hi = seroprev_q95) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

p_uf_sero <- make_uf_strip(
  sero_uf, "Population seroprevalence",
  percent_format(accuracy = 1), c(0, 1)
)

# ══════════════════════════════════════════════════════════════════
# FOI strip plot — time-averaged, ascending within region
# ══════════════════════════════════════════════════════════════════

foi_uf <- map_dfr(results_merged_surveil, function(res) {
  tibble(
    co_municipio = res$lambda$co_municipio[1],
    uf_median    = mean(res$lambda$median),
    uf_lo        = mean(res$lambda$q5),
    uf_hi        = mean(res$lambda$q95)
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, uf_median) %>%
  mutate(x_order = row_number())

p_uf_foi <- make_uf_strip(
  foi_uf, "Force of infection",
  number_format(accuracy = 0.0001), c(0, NA)
)

# ══════════════════════════════════════════════════════════════════
# Seroprevalence — annual multi-panel map (2015–2025, 2x6)
# ══════════════════════════════════════════════════════════════════

make_sero_year_map <- function(yr) {
  ggplot(map_sero_df %>% filter(year == yr)) +
    geom_sf(aes(fill = seroprev), color = NA) +
    coord_sf(xlim = c(-75, -34)) +
    scale_fill_viridis_c(
      option   = "plasma",
      name     = "Seroprevalence",
      labels   = percent_format(accuracy = 1),
      limits   = sero_limits
    ) +
    labs(title = as.character(yr)) +
    theme_map +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
}

sero_year_maps <- map(years, make_sero_year_map)

p_sero_map <- wrap_plots(
  c(sero_year_maps[1:5], list(guide_area()), sero_year_maps[6:11]),
  ncol = 6, nrow = 2
) +
  plot_layout(guides = "collect")

p_sero_map_final <- ggplot(map_sero_df %>% filter(year == max(years))) +
  geom_sf(aes(fill = seroprev), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Seroprevalence",
    labels   = percent_format(accuracy = 1),
    limits   = sero_limits
  ) +
  theme_map +
  theme(legend.position = "right")

# ══════════════════════════════════════════════════════════════════
# FOI — annual multi-panel map (2015–2025, 2x6, log scale)
# ══════════════════════════════════════════════════════════════════

make_foi_year_map <- function(yr) {
  ggplot(map_foi_df %>% filter(year == yr)) +
    geom_sf(aes(fill = pmax(foi_median, 1e-5)), color = NA) +
    coord_sf(xlim = c(-75, -34)) +
    scale_fill_viridis_c(
      option = "plasma",
      trans  = "log10",
      name   = "FOI",
      labels = number_format(accuracy = 0.0001),
      limits = foi_limits
    ) +
    labs(title = as.character(yr)) +
    theme_map +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
}

foi_year_maps <- map(years, make_foi_year_map)

p_foi_map <- wrap_plots(
  c(foi_year_maps[1:5], list(guide_area()), foi_year_maps[6:11]),
  ncol = 6, nrow = 2
) +
  plot_layout(guides = "collect")

p_foi_map_final <- ggplot(map_foi_df %>% filter(year == max(years))) +
  geom_sf(aes(fill = pmax(foi_median, 1e-5)), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma",
    trans  = "log10",
    name   = "FOI",
    labels = number_format(accuracy = 0.0001),
    limits = foi_limits
  ) +
  theme_map +
  theme(legend.position = "right")

# ══════════════════════════════════════════════════════════════════
# GIF versions — seroprevalence and FOI, one frame per year
# ══════════════════════════════════════════════════════════════════

dir.create("figures/C3_surveil", showWarnings = FALSE, recursive = TRUE)

p_sero_anim <- ggplot(map_sero_df) +
  geom_sf(aes(fill = seroprev), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Seroprevalence",
    labels = percent_format(accuracy = 1), limits = sero_limits
  ) +
  labs(title = "{current_frame}") +
  theme_map +
  theme(
    legend.position = "right",
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13)
  ) +
  transition_manual(year)

anim_sero <- animate(
  p_sero_anim, nframes = length(years), fps = 1,
  width = 600, height = 500, renderer = gifski_renderer()
)
anim_save("figures/C3_surveil/seroprevalence_annual.gif", anim_sero)

p_foi_anim <- ggplot(map_foi_df) +
  geom_sf(aes(fill = pmax(foi_median, 1e-5)), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", trans = "log10", name = "FOI",
    labels = number_format(accuracy = 0.0001), limits = foi_limits
  ) +
  labs(title = "{current_frame}") +
  theme_map +
  theme(
    legend.position = "right",
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13)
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

ggsave("figures/C3_surveil/calibration_case_hosp_death.png", p_calib,
       width = 12, height = 4, dpi = 500)
ggsave("figures/C3_surveil/uf_case_strip.png",       p_uf_case,       width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_hosp_strip.png",       p_uf_hosp,       width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_death_strip.png",      p_uf_death,      width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_reporting_strip.png",  p_uf_reporting,  width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_inverse_strip.png",    p_uf_inverse,    width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_sero_strip.png",       p_uf_sero,       width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/uf_foi_strip.png",        p_uf_foi,        width = 12, height = 3, dpi = 500)
ggsave("figures/C3_surveil/seroprevalence_map_annual.png", p_sero_map,
       width = 12, height = 4, dpi = 500)
ggsave("figures/C3_surveil/seroprevalence_map_final_year.png", p_sero_map_final,
       width = 7, height = 6, dpi = 500)
ggsave("figures/C3_surveil/foi_map_annual.png", p_foi_map,
       width = 12, height = 4, dpi = 500)
ggsave("figures/C3_surveil/foi_map_final_year.png", p_foi_map_final,
       width = 7, height = 6, dpi = 500)
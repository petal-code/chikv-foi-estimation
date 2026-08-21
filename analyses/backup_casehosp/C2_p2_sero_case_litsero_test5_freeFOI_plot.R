# ══════════════════════════════════════════════════════════════════
# 13. True infection estimates for 7 sero capitals
# ══════════════════════════════════════════════════════════════════

# --- 13a. Extract lambda & rho posterior means for 7 sero capitals ---

# Cumulative true infections = sum over years of S[r,t] * lambda[r,t]
# i.e. new infections per year, then sum across 2014-2025

# Lambda posterior summary already in lambda_summary
# S[r,t] not directly extracted — reconstruct from N_init and lambda means

lambda_mat <- lambda_summary %>%
  select(Municipality, year, mean) %>%
  rename(lambda_mean = mean)

# Reconstruct S[r,t] from posterior mean lambda
S_reconstructed <- unified_muni_info %>%
  select(r, Municipality) %>%
  cross_join(tibble(year = years)) %>%
  left_join(lambda_mat, by = c("Municipality", "year")) %>%
  arrange(Municipality, year) %>%
  group_by(Municipality) %>%
  mutate(
    N_init_val = N_init_vec[r[1]],
    # S[t] = N_init * exp(-sum(lambda[1:t-1]))
    cum_lambda_prev = lag(cumsum(lambda_mean), default = 0),
    S_t             = N_init_val * exp(-cum_lambda_prev)
  ) %>%
  ungroup()

# True new infections per year = S[r,t] * lambda[r,t]
true_infections <- S_reconstructed %>%
  mutate(true_inf_year = S_t * lambda_mean)

# Cumulative true infections 2014-2025
true_inf_cumulative <- true_infections %>%
  group_by(Municipality) %>%
  summarise(
    true_inf_total = sum(true_inf_year, na.rm = TRUE),
    .groups = "drop"
  )

# --- 13b. Reported cases & hospitalisation for 7 sero capitals ---

sero_cap_codes <- tibble(
  co_municipio = c(130260, 230440, 261160, 310620, 330455, 355030, 410690),
  muni_name    = c("Manaus", "Fortaleza", "Recife",
                   "Belo Horizonte", "Rio de Janeiro", "São Paulo", "Curitiba")
)

# From df_raw (needs EVOLUCAO, HOSPITALIZ columns)
df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

outcomes_7cap <- df_raw %>%
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    co_municipio = as.integer(substr(ID_MUNICIP, 1, 6)),
    death        = EVOLUCAO   == "2",
    hosp         = HOSPITALIZ == "1"
  ) %>%
  filter(year >= 2014, co_municipio %in% sero_cap_codes$co_municipio) %>%
  group_by(co_municipio) %>%
  summarise(
    n_reported = n(),
    n_hosp     = sum(hosp,  na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(hosp_rate = n_hosp / n_reported * 100) %>%
  left_join(sero_cap_codes, by = "co_municipio")

# --- 13c. Population for 7 sero capitals ---

pop_7cap <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
  mutate(co_municipio = as.integer(code_muni)) %>%
  filter(
    co_municipio %in% sero_cap_codes$co_municipio,
    age_group != "Total",
    year == 2019
  ) %>%
  group_by(co_municipio) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# --- 13d. Combine all ---

plot_df <- true_inf_cumulative %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(outcomes_7cap %>% select(-muni_name), by = "co_municipio") %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  filter(co_municipio %in% sero_cap_codes$co_municipio) %>%
  mutate(
    true_inf_per100k     = true_inf_total  / pop * 1e5,
    reported_per100k     = n_reported      / pop * 1e5
  )

# ══════════════════════════════════════════════════════════════════
# 14. Four plots
# ══════════════════════════════════════════════════════════════════

theme_scatter <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 11)
  )

point_layer <- function(df) {
  list(
    geom_point(data = df, size = 3, alpha = 0.85, color = "#2166AC"),
    ggrepel::geom_text_repel(
      data          = df,
      aes(label     = Municipality),
      size          = 3,
      color         = "grey20",
      box.padding   = 0.5,
      point.padding = 0.3,
      show.legend   = FALSE
    )
  )
}

# Plot 1: True infections (abs) vs Hospitalisation rate
p1 <- ggplot(plot_df, aes(x = true_inf_total, y = hosp_rate)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  labs(
    title = "True infections vs Hospitalisation rate",
    x     = "Estimated true infections (cumulative 2014–2025)",
    y     = "Hospitalisation rate (%)"
  ) +
  theme_scatter

# Plot 2: True infections (abs) vs Reported cases (abs)
p2 <- ggplot(plot_df, aes(x = true_inf_total, y = n_reported)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::comma_format()) +
  labs(
    title = "True infections vs Reported cases",
    x     = "Estimated true infections (cumulative 2014–2025)",
    y     = "Reported cases (cumulative 2014–2025)"
  ) +
  theme_scatter

# Plot 3: True infections per 100k vs Hospitalisation rate
p3 <- ggplot(plot_df, aes(x = true_inf_per100k, y = hosp_rate)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  labs(
    title = "True infections per 100k vs Hospitalisation rate",
    x     = "Estimated true infections per 100,000 (cumulative 2014–2025)",
    y     = "Hospitalisation rate (%)"
  ) +
  theme_scatter

# Plot 4: True infections per 100k vs Reported cases per 100k
p4 <- ggplot(plot_df, aes(x = true_inf_per100k, y = reported_per100k)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::comma_format()) +
  labs(
    title = "True infections per 100k vs Reported cases per 100k",
    x     = "Estimated true infections per 100,000 (cumulative 2014–2025)",
    y     = "Reported cases per 100,000 (cumulative 2014–2025)"
  ) +
  theme_scatter

print(p1)
print(p2)
print(p3)
print(p4)
####################
# ══════════════════════════════════════════════════════════════════
# 15. Annual true infections vs Reporting rate (7 sero capitals)
# ══════════════════════════════════════════════════════════════════

# Annual reported cases for 7 capitals
plot_df_annual <- plot_df_annual %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  mutate(true_inf_per100k_year = true_inf_year / pop * 1e5)

p5 <- ggplot(plot_df_annual,
             aes(x = true_inf_per100k_year, y = rho_mean, color = Municipality)) +
  geom_errorbar(
    aes(ymin = rho_q5, ymax = rho_q95),
    width = 0, alpha = 0.3
  ) +
  geom_point(aes(size = n_reported), alpha = 0.75) +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_size_continuous(
    name   = "Reported cases",
    range  = c(1, 6),
    labels = scales::comma_format()
  ) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  labs(
    title    = "Annual true infections per 100k vs Reporting rate (7 sero capitals)",
    subtitle = "Point size = reported cases | Error bars = 90% CI of rho",
    x        = "Estimated true infections per 100,000 (annual)",
    y        = "Reporting rate (rho)"
  ) +
  theme_scatter

print(p5)

##
# ══════════════════════════════════════════════════════════════════
# 16. Total true infections vs Reporting fraction
# ══════════════════════════════════════════════════════════════════

plot_df <- plot_df %>%
  mutate(reporting_fraction = n_reported / true_inf_total * 100)

# Plot 6: Total true infections (abs) vs Reporting fraction
p6 <- ggplot(plot_df, aes(x = true_inf_total, y = reporting_fraction)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1, suffix = "%")) +
  labs(
    title = "Total true infections vs Reporting fraction",
    x     = "Estimated true infections (cumulative 2014–2025)",
    y     = "Reported / true infections (%)"
  ) +
  theme_scatter

# Plot 7: True infections per 100k vs Reporting fraction
p7 <- ggplot(plot_df, aes(x = true_inf_per100k, y = reporting_fraction)) +
  point_layer(plot_df) +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1, suffix = "%")) +
  labs(
    title = "True infections per 100k vs Reporting fraction",
    x     = "Estimated true infections per 100,000 (cumulative 2014–2025)",
    y     = "Reported / true infections (%)"
  ) +
  theme_scatter

print(p6)
print(p7)

##
# ══════════════════════════════════════════════════════════════════
# 17. Cumulative true infections vs Reporting fraction (by year)
# ══════════════════════════════════════════════════════════════════

# --- 17a. Cumulative reported cases by year for 7 capitals ---
reported_cumulative_7cap <- df_raw %>%
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    co_municipio = as.integer(substr(ID_MUNICIP, 1, 6))
  ) %>%
  filter(year >= 2014, co_municipio %in% sero_cap_codes$co_municipio) %>%
  group_by(co_municipio, year) %>%
  summarise(n_reported = n(), .groups = "drop") %>%
  left_join(sero_cap_codes, by = "co_municipio") %>%
  arrange(co_municipio, year) %>%
  group_by(co_municipio) %>%
  mutate(n_reported_cum = cumsum(n_reported)) %>%
  ungroup()

# --- 17b. Cumulative true infections by year for 7 capitals ---

# Municipality names for 7 capitals (to filter true_infections)
sero_cap_names <- sero_cap_codes %>%
  left_join(
    unified_muni_info %>% select(co_municipio, Municipality),
    by = "co_municipio"
  ) %>%
  pull(Municipality)

plot_df_cumyear <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  arrange(Municipality, year) %>%
  group_by(Municipality) %>%
  mutate(true_inf_cum = cumsum(true_inf_year)) %>%
  ungroup() %>%
  # Attach co_municipio, pop, reported counts
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    reported_cumulative_7cap %>% select(co_municipio, year, n_reported_cum),
    by = c("co_municipio", "year")
  ) %>%
  mutate(
    true_inf_cum_per100k = true_inf_cum   / pop * 1e5,
    reporting_fraction   = n_reported_cum / true_inf_cum * 100
  )

# --- 17c. Plot 8: Cumulative true infections (abs) vs Reporting fraction ---
p8 <- ggplot(plot_df_cumyear,
             aes(x = true_inf_cum, y = reporting_fraction,
                 color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_cumyear %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 3,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  labs(
    # title    = "Cumulative true infections vs Reporting fraction (2014–2025)",
    # subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative true infections",
    y        = "Reported / true infections (%)"
  ) +
  theme_scatter

# --- 17d. Plot 9: Cumulative true infections per 100k vs Reporting fraction ---
p9 <- ggplot(plot_df_cumyear,
             aes(x = true_inf_cum_per100k, y = reporting_fraction,
                 color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.5, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_cumyear %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 3,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  labs(
    # title    = "Cumulative true infections per 100k vs Reporting fraction (2014–2025)",
    # subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative true infections per 100,000",
    y        = "Reported / true infections (%)"
  ) +
  theme_scatter

print(p8)
print(p9)
##

# ══════════════════════════════════════════════════════════════════
# 18. Cumulative true infections vs Reporting / Hosp / Fatality
#     fraction over time (7 sero capitals)
# ══════════════════════════════════════════════════════════════════

# --- 18a. Annual reported / hosp / death counts for 7 capitals ---
outcomes_annual_7cap <- df_raw %>%
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    co_municipio = as.integer(substr(ID_MUNICIP, 1, 6)),
    hosp         = HOSPITALIZ == "1",
    death        = EVOLUCAO   == "2"
  ) %>%
  filter(year >= 2014, co_municipio %in% sero_cap_codes$co_municipio) %>%
  group_by(co_municipio, year) %>%
  summarise(
    n_reported = n(),
    n_hosp     = sum(hosp,  na.rm = TRUE),
    n_death    = sum(death, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  left_join(sero_cap_codes, by = "co_municipio") %>%
  arrange(co_municipio, year) %>%
  group_by(co_municipio) %>%
  mutate(
    n_reported_cum = cumsum(n_reported),
    n_hosp_cum     = cumsum(n_hosp),
    n_death_cum    = cumsum(n_death)
  ) %>%
  ungroup()

# --- 18b. Join with cumulative true infections ---
plot_df_fractions <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  arrange(Municipality, year) %>%
  group_by(Municipality) %>%
  mutate(true_inf_cum = cumsum(true_inf_year)) %>%
  ungroup() %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    outcomes_annual_7cap %>%
      select(co_municipio, year, n_reported_cum, n_hosp_cum, n_death_cum),
    by = c("co_municipio", "year")
  ) %>%
  mutate(
    true_inf_cum_per100k  = true_inf_cum   / pop * 1e5,
    reporting_fraction    = n_reported_cum / true_inf_cum  * 100,
    hosp_fraction         = n_hosp_cum     / true_inf_cum  * 100,
    death_fraction        = n_death_cum    / true_inf_cum  * 100
  ) %>%
  # Long format for faceting
  pivot_longer(
    cols      = c(reporting_fraction, hosp_fraction, death_fraction),
    names_to  = "metric",
    values_to = "fraction"
  ) %>%
  mutate(
    metric = factor(metric,
                    levels = c("reporting_fraction",
                               "hosp_fraction",
                               "death_fraction"),
                    labels = c("Reporting fraction\n(reported / true inf.)",
                               "Hospitalisation fraction\n(hosp. / true inf.)",
                               "Fatality fraction\n(deaths / true inf.)"))
  )

# --- 18c. Plot: abs cumulative true infections ---
p10 <- ggplot(plot_df_fractions,
              aes(x = true_inf_cum, y = fraction,
                  color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_fractions %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 2.5,
    color         = "grey20",
    box.padding   = 0.4,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  labs(
    title    = "Cumulative true infections vs outcome fractions (2014–2025)",
    subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative true infections",
    y        = NULL
  ) +
  theme_scatter +
  theme(strip.text = element_text(face = "bold", size = 9))

# --- 18d. Plot: per 100k cumulative true infections ---
p11 <- ggplot(plot_df_fractions,
              aes(x = true_inf_cum_per100k, y = fraction,
                  color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_fractions %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 2.5,
    color         = "grey20",
    box.padding   = 0.4,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  labs(
    title    = "Cumulative true infections per 100k vs outcome fractions (2014–2025)",
    subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative true infections per 100,000",
    y        = NULL
  ) +
  theme_scatter +
  theme(strip.text = element_text(face = "bold", size = 9))

print(p10)
print(p11)
##

plot_df_fractions2 <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  arrange(Municipality, year) %>%
  group_by(Municipality) %>%
  mutate(true_inf_cum = cumsum(true_inf_year)) %>%
  ungroup() %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    outcomes_annual_7cap %>%
      select(co_municipio, year, n_reported_cum, n_hosp_cum, n_death_cum),
    by = c("co_municipio", "year")
  ) %>%
  mutate(
    true_inf_cum_per100k  = true_inf_cum   / pop * 1e5,
    reporting_fraction    = n_reported_cum / true_inf_cum * 100,
    hosp_per100k          = n_hosp_cum     / pop * 1e5,
    death_per100k         = n_death_cum    / pop * 1e5
  ) %>%
  pivot_longer(
    cols      = c(reporting_fraction, hosp_per100k, death_per100k),
    names_to  = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(metric,
                    levels = c("reporting_fraction",
                               "hosp_per100k",
                               "death_per100k"),
                    labels = c("Reporting fraction\n(reported / true inf. %)",
                               "Hospitalisations\n(per 100,000)",
                               "Deaths\n(per 100,000)"))
  )

p12 <- ggplot(plot_df_fractions2,
              aes(x = true_inf_cum_per100k, y = value,
                  color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::comma_format(accuracy = 0.01)) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_fractions2 %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 2.5,
    color         = "grey20",
    box.padding   = 0.4,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") +
  labs(
    title    = "Cumulative true infections per 100k vs outcome metrics (2014–2025)",
    subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative true infections per 100,000",
    y        = NULL
  ) +
  theme_scatter +
  theme(strip.text = element_text(face = "bold", size = 9))

print(p12)
##
plot_df_hosp_report <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  arrange(Municipality, year) %>%
  group_by(Municipality) %>%
  mutate(true_inf_cum = cumsum(true_inf_year)) %>%
  ungroup() %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    outcomes_annual_7cap %>%
      select(co_municipio, year, n_reported_cum, n_hosp_cum),
    by = c("co_municipio", "year")
  ) %>%
  mutate(
    hosp_per100k       = n_hosp_cum     / pop * 1e5,
    reporting_fraction = n_reported_cum / true_inf_cum * 100
  )

p13 <- ggplot(plot_df_hosp_report,
              aes(x = hosp_per100k, y = reporting_fraction,
                  color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_hosp_report %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 2.5,
    color         = "grey20",
    box.padding   = 0.4,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  labs(
    title    = "Cumulative hospitalisations per 100k vs Reporting fraction (2014–2025)",
    subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Cumulative hospitalisations per 100,000",
    y        = "Reporting fraction (reported / true inf. %)"
  ) +
  theme_scatter

print(p13)
####

plot_df_annual_report <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    outcomes_annual_7cap %>%
      select(co_municipio, year, n_reported, n_hosp),
    by = c("co_municipio", "year")
  ) %>%
  mutate(
    true_inf_per100k   = true_inf_year / pop * 1e5,
    reporting_fraction = n_reported    / true_inf_year * 100
  )

p14 <- ggplot(plot_df_annual_report,
              aes(x = true_inf_per100k, y = reporting_fraction,
                  color = Municipality, group = Municipality)) +
  geom_path(alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(size = year == 2025), alpha = 0.8) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 3.5), guide = "none") +
  scale_x_continuous(labels = scales::comma_format()) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  ggrepel::geom_text_repel(
    data          = plot_df_annual_report %>% filter(year == 2025),
    aes(label     = Municipality),
    size          = 2.5,
    color         = "grey20",
    box.padding   = 0.4,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  labs(
    title    = "Annual true infections per 100k vs Reporting fraction (2014–2025)",
    subtitle = "Each line = one municipality | Large point = 2025",
    x        = "Annual true infections per 100,000",
    y        = "Reporting fraction (reported / true inf. %)"
  ) +
  theme_scatter

print(p14)

######################
plot_df_model_hosp_cum <- true_infections %>%
  filter(Municipality %in% sero_cap_names) %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(pop_7cap, by = "co_municipio") %>%
  left_join(
    outcomes_annual_7cap %>%
      select(co_municipio, year, n_reported, n_hosp),
    by = c("co_municipio", "year")
  ) %>%
  group_by(Municipality, co_municipio, pop) %>%
  summarise(
    true_inf_total = sum(true_inf_year, na.rm = TRUE),
    n_reported     = sum(n_reported,    na.rm = TRUE),
    n_hosp         = sum(n_hosp,        na.rm = TRUE),
    .groups        = "drop"
  ) %>%
  mutate(
    true_inf_per100k = true_inf_total / pop * 1e5,
    hosp_rate        = n_hosp         / n_reported * 100
  )

p16 <- ggplot(plot_df_model_hosp_cum,
              aes(x = true_inf_per100k, y = hosp_rate,
                  color = Municipality)) +
  geom_point(size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(
    aes(label     = Municipality),
    size          = 3,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  scale_x_log10(labels = scales::comma_format()) +
  # scale_y_log10(labels = scales::number_format(accuracy = 0.1, suffix = "%")) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  labs(
    title    = "Model-estimated true infections per 100k vs Hospitalisation rate (2014–2025 cumulative)",
    subtitle = "x = model output | y = SINAN raw data | One point per municipality",
    x        = "Cumulative true infections per 100,000 (log scale)",
    y        = "Hospitalisation rate — hosp / reported cases (%, log scale)"
  ) +
  theme_scatter

print(p16)


#########################
plot_df_model_hosp_cum <- plot_df_model_hosp_cum %>%
  mutate(hosp_per100k = n_hosp / pop * 1e5)

p17 <- ggplot(plot_df_model_hosp_cum,
              aes(x = true_inf_per100k, y = hosp_per100k,
                  color = Municipality)) +
  geom_point(size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(
    aes(label     = Municipality),
    size          = 3,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  scale_x_log10(labels = scales::comma_format()) +
  # scale_y_log10(labels = scales::comma_format()) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  labs(
    title    = "Model-estimated true infections per 100k vs Hospitalisations per 100k (2014–2025 cumulative)",
    subtitle = "x = model output | y = SINAN raw data | One point per municipality",
    x        = "Cumulative true infections per 100,000 (log scale)",
    y        = "Cumulative hospitalisations per 100,000 (log scale)"
  ) +
  theme_scatter

print(p17)

##############################
plot_df_model_hosp_cum <- plot_df_model_hosp_cum %>%
  mutate(reported_per100k = n_reported / pop * 1e5)

p18 <- ggplot(plot_df_model_hosp_cum,
              aes(x = true_inf_per100k, y = reported_per100k,
                  color = Municipality)) +
  geom_point(size = 4, alpha = 0.85) +
  ggrepel::geom_text_repel(
    aes(label     = Municipality),
    size          = 3,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3,
    show.legend   = FALSE
  ) +
  # scale_x_log10(labels = scales::comma_format()) +
  # scale_y_log10(labels = scales::comma_format()) +
  scale_color_brewer(palette = "Dark2", name = "Municipality") +
  labs(
    title    = "Model-estimated true infections per 100k vs Reported cases per 100k (2014–2025 cumulative)",
    subtitle = "x = model output | y = SINAN raw data | One point per municipality",
    x        = "Cumulative true infections per 100,000 (log scale)",
    y        = "Cumulative reported cases per 100,000 (log scale)"
  ) +
  theme_scatter

print(p18)
#######
# ══════════════════════════════════════════════════════════════════
# 20. Map: reporting fraction (reported / true inf) for 7 capitals
# ══════════════════════════════════════════════════════════════════

library(sf)
library(geobr)

# Brazil full geometry as grey base
brazil_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

# Centroids for 7 capitals
sero_cap_geo <- brazil_geo %>%
  filter(co_municipio %in% sero_cap_codes$co_municipio) %>%
  st_centroid() %>%
  mutate(
    lon = st_coordinates(.)[, 1],
    lat = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(co_municipio, lon, lat)

# Join with reporting fraction
map_df_report <- plot_df_model_hosp_cum %>%
  mutate(reporting_fraction = n_reported / true_inf_total * 100) %>%
  left_join(sero_cap_geo, by = "co_municipio")

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position   = "right",
    legend.key.width  = unit(0.4, "cm"),
    legend.key.height = unit(1.5, "cm"),
    plot.title        = element_text(face = "bold", size = 13),
    plot.subtitle     = element_text(size = 9, color = "grey40")
  )

print(p_map_report)
p_map_report <- ggplot() +
  geom_sf(data = brazil_geo, fill = "grey90", color = NA) +
  geom_point(
    data  = map_df_report,
    aes(x = lon, y = lat, size = reporting_fraction),
    shape = 21,
    fill  = "#2166AC",
    color = "white",
    alpha = 0.85
  ) +
  ggrepel::geom_text_repel(
    data          = map_df_report,
    aes(x = lon, y = lat,
        label = paste0(Municipality, "\n",
                       scales::number(reporting_fraction,
                                      accuracy = 0.1, suffix = "%"))),
    size          = 2.8,
    color         = "grey20",
    box.padding   = 0.5,
    point.padding = 0.3
  ) +
  scale_size_continuous(
    name   = "Reporting fraction\n(reported / true inf.)",
    range  = c(3, 18),
    labels = scales::number_format(accuracy = 0.1, suffix = "%")
  ) +
  theme_map +
  labs(
    title    = "Reporting fraction by municipality (2014–2025 cumulative)",
    subtitle = "Circle size = reported cases / model-estimated true infections"
  )

print(p_map_report)
################################################

# ══════════════════════════════════════════════════════════════════
# 21. Map: reporting fraction for all 24 municipalities
# ══════════════════════════════════════════════════════════════════

# --- 21a. True infections for all 24 municipalities ---
true_inf_all <- true_infections %>%
  group_by(Municipality) %>%
  summarise(true_inf_total = sum(true_inf_year, na.rm = TRUE), .groups = "drop")

# --- 21b. Reported cases for all 24 municipalities ---
reported_all <- df_raw %>%
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    co_municipio = as.integer(substr(ID_MUNICIP, 1, 6))
  ) %>%
  filter(
    year >= 2014,
    co_municipio %in% unified_muni_info$co_municipio
  ) %>%
  group_by(co_municipio) %>%
  summarise(n_reported = n(), .groups = "drop") %>%
  left_join(unified_muni_info %>% select(co_municipio, Municipality),
            by = "co_municipio")

# --- 21c. Centroids for all 24 municipalities ---
all24_geo <- brazil_geo %>%
  filter(co_municipio %in% unified_muni_info$co_municipio) %>%
  st_centroid() %>%
  mutate(
    lon = st_coordinates(.)[, 1],
    lat = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(co_municipio, lon, lat)

# --- 21d. Combine ---
map_df_all24 <- true_inf_all %>%
  left_join(
    unified_muni_info %>% select(Municipality, co_municipio),
    by = "Municipality"
  ) %>%
  left_join(reported_all %>% select(co_municipio, n_reported),
            by = "co_municipio") %>%
  left_join(all24_geo, by = "co_municipio") %>%
  mutate(
    reporting_fraction = n_reported / true_inf_total * 100,
    is_sero_cap        = co_municipio %in% sero_cap_codes$co_municipio
  )

# --- 21e. Plot ---
p_map_all24 <- ggplot() +
  geom_sf(data = brazil_geo, fill = "grey90", color = NA) +
  # Magenta: other 17 ref municipalities
  geom_point(
    data  = map_df_all24 %>% filter(!is_sero_cap),
    aes(x = lon, y = lat, size = reporting_fraction),
    shape = 21,
    fill  = "#CC00CC",
    color = "white",
    alpha = 0.85
  ) +
  ggrepel::geom_text_repel(
    data  = map_df_all24 %>% filter(!is_sero_cap),
    aes(x = lon, y = lat,
        label = paste0(Municipality, "\n",
                       scales::number(reporting_fraction,
                                      accuracy = 0.1, suffix = "%"))),
    size        = 2.5,
    color       = "#CC00CC",
    box.padding = 0.4,
    point.padding = 0.3
  ) +
  # Blue: 7 sero capitals
  geom_point(
    data  = map_df_all24 %>% filter(is_sero_cap),
    aes(x = lon, y = lat, size = reporting_fraction),
    shape = 21,
    fill  = "#2166AC",
    color = "white",
    alpha = 0.85
  ) +
  ggrepel::geom_text_repel(
    data  = map_df_all24 %>% filter(is_sero_cap),
    aes(x = lon, y = lat,
        label = paste0(Municipality, "\n",
                       scales::number(reporting_fraction,
                                      accuracy = 0.1, suffix = "%"))),
    size        = 2.8,
    color       = "#2166AC",
    fontface    = "bold",
    box.padding = 0.5,
    point.padding = 0.3
  ) +
  scale_size_continuous(
    name   = "Reporting fraction\n(reported / true inf.)",
    range  = c(2, 18),
    labels = scales::number_format(accuracy = 0.1, suffix = "%")
  ) +
  theme_map +
  labs(
    title    = "Reporting fraction by municipality (2014–2025 cumulative)",
    subtitle = "Blue = 7 sero capitals | Magenta = other study municipalities | Circle size = reported / true infections"
  )

print(p_map_all24)
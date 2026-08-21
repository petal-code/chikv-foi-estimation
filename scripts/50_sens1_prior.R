library(tidyverse)
library(readxl)
library(sf)
library(geobr)
library(viridis)
library(scales)

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010, 510340
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",             "Macapá",
    "Fortaleza",       "Juazeiro do Norte",  "Quixadá",
    "Águas Belas",     "Cabrobo",            "Paulista",
    "Recife",          "Feira de Santana",   "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",        "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",     "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "São Sebastião",   "Curitiba",           "Brasília",       "Cuiabá"
  )
)

results <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

muni_info_fitted <- unified_muni_info %>%
  filter(co_municipio %in% fitted_muni_codes) %>%
  mutate(r = row_number())

cat("Gold-standard municipalities:", nrow(muni_info_fitted), "\n")
print(muni_info_fitted %>% select(co_municipio, Municipality))

# -- Average observed UF across gold-standard municipalities ---------
case_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = mean(res$rho$median))
})

hosp_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = res$rho_hosp$median)
})

death_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = res$rho_death$median)
})

mean_case_uf  <- mean(case_uf_gs$uf_median)
mean_hosp_uf  <- mean(hosp_uf_gs$uf_median)
mean_death_uf <- mean(death_uf_gs$uf_median)

cat("\nMean case UF (gold-standard):",  round(mean_case_uf, 4),  "\n")
cat("Mean hosp UF (gold-standard):",    round(mean_hosp_uf, 4),  "\n")
cat("Mean death UF (gold-standard):",   round(mean_death_uf, 4), "\n\n")

# -- Surveillance capacity index --------------------------------------
surveil_raw <- read_excel(
  "data/Median index of relative surveillance capacity by municipality.xlsx"
) %>%
  transmute(
    co_municipio   = as.integer(CD_MUN) %/% 10L,
    median_surveil = median_surveil
  )

cat("Surveillance data rows:", nrow(surveil_raw), "\n\n")

# -- Spread mean gold-standard UF across all non-gold-standard munis,
#    scaled by relative surveillance capacity -------------------------
muni_geo <- read_municipality(year = 2020, showProgress = FALSE) %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  st_drop_geometry() %>%
  select(co_municipio)

prior_tbl <- muni_geo %>%
  left_join(surveil_raw, by = "co_municipio") %>%
  mutate(
    prior_rho_median       = mean_case_uf  * median_surveil,
    prior_rho_hosp_median  = mean_hosp_uf  * median_surveil,
    prior_rho_death_median = mean_death_uf * median_surveil
  ) %>%
  filter(!is.na(median_surveil))

cat("Prior table rows (surveillance-matched municipalities):",
    nrow(prior_tbl), "\n")
cat("Prior rho median range:       ",
    round(range(prior_tbl$prior_rho_median), 4), "\n")
cat("Prior rho_hosp median range:  ",
    round(range(prior_tbl$prior_rho_hosp_median), 4), "\n")
cat("Prior rho_death median range: ",
    round(range(prior_tbl$prior_rho_death_median), 4), "\n\n")

# -- Visualization ------------------------------------------------------
map_prior <- read_municipality(year = 2020, showProgress = FALSE) %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  left_join(prior_tbl, by = "co_municipio")

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

p_prior_rho_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_median), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior median\n(Case UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map

p_prior_rho_hosp_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_hosp_median), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior median\n(Hosp. UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map

p_prior_rho_death_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_death_median), color = NA) +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior median\n(Death UF)",
    labels = number_format(accuracy = 0.0001), na.value = "grey85"
  ) +
  theme_map

make_prior_dist_plot <- function(median_vec, sigma, y_label, y_labels_fn, y_max) {
  
  mu_vec <- log(median_vec)
  lo_vec <- qlnorm(0.025, mu_vec, sigma)
  hi_vec <- pmin(qlnorm(0.975, mu_vec, sigma), y_max)
  
  df <- prior_tbl %>%
    mutate(median_val = median_vec, prior_lo = lo_vec, prior_hi = hi_vec) %>%
    arrange(median_val) %>%
    mutate(x_order = row_number())
  
  ggplot(df) +
    geom_linerange(
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi),
      color = "grey70", linewidth = 0.2, alpha = 0.2
    ) +
    geom_point(
      aes(x = x_order, y = median_val),
      color = "grey50", size = 0.3, alpha = 0.3
    ) +
    scale_y_continuous(
      labels = y_labels_fn,
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(breaks = NULL) +
    labs(x = "Municipality (sorted by prior median)", y = y_label) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank())
}

p_prior_rho_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_median, sigma = 1,
  y_label = "Case underreporting factor", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 1
)

p_prior_rho_hosp_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_hosp_median, sigma = 0.1,
  y_label = "Hospitalization underreporting factor", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 0.1
)

p_prior_rho_death_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_death_median, sigma = 0.1,
  y_label = "Death underreporting factor", y_labels_fn = number_format(accuracy = 0.0001),
  y_max = 0.1
)

dir.create("figures/C2ext_surveil", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C2ext_surveil/prior_rho_median.png",       p_prior_rho_median,       width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext_surveil/prior_rho_hosp_median.png",  p_prior_rho_hosp_median,  width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext_surveil/prior_rho_death_median.png", p_prior_rho_death_median, width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext_surveil/prior_rho_dist.png",         p_prior_rho_dist,         width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext_surveil/prior_rho_hosp_dist.png",    p_prior_rho_hosp_dist,    width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext_surveil/prior_rho_death_dist.png",   p_prior_rho_death_dist,   width = 12, height = 5, dpi = 500)

dir.create("results", showWarnings = FALSE)
saveRDS(prior_tbl, "results/prior_rho_surveil.rds")
cat("Prior table saved to results/prior_rho_surveil.rds\n")
cat("Rows:", nrow(prior_tbl), "\n")
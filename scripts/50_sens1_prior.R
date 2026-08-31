library(tidyverse)
library(readxl)
library(sf)
library(viridis)
library(scales)
library(patchwork)

source("R/constants.R")
source("R/plotting.R")
source("R/supplementary.R")

results <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

muni_info_fitted <- unified_muni_info %>%
  filter(co_municipio %in% fitted_muni_codes) %>%
  mutate(r = row_number())

cat("Gold-standard municipalities:", nrow(muni_info_fitted), "\n")
print(muni_info_fitted %>% select(co_municipio, Municipality))

# -- Average observed reporting probability across the anchors -------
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

cat("\nMean case reporting probability (anchors):",  round(mean_case_uf, 4),  "\n")
cat("Mean hosp reporting probability (anchors):",    round(mean_hosp_uf, 4),  "\n")
cat("Mean death reporting probability (anchors):",   round(mean_death_uf, 4), "\n\n")

# -- Surveillance capacity index --------------------------------------
surveil_raw <- read_excel(
  "data/Median index of relative surveillance capacity by municipality.xlsx"
) %>%
  transmute(
    co_municipio   = as.integer(CD_MUN) %/% 10L,
    median_surveil = median_surveil
  )

cat("Surveillance data rows:", nrow(surveil_raw), "\n")

# The index is relative and capped at 1, so it is normalised by its mean over
# the gold-standard municipalities, not by the national maximum: a municipality
# with typical anchor surveillance capacity gets the mean anchor UF. Dividing
# by the maximum instead leaves every municipality below the anchor average.
# 51_sens1_sigma.R estimates sigma against this same predictor.
mean_gs_surveil <- surveil_raw %>%
  filter(co_municipio %in% fitted_muni_codes) %>%
  pull(median_surveil) %>%
  mean(na.rm = TRUE)

cat("Mean surveillance index at gold-standard municipalities:",
    round(mean_gs_surveil, 4), "\n\n")

# -- Spread the mean anchor reporting probability across the rest,
#    scaled by relative surveillance capacity -------------------------
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  st_drop_geometry() %>%
  select(co_municipio)

# The published file carries more rows than Brazil has municipalities: it
# includes Lagoa Mirim and Lagoa dos Patos, whose 7-digit codes both collapse to
# 430000 under the conversion above. They match nothing in the geometry and drop
# out of the join. What would matter is a duplicated key that does match, since
# that multiplies rows on the right of a left_join, so that is what is checked.
matched <- surveil_raw$co_municipio[surveil_raw$co_municipio %in% muni_geo$co_municipio]
stopifnot(!any(duplicated(matched)))
cat("Surveillance rows matching a municipality:", length(matched),
    "| unmatched:", nrow(surveil_raw) - length(matched), "\n")

prior_tbl <- muni_geo %>%
  left_join(surveil_raw, by = "co_municipio") %>%
  mutate(
    surveil_rel            = median_surveil / mean_gs_surveil,
    prior_rho_median       = mean_case_uf  * surveil_rel,
    prior_rho_hosp_median  = mean_hosp_uf  * surveil_rel,
    prior_rho_death_median = mean_death_uf * surveil_rel
  ) %>%
  filter(!is.na(median_surveil))

cat("Prior table rows (surveillance-matched municipalities):",
    nrow(prior_tbl), "\n")
cat("Municipalities with no surveillance index:",
    nrow(muni_geo) - nrow(prior_tbl), "\n")
cat("Prior rho median range:       ",
    round(range(prior_tbl$prior_rho_median), 4), "\n")
cat("Prior rho_hosp median range:  ",
    round(range(prior_tbl$prior_rho_hosp_median), 4), "\n")
cat("Prior rho_death median range: ",
    round(range(prior_tbl$prior_rho_death_median), 4), "\n\n")

# -- Visualization ------------------------------------------------------
map_prior <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L) %>%
  left_join(prior_tbl, by = "co_municipio")

theme_map <- theme_map_prior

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

# Overrides the shared version: this variant draws no anchor overlay.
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
    theme_bw(base_size = fig_base_size) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank())
}

p_prior_rho_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_median, sigma = 1,
  y_label = "Case reporting probability", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 1
)

p_prior_rho_hosp_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_hosp_median, sigma = 0.1,
  y_label = "Hospitalization reporting probability", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 0.1
)

p_prior_rho_death_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_death_median, sigma = 0.1,
  y_label = "Death reporting probability", y_labels_fn = number_format(accuracy = 0.0001),
  y_max = 0.1
)

dir.create("figures/C2ext_surveil", showWarnings = FALSE, recursive = TRUE)

dir.create("results", showWarnings = FALSE)
saveRDS(prior_tbl, "results/prior_rho_surveil.rds")
cat("Prior table saved to results/prior_rho_surveil.rds\n")
cat("Rows:", nrow(prior_tbl), "\n")

# ── Supplementary figure ────────────────────────────────────────────

cat("\nSupplementary figures:\n")

save_supp(14, (p_prior_rho_median | p_prior_rho_hosp_median |
               p_prior_rho_death_median) /
              p_prior_rho_dist / p_prior_rho_hosp_dist /
              p_prior_rho_death_dist +
              plot_layout(heights = c(1.3, 1, 1, 1)),
          width = 10, height = 14)

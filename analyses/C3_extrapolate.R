library(tidyverse)
library(sf)
library(geobr)
library(viridis)
library(scales)
library(fields)

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",             "Macapá",
    "Fortaleza",       "Juazeiro do Norte",  "Quixadá",
    "Águas Belas",     "Cabrobo",            "Paulista",
    "Recife",          "Feira de Santana",   "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",        "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",     "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "São Sebastião",   "Curitiba",           "Brasília"
  )
)

results <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

muni_info_fitted <- unified_muni_info %>%
  filter(co_municipio %in% fitted_muni_codes) %>%
  mutate(r = row_number())

cat("Fitted municipalities:", nrow(muni_info_fitted), "\n")
print(muni_info_fitted %>% select(co_municipio, Municipality))

rho_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho %>%
    summarise(
      rho_mean = mean(mean),
      co_municipio = mc,
      Municipality = Municipality[1]
    )
}) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio")

rho_hosp_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho_hosp %>%
    transmute(
      rho_hosp_mean = mean,
      co_municipio  = mc,
      Municipality  = Municipality
    )
}) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio")

rho_death_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho_death %>%
    transmute(
      rho_death_mean = mean,
      co_municipio   = mc,
      Municipality   = Municipality
    )
}) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio")

cat("\nrho summary (time-averaged):\n")
print(rho_draws %>% select(Municipality, rho_mean))
cat("\nrho_hosp summary:\n")
print(rho_hosp_draws %>% select(Municipality, rho_hosp_mean))
cat("\nrho_death summary:\n")
print(rho_death_draws %>% select(Municipality, rho_death_mean))

cat("\nLoading municipality geometries...\n")
muni_geo <- read_municipality(year = 2020, showProgress = FALSE) %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

muni_centroids <- muni_geo %>%
  st_centroid() %>%
  st_transform(crs = 5880) %>%
  mutate(
    lon = st_coordinates(.)[, 1],
    lat = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(co_municipio, lon, lat)

cat("Total municipalities:", nrow(muni_centroids), "\n")

cohort_centroids <- muni_centroids %>%
  filter(co_municipio %in% muni_info_fitted$co_municipio) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio") %>%
  arrange(r)

cat("Fitted municipalities found in geometry:", nrow(cohort_centroids), "\n\n")

coords_all    <- as.matrix(muni_centroids %>% select(lon, lat))
coords_cohort <- as.matrix(cohort_centroids %>% select(lon, lat))

dist_mat   <- fields::rdist(coords_all, coords_cohort)
dist_mat   <- pmax(dist_mat, 100)

idw_power  <- 2
inv_dist   <- 1 / dist_mat^idw_power
weights    <- inv_dist / rowSums(inv_dist)

rho_ordered       <- rho_draws       %>% arrange(r)
rho_hosp_ordered  <- rho_hosp_draws  %>% arrange(r)
rho_death_ordered <- rho_death_draws %>% arrange(r)

prior_rho_mean       <- as.vector(weights %*% rho_ordered$rho_mean)
prior_rho_hosp_mean  <- as.vector(weights %*% rho_hosp_ordered$rho_hosp_mean)
prior_rho_death_mean <- as.vector(weights %*% rho_death_ordered$rho_death_mean)

prior_tbl <- muni_centroids %>%
  mutate(
    prior_rho_mean       = prior_rho_mean,
    prior_rho_hosp_mean  = prior_rho_hosp_mean,
    prior_rho_death_mean = prior_rho_death_mean
  )

cat("Prior rho mean range:       ", round(range(prior_rho_mean), 4), "\n")
cat("Prior rho_hosp mean range:  ", round(range(prior_rho_hosp_mean), 4), "\n")
cat("Prior rho_death mean range: ", round(range(prior_rho_death_mean), 4), "\n\n")

map_prior <- muni_geo %>%
  left_join(prior_tbl, by = "co_municipio")

cohort_sf <- muni_geo %>%
  filter(co_municipio %in% muni_info_fitted$co_municipio) %>%
  st_centroid() %>%
  left_join(muni_info_fitted, by = "co_municipio")

# ── Region-based color assignment for fitted municipalities ─────────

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

get_region_shades <- function(base_color, n) {
  full_ramp <- colorRampPalette(c("white", base_color, "black"))(100)
  idx <- round(seq(20, 70, length.out = n))
  full_ramp[idx]
}

muni_region <- muni_info_fitted %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state")

muni_color_df <- muni_region %>%
  arrange(region, Municipality) %>%
  group_by(region) %>%
  group_modify(~ mutate(.x, muni_color = get_region_shades(region_colors[[.y$region[[1]]]], nrow(.x)))) %>%
  ungroup()
muni_color_vec <- setNames(muni_color_df$muni_color, muni_color_df$Municipality)

# ── Shared map theme ──────────────────────────────────────────────

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

sero_overlay <- list(
  geom_sf(data = cohort_sf, aes(color = Municipality),
          size = 2, shape = 16),
  scale_color_manual(values = muni_color_vec, guide = "none")
)

p_prior_rho_mean <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_mean), color = NA) +
  sero_overlay +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior mean\n(Case UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map
print(p_prior_rho_mean)

p_prior_rho_hosp_mean <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_hosp_mean), color = NA) +
  sero_overlay +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior mean\n(Hosp. UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map
print(p_prior_rho_hosp_mean)

p_prior_rho_death_mean <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_death_mean), color = NA) +
  sero_overlay +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior mean\n(Death UF)",
    labels = number_format(accuracy = 0.0001), na.value = "grey85"
  ) +
  theme_map
print(p_prior_rho_death_mean)

make_prior_dist_plot <- function(mean_vec, sigma, y_label, y_labels_fn) {
  
  mu_vec <- log(mean_vec) - sigma^2 / 2
  lo_vec <- qlnorm(0.025, mu_vec, sigma)
  hi_vec <- qlnorm(0.975, mu_vec, sigma)
  
  df <- prior_tbl %>%
    mutate(mean_val = mean_vec, prior_lo = lo_vec, prior_hi = hi_vec) %>%
    arrange(mean_val) %>%
    mutate(
      x_order   = row_number(),
      is_fitted = co_municipio %in% muni_info_fitted$co_municipio
    ) %>%
    left_join(muni_info_fitted %>% select(co_municipio, Municipality),
              by = "co_municipio")
  
  ggplot(df) +
    geom_linerange(
      data = df %>% filter(!is_fitted),
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi),
      color = "grey70", linewidth = 0.2, alpha = 0.2
    ) +
    geom_point(
      data = df %>% filter(!is_fitted),
      aes(x = x_order, y = mean_val),
      color = "grey50", size = 0.3, alpha = 0.3
    ) +
    geom_linerange(
      data = df %>% filter(is_fitted),
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi, color = Municipality),
      linewidth = 1, alpha = 1.0
    ) +
    geom_point(
      data = df %>% filter(is_fitted),
      aes(x = x_order, y = mean_val, color = Municipality),
      size = 3.0, shape = 21, fill = "white", stroke = 1.5
    ) +
    scale_y_continuous(
      labels = y_labels_fn,
      limits = c(0, max(df$prior_hi, na.rm = TRUE) * 1.15)
    ) +
    scale_x_continuous(breaks = NULL) +
    scale_color_manual(values = muni_color_vec, name = NULL) +
    labs(x = "Municipality (sorted by prior mean)", y = y_label) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position    = "bottom")
}

p_prior_rho_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_mean, sigma = 1,
  y_label = "Case underreporting factor", y_labels_fn = number_format(accuracy = 0.001)
)
print(p_prior_rho_dist)

p_prior_rho_hosp_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_hosp_mean, sigma = 1,
  y_label = "Hospitalization underreporting factor", y_labels_fn = number_format(accuracy = 0.001)
)
print(p_prior_rho_hosp_dist)

p_prior_rho_death_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_death_mean, sigma = 1,
  y_label = "Death underreporting factor", y_labels_fn = number_format(accuracy = 0.0001)
)
print(p_prior_rho_death_dist)

dir.create("figures/C2ext", showWarnings = FALSE)

ggsave("figures/C2ext/prior_rho_mean.png",       p_prior_rho_mean,       width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_hosp_mean.png",  p_prior_rho_hosp_mean,  width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_death_mean.png", p_prior_rho_death_mean, width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_dist.png",       p_prior_rho_dist,       width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_hosp_dist.png",  p_prior_rho_hosp_dist,  width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_death_dist.png", p_prior_rho_death_dist, width = 12, height = 5, dpi = 500)

dir.create("results", showWarnings = FALSE)
saveRDS(prior_tbl, "results/prior_rho_idw.rds")
cat("Prior table saved to results/prior_rho_idw.rds\n")
cat("Rows:", nrow(prior_tbl), "\n")
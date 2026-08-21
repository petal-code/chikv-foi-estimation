library(tidyverse)
library(sf)
library(fields)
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

# ══════════════════════════════════════════════════════════════════
# 1. IDW prior (median-anchored)
# ══════════════════════════════════════════════════════════════════

rho_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho %>%
    summarise(
      rho_median   = mean(median),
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
      rho_hosp_median = median,
      co_municipio    = mc,
      Municipality    = Municipality
    )
}) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio")

rho_death_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho_death %>%
    transmute(
      rho_death_median = median,
      co_municipio      = mc,
      Municipality      = Municipality
    )
}) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio")

cat("\nrho summary (time-averaged posterior median):\n")
print(rho_draws %>% select(Municipality, rho_median))
cat("\nrho_hosp summary:\n")
print(rho_hosp_draws %>% select(Municipality, rho_hosp_median))
cat("\nrho_death summary:\n")
print(rho_death_draws %>% select(Municipality, rho_death_median))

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

cohort_centroids <- muni_centroids %>%
  filter(co_municipio %in% muni_info_fitted$co_municipio) %>%
  left_join(muni_info_fitted %>% select(co_municipio, r), by = "co_municipio") %>%
  arrange(r)

coords_all    <- as.matrix(muni_centroids %>% select(lon, lat))
coords_cohort <- as.matrix(cohort_centroids %>% select(lon, lat))

idw_power <- 2

dist_mat <- fields::rdist(coords_all, coords_cohort)
dist_mat <- pmax(dist_mat, 100)

inv_dist <- 1 / dist_mat^idw_power
weights  <- inv_dist / rowSums(inv_dist)

rho_ordered       <- rho_draws       %>% arrange(r)
rho_hosp_ordered  <- rho_hosp_draws  %>% arrange(r)
rho_death_ordered <- rho_death_draws %>% arrange(r)

prior_rho_median       <- as.vector(weights %*% rho_ordered$rho_median)
prior_rho_hosp_median  <- as.vector(weights %*% rho_hosp_ordered$rho_hosp_median)
prior_rho_death_median <- as.vector(weights %*% rho_death_ordered$rho_death_median)

prior_tbl <- muni_centroids %>%
  mutate(
    prior_rho_median       = prior_rho_median,
    prior_rho_hosp_median  = prior_rho_hosp_median,
    prior_rho_death_median = prior_rho_death_median
  )

cat("\nPrior rho median range:       ", round(range(prior_rho_median), 4), "\n")
cat("Prior rho_hosp median range:  ",   round(range(prior_rho_hosp_median), 4), "\n")
cat("Prior rho_death median range: ",   round(range(prior_rho_death_median), 4), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 2. Leave-one-out sigma (between-municipality IDW prediction error)
# ══════════════════════════════════════════════════════════════════

case_uf_gs  <- rho_ordered       %>% transmute(co_municipio, uf_median = rho_median)
hosp_uf_gs  <- rho_hosp_ordered  %>% transmute(co_municipio, uf_median = rho_hosp_median)
death_uf_gs <- rho_death_ordered %>% transmute(co_municipio, uf_median = rho_death_median)

loo_idw_sigma <- function(uf_df, coords_df) {
  df <- uf_df %>% left_join(coords_df, by = "co_municipio")
  n  <- nrow(df)
  
  log_errors <- map_dbl(seq_len(n), function(i) {
    train <- df[-i, ]
    test  <- df[i, ]
    
    d <- sqrt((train$lon - test$lon)^2 + (train$lat - test$lat)^2)
    d <- pmax(d, 100)
    
    w <- (1 / d^idw_power) / sum(1 / d^idw_power)
    predicted_i <- sum(w * train$uf_median)
    observed_i  <- test$uf_median
    
    log(observed_i / predicted_i)
  })
  
  log_errors
}

loo_log_errors_case  <- loo_idw_sigma(case_uf_gs,  cohort_centroids)
loo_log_errors_hosp  <- loo_idw_sigma(hosp_uf_gs,  cohort_centroids)
loo_log_errors_death <- loo_idw_sigma(death_uf_gs, cohort_centroids)

sigma_case_between  <- sd(loo_log_errors_case)
sigma_hosp_between  <- sd(loo_log_errors_hosp)
sigma_death_between <- sd(loo_log_errors_death)

cat("Between-municipality sigma (LOO) — case:",  round(sigma_case_between, 3),
    "| hosp:", round(sigma_hosp_between, 3),
    "| death:", round(sigma_death_between, 3), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 3. Within-municipality year-to-year variance (case only — rho[t] is
#    time-varying; rho_hosp/rho_death are scalar, no within component)
# ══════════════════════════════════════════════════════════════════

within_log_errors <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  rho_yearly <- res$rho$median
  muni_mean  <- mean(rho_yearly)
  
  tibble(
    co_municipio = mc,
    year         = res$rho$year,
    rho_t        = rho_yearly,
    muni_mean    = muni_mean,
    log_error    = log(rho_t / muni_mean)
  )
})

within_var_case <- var(within_log_errors$log_error)

cat("Within-municipality year-to-year variance (case):",
    round(within_var_case, 4), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 4. Final sigma — total variance for case (between + within),
#    between-only for hosp/death (no within component)
# ══════════════════════════════════════════════════════════════════

sigma_case  <- sqrt(sigma_case_between^2 + within_var_case)
sigma_hosp  <- sigma_hosp_between
sigma_death <- sigma_death_between

cat("Final sigma — case:",  round(sigma_case, 3),
    "| hosp:", round(sigma_hosp, 3),
    "| death:", round(sigma_death, 3), "\n\n")

idw_sigma_tbl <- tibble(
  outcome = c("case", "hosp", "death"),
  sigma   = c(sigma_case, sigma_hosp, sigma_death)
)

dir.create("results", showWarnings = FALSE)
saveRDS(idw_sigma_tbl, "results/idw_sigma.rds")
cat("Sigma table saved to results/idw_sigma.rds\n")
print(idw_sigma_tbl)

# ══════════════════════════════════════════════════════════════════
# 5. Visualization (unchanged structure — sigma now dynamic)
# ══════════════════════════════════════════════════════════════════

map_prior <- muni_geo %>%
  left_join(prior_tbl, by = "co_municipio")

cohort_sf <- muni_geo %>%
  filter(co_municipio %in% muni_info_fitted$co_municipio) %>%
  st_centroid() %>%
  left_join(muni_info_fitted, by = "co_municipio")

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

p_prior_rho_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_median), color = NA) +
  sero_overlay +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior median\n(Case UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map

p_prior_rho_hosp_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_hosp_median), color = NA) +
  sero_overlay +
  coord_sf(xlim = c(-75, -34)) +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior median\n(Hosp. UF)",
    labels = number_format(accuracy = 0.001), na.value = "grey85"
  ) +
  theme_map

p_prior_rho_death_median <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_death_median), color = NA) +
  sero_overlay +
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
      aes(x = x_order, y = median_val),
      color = "grey50", size = 0.3, alpha = 0.3
    ) +
    geom_linerange(
      data = df %>% filter(is_fitted),
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi, color = Municipality),
      linewidth = 1, alpha = 1.0
    ) +
    geom_point(
      data = df %>% filter(is_fitted),
      aes(x = x_order, y = median_val, color = Municipality),
      size = 3.0, shape = 21, fill = "white", stroke = 1.5
    ) +
    scale_y_continuous(
      labels = y_labels_fn,
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(breaks = NULL) +
    scale_color_manual(values = muni_color_vec, name = NULL) +
    labs(x = "Municipality (sorted by prior median)", y = y_label) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position    = "bottom")
}

p_prior_rho_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_median, sigma = sigma_case,
  y_label = "Case underreporting factor", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 1
)

p_prior_rho_hosp_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_hosp_median, sigma = sigma_hosp,
  y_label = "Hospitalization underreporting factor", y_labels_fn = number_format(accuracy = 0.001),
  y_max = 0.1
)

p_prior_rho_death_dist <- make_prior_dist_plot(
  prior_tbl$prior_rho_death_median, sigma = sigma_death,
  y_label = "Death underreporting factor", y_labels_fn = number_format(accuracy = 0.0001),
  y_max = 0.1
)

dir.create("figures/C2ext", showWarnings = FALSE)

ggsave("figures/C2ext/prior_rho_mean.png",       p_prior_rho_median,       width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_hosp_mean.png",  p_prior_rho_hosp_median,  width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_death_mean.png", p_prior_rho_death_median, width = 6, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_dist.png",       p_prior_rho_dist,         width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_hosp_dist.png",  p_prior_rho_hosp_dist,    width = 12, height = 5, dpi = 500)
ggsave("figures/C2ext/prior_rho_death_dist.png", p_prior_rho_death_dist,   width = 12, height = 5, dpi = 500)

saveRDS(prior_tbl, "results/prior_rho_idw.rds")
cat("Prior table saved to results/prior_rho_idw.rds\n")
cat("Rows:", nrow(prior_tbl), "\n")
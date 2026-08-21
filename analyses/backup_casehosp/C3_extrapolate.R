# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV — Stage 2 prior generation  (v3-compatible)
#
# Spreads rho and rho_hosp posteriors from fitted municipalities
# to all Brazilian municipalities via inverse distance weighting (IDW).
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(sf)
library(geobr)
library(viridis)
library(scales)
library(fields)

# ══════════════════════════════════════════════════════════════════
# 0. Settings
# ══════════════════════════════════════════════════════════════════

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

# v3의 unified_muni_info — target_munis 필터 후 실제 fit된 것만 사용
# results 객체에서 성공적으로 fit된 municipality만 사용
fitted_muni_codes <- as.integer(names(results))

muni_info_v3 <- unified_muni_info %>%
  filter(co_municipio %in% fitted_muni_codes) %>%
  mutate(r = row_number())

cat("Fitted municipalities:", nrow(muni_info_v3), "\n")
print(muni_info_v3 %>% select(co_municipio, Municipality))

# ══════════════════════════════════════════════════════════════════
# 1. Extract posterior summaries from Stage 1 (v3) fit results
# ══════════════════════════════════════════════════════════════════

# v3에서 rho는 municipality마다 개별 fit이므로
# results 리스트에서 rho 요약을 직접 추출

# rho: 각 municipality의 연도별 rho 사후분포를 시간 평균
rho_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho %>%
    summarise(
      rho_mean = mean(mean),
      rho_sd   = mean(sd),   # 시간평균 SD (보수적)
      co_municipio = mc,
      Municipality = Municipality[1]
    )
}) %>%
  left_join(muni_info_v3 %>% select(co_municipio, r), by = "co_municipio")

# rho_hosp: municipality별 단일 값
rho_hosp_draws <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$rho_hosp %>%
    transmute(
      rho_hosp_mean = mean,
      rho_hosp_sd   = sd,
      co_municipio  = mc,
      Municipality  = Municipality
    )
}) %>%
  left_join(muni_info_v3 %>% select(co_municipio, r), by = "co_municipio")

cat("\nStage 1 rho summary (time-averaged):\n")
print(rho_draws %>% select(Municipality, rho_mean, rho_sd))
cat("\nStage 1 rho_hosp summary:\n")
print(rho_hosp_draws %>% select(Municipality, rho_hosp_mean, rho_hosp_sd))

# ══════════════════════════════════════════════════════════════════
# 2. Municipality centroids — all Brazil
# ══════════════════════════════════════════════════════════════════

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
  filter(co_municipio %in% muni_info_v3$co_municipio) %>%
  left_join(muni_info_v3 %>% select(co_municipio, r), by = "co_municipio") %>%
  arrange(r)

cat("Fitted municipalities found in geometry:", nrow(cohort_centroids), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 3. Inverse distance weighting
# ══════════════════════════════════════════════════════════════════

coords_all    <- as.matrix(muni_centroids %>% select(lon, lat))
coords_cohort <- as.matrix(cohort_centroids %>% select(lon, lat))

dist_mat   <- fields::rdist(coords_all, coords_cohort)
dist_mat   <- pmax(dist_mat, 100)

idw_power  <- 2
inv_dist   <- 1 / dist_mat^idw_power
weights    <- inv_dist / rowSums(inv_dist)

# cohort_centroids 순서와 rho_draws 순서를 r 기준으로 정렬
rho_ordered      <- rho_draws %>% arrange(r)
rho_hosp_ordered <- rho_hosp_draws %>% arrange(r)

rho_mean_vec    <- rho_ordered$rho_mean
rho_sd_vec      <- rho_ordered$rho_sd

prior_rho_mean  <- as.vector(weights %*% rho_mean_vec)
prior_rho_sd    <- as.vector(sqrt(weights^2 %*% rho_sd_vec^2))

rho_hosp_mean_vec   <- rho_hosp_ordered$rho_hosp_mean
rho_hosp_sd_vec     <- rho_hosp_ordered$rho_hosp_sd

prior_rho_hosp_mean <- as.vector(weights %*% rho_hosp_mean_vec)
prior_rho_hosp_sd   <- as.vector(sqrt(weights^2 %*% rho_hosp_sd_vec^2))

prior_tbl <- muni_centroids %>%
  mutate(
    prior_rho_mean      = prior_rho_mean,
    prior_rho_sd        = prior_rho_sd,
    prior_rho_hosp_mean = prior_rho_hosp_mean,
    prior_rho_hosp_sd   = prior_rho_hosp_sd
  )

cat("Prior rho mean range:     ", round(range(prior_rho_mean), 4), "\n")
cat("Prior rho_hosp mean range:", round(range(prior_rho_hosp_mean), 4), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 4. Join to geometry
# ══════════════════════════════════════════════════════════════════

map_prior <- muni_geo %>%
  left_join(prior_tbl, by = "co_municipio")

cohort_sf <- muni_geo %>%
  filter(co_municipio %in% muni_info_v3$co_municipio) %>%
  st_centroid() %>%
  left_join(muni_info_v3, by = "co_municipio")

# ══════════════════════════════════════════════════════════════════
# 5. Shared map theme
# ══════════════════════════════════════════════════════════════════

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position  = "right",
    legend.key.width  = unit(0.4, "cm"),
    legend.key.height = unit(1.5, "cm"),
    plot.title        = element_text(face = "bold", size = 12),
    plot.subtitle     = element_text(size = 9, color = "grey40")
  )

sero_overlay <- list(
  geom_sf(data = cohort_sf, color = "#FF3333",
          size = 2, shape = 16),
  geom_sf_label(data = cohort_sf, aes(label = Municipality),
                size = 2.5, fontface = "bold",
                nudge_y = 0.5)
)

# ══════════════════════════════════════════════════════════════════
# 6–7. Maps (구버전과 동일 구조)
# ══════════════════════════════════════════════════════════════════

p_prior_rho_mean <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_mean), color = NA) +
  sero_overlay +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior mean\n(rho)",
    labels = percent_format(accuracy = 0.1), na.value = "grey85"
  ) +
  labs(title    = "Case underreporting factor — prior mean",
       subtitle = paste0("IDW from ", nrow(muni_info_v3), " fitted municipalities")) +
  theme_map
print(p_prior_rho_mean)

p_prior_rho_sd <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_sd), color = NA) +
  sero_overlay +
  scale_fill_viridis_c(
    option = "mako", name = "Prior SD\n(rho)",
    labels = percent_format(accuracy = 0.1), na.value = "grey85"
  ) +
  labs(title    = "Case underreporting factor — prior SD",
       subtitle = paste0("IDW from ", nrow(muni_info_v3), " fitted municipalities")) +
  theme_map
print(p_prior_rho_sd)

p_prior_rho_hosp_mean <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_hosp_mean), color = NA) +
  sero_overlay +
  scale_fill_viridis_c(
    option = "plasma", name = "Prior mean\n(rho_hosp)",
    labels = percent_format(accuracy = 0.1), na.value = "grey85"
  ) +
  labs(title    = "Hospitalization underreporting factor — prior mean",
       subtitle = paste0("IDW from ", nrow(muni_info_v3), " fitted municipalities")) +
  theme_map
print(p_prior_rho_hosp_mean)

p_prior_rho_hosp_sd <- ggplot(map_prior) +
  geom_sf(aes(fill = prior_rho_hosp_sd), color = NA) +
  sero_overlay +
  scale_fill_viridis_c(
    option = "mako", name = "Prior SD\n(rho_hosp)",
    labels = percent_format(accuracy = 0.1), na.value = "grey85"
  ) +
  labs(title    = "Hospitalization underreporting factor — prior SD",
       subtitle = paste0("IDW from ", nrow(muni_info_v3), " fitted municipalities")) +
  theme_map
print(p_prior_rho_hosp_sd)

# ══════════════════════════════════════════════════════════════════
# 8. Distribution plots
# ══════════════════════════════════════════════════════════════════

plot_prior <- prior_tbl %>%
  arrange(prior_rho_mean) %>%
  mutate(
    x_order   = row_number(),
    is_fitted = co_municipio %in% muni_info_v3$co_municipio
  ) %>%
  left_join(muni_info_v3 %>% select(co_municipio, Municipality),
            by = "co_municipio")

p_prior_rho_dist <- ggplot() +
  geom_linerange(
    data = plot_prior %>% filter(!is_fitted),
    aes(x = x_order,
        ymin = pmax(prior_rho_mean - prior_rho_sd, 0),
        ymax = prior_rho_mean + prior_rho_sd),
    color = "grey70", linewidth = 0.2, alpha = 0.2
  ) +
  geom_point(
    data = plot_prior %>% filter(!is_fitted),
    aes(x = x_order, y = prior_rho_mean),
    color = "grey50", size = 0.3, alpha = 0.3
  ) +
  geom_linerange(
    data = plot_prior %>% filter(is_fitted),
    aes(x = x_order,
        ymin = pmax(prior_rho_mean - prior_rho_sd, 0),
        ymax = prior_rho_mean + prior_rho_sd,
        color = Municipality),
    linewidth = 3.0, alpha = 1.0
  ) +
  geom_point(
    data = plot_prior %>% filter(is_fitted),
    aes(x = x_order, y = prior_rho_mean, color = Municipality),
    size = 3.0, shape = 21, fill = "white", stroke = 1.5
  ) +
  geom_text(
    data = plot_prior %>% filter(is_fitted),
    aes(x = x_order,
        y = prior_rho_mean + prior_rho_sd + 0.005,
        label = Municipality, color = Municipality),
    size = 2.0, angle = 45, hjust = 0
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, max(plot_prior$prior_rho_mean +
                        plot_prior$prior_rho_sd, na.rm = TRUE) * 1.15)
  ) +
  scale_x_continuous(breaks = NULL) +
  scale_color_manual(
    values = setNames(
      colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(nrow(muni_info_v3)),
      muni_info_v3$Municipality
    ),
    name = NULL
  ) +
  labs(
    title = "Case underreporting factor — prior distribution (all municipalities)",
    x     = "Municipality (sorted by prior mean)",
    y     = "rho"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position    = "bottom")
print(p_prior_rho_dist)

# rho_hosp distribution
plot_prior_hosp <- prior_tbl %>%
  arrange(prior_rho_hosp_mean) %>%
  mutate(
    x_order   = row_number(),
    is_fitted = co_municipio %in% muni_info_v3$co_municipio
  ) %>%
  left_join(muni_info_v3 %>% select(co_municipio, Municipality),
            by = "co_municipio")

p_prior_rho_hosp_dist <- ggplot() +
  geom_linerange(
    data = plot_prior_hosp %>% filter(!is_fitted),
    aes(x = x_order,
        ymin = pmax(prior_rho_hosp_mean - prior_rho_hosp_sd, 0),
        ymax = prior_rho_hosp_mean + prior_rho_hosp_sd),
    color = "grey70", linewidth = 0.2, alpha = 0.2
  ) +
  geom_point(
    data = plot_prior_hosp %>% filter(!is_fitted),
    aes(x = x_order, y = prior_rho_hosp_mean),
    color = "grey50", size = 0.3, alpha = 0.3
  ) +
  geom_linerange(
    data = plot_prior_hosp %>% filter(is_fitted),
    aes(x = x_order,
        ymin = pmax(prior_rho_hosp_mean - prior_rho_hosp_sd, 0),
        ymax = prior_rho_hosp_mean + prior_rho_hosp_sd,
        color = Municipality),
    linewidth = 3.0, alpha = 1.0
  ) +
  geom_point(
    data = plot_prior_hosp %>% filter(is_fitted),
    aes(x = x_order, y = prior_rho_hosp_mean, color = Municipality),
    size = 3.0, shape = 21, fill = "white", stroke = 1.5
  ) +
  geom_text(
    data = plot_prior_hosp %>% filter(is_fitted),
    aes(x = x_order,
        y = prior_rho_hosp_mean + prior_rho_hosp_sd + 0.0005,
        label = Municipality, color = Municipality),
    size = 2.0, angle = 45, hjust = 0
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, max(plot_prior_hosp$prior_rho_hosp_mean +
                        plot_prior_hosp$prior_rho_hosp_sd, na.rm = TRUE) * 1.15)
  ) +
  scale_x_continuous(breaks = NULL) +
  scale_color_manual(
    values = setNames(
      colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))(nrow(muni_info_v3)),
      muni_info_v3$Municipality
    ),
    name = NULL
  ) +
  labs(
    title = "Hospitalization underreporting factor — prior distribution (all municipalities)",
    x     = "Municipality (sorted by prior mean)",
    y     = "rho_hosp"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position    = "bottom")
print(p_prior_rho_hosp_dist)

# ══════════════════════════════════════════════════════════════════
# 9. Save
# ══════════════════════════════════════════════════════════════════

saveRDS(prior_tbl, "data/prior_rho_idw.rds")
cat("Prior table saved to data/prior_rho_idw.rds\n")
cat("Rows:", nrow(prior_tbl), "\n")

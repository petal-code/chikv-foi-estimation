library(tidyverse)
library(sf)
library(fields)

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

# ── 결과 불러오기 ──────────────────────────────────────────────────
# results_s1   <- readRDS("results/chikv_stage1_results.rds")
# results_s2   <- readRDS("results/chikv_national_full.rds")
results_s1   <- results
results_s2   <- results_full

# Stage 1 키가 municipality 코드로 돼있는지 확인
cat("Stage 1 municipalities:", length(results_s1), "\n")
cat("Stage 2 municipalities:", length(results_s2), "\n")

# ── 두 결과 합치기 ─────────────────────────────────────────────────
# Stage 2에 이미 Stage 1 지역이 포함돼있을 수 있으니
# Stage 1 우선으로 merge (더 좋은 추정값)
results_merged <- c(
  results_s1,
  results_s2[!names(results_s2) %in% names(results_s1)]
)

cat("Merged municipalities:", length(results_merged), "\n")

# ── 연도별 FOI 추출 ────────────────────────────────────────────────
foi_annual <- map_dfr(results_merged, function(res) {
  res$lambda %>%
    select(co_municipio, year, foi_mean = mean, foi_q5 = q5, foi_q95 = q95)
})

cat("FOI rows:", nrow(foi_annual), "\n")
cat("Fitted municipalities:", n_distinct(foi_annual$co_municipio), "\n")

# ── 전국 municipality 지오메트리 + 센트로이드 ──────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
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

cat("Total municipalities in geometry:", nrow(muni_centroids), "\n")

# ── 피팅된 지역 / 안된 지역 분리 ──────────────────────────────────
fitted_munis   <- unique(foi_annual$co_municipio)
unfitted_munis <- muni_centroids %>%
  filter(!co_municipio %in% fitted_munis) %>%
  pull(co_municipio)

cat("Fitted:   ", length(fitted_munis), "\n")
cat("Unfitted: ", length(unfitted_munis), "\n")

# ── 연도별 IDW 외삽 ────────────────────────────────────────────────
idw_power <- 2

coords_all      <- muni_centroids %>%
  filter(co_municipio %in% unfitted_munis) %>%
  select(lon, lat) %>%
  as.matrix()

coords_fitted   <- muni_centroids %>%
  filter(co_municipio %in% fitted_munis) %>%
  select(lon, lat) %>%
  as.matrix()

# 거리 행렬: unfitted × fitted
dist_mat  <- fields::rdist(coords_all, coords_fitted)
dist_mat  <- pmax(dist_mat, 100)
inv_dist  <- 1 / dist_mat^idw_power
weights   <- inv_dist / rowSums(inv_dist)

# 연도별로 IDW 적용
foi_extrap <- map_dfr(years, function(yr) {
  
  # 피팅된 지역의 해당 연도 FOI
  foi_yr <- foi_annual %>%
    filter(year == yr) %>%
    arrange(match(co_municipio, fitted_munis))
  
  # weights 열 순서와 foi_yr 행 순서 맞추기
  fitted_order <- muni_centroids %>%
    filter(co_municipio %in% fitted_munis) %>%
    pull(co_municipio)
  
  foi_vec_mean <- foi_yr$foi_mean[match(fitted_order, foi_yr$co_municipio)]
  foi_vec_q5   <- foi_yr$foi_q5[  match(fitted_order, foi_yr$co_municipio)]
  foi_vec_q95  <- foi_yr$foi_q95[ match(fitted_order, foi_yr$co_municipio)]
  
  tibble(
    co_municipio = muni_centroids %>%
      filter(co_municipio %in% unfitted_munis) %>%
      pull(co_municipio),
    year     = yr,
    foi_mean = as.vector(weights %*% foi_vec_mean),
    foi_q5   = as.vector(weights %*% foi_vec_q5),
    foi_q95  = as.vector(weights %*% foi_vec_q95),
    source   = "extrapolated"
  )
})

# ── 피팅된 지역에도 source 컬럼 추가 후 전체 합치기 ───────────────
foi_fitted <- foi_annual %>%
  mutate(source = if_else(
    co_municipio %in% names(results_s1),
    "stage1", "stage2"
  ))

foi_full <- bind_rows(foi_fitted, foi_extrap) %>%
  arrange(co_municipio, year)

cat("\nFOI full coverage:\n")
cat("  stage1:       ", sum(foi_full$source == "stage1"),       "rows\n")
cat("  stage2:       ", sum(foi_full$source == "stage2"),       "rows\n")
cat("  extrapolated: ", sum(foi_full$source == "extrapolated"), "rows\n")
cat("  Total munis:  ", n_distinct(foi_full$co_municipio),      "\n")

saveRDS(foi_full, "results/foi_full_national.rds")
cat("Saved: results/foi_full_national.rds\n")

# ── 지도 확인 (연평균 FOI) ─────────────────────────────────────────
foi_avg <- foi_full %>%
  group_by(co_municipio, source) %>%
  summarise(foi_mean = mean(foi_mean), .groups = "drop")

map_foi_full <- muni_geo %>%
  left_join(foi_avg, by = "co_municipio")

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm")
  )

p_map_foi_full <- ggplot(map_foi_full) +
  geom_sf(aes(fill = foi_mean), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Mean FOI",
    trans    = "log10",
    na.value = "grey85",
    labels   = scales::percent_format(accuracy = 0.01)
  ) +
  labs(
    title    = "Mean annual FOI — full national coverage",
    subtitle = "Stage 1 + Stage 2 fitted | Grey: geometry only (no cases)"
  ) +
  theme_map

print(p_map_foi_full)
ggsave("figures/c4_case/map_foi_full.png", p_map_foi_full,
       width = 6, height = 4, dpi = 500)


library(gganimate)

foi_annual_full <- foi_full %>%
  select(co_municipio, year, foi_mean, foi_q5, foi_q95, source)

map_foi_annual_full <- muni_geo %>%
  cross_join(tibble(year = years)) %>%
  left_join(foi_annual_full, by = c("co_municipio", "year"))

p_map_foi_anim_full <- ggplot(map_foi_annual_full) +
  geom_sf(aes(fill = foi_mean), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "FOI",
    trans    = "log10",
    na.value = "grey85",
    labels   = percent_format(accuracy = 0.01)
  ) +
  labs(title = "Annual force of infection (FOI) — {current_frame}") +
  theme_map +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13)
  ) +
  transition_manual(year)

anim_full <- animate(
  p_map_foi_anim_full,
  nframes  = length(years),
  fps      = 1,
  width    = 600,
  height   = 400,
  renderer = gifski_renderer()
)

anim_save("figures/c4_case/map_foi_annual_full.gif", anim_full)
cat("Saved: figures/c4_case/map_foi_annual_full.gif\n")

##

# ══════════════════════════════════════════════════════════════════
# Immune profiling: seroprevalence from FOI
# 가정: FOI = 0 before 2015, 감염 후 영구면역
# seroprevalence(a, t) = 1 - exp(-sum of FOI from birth to t)
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(sf)
library(viridis)
library(scales)
library(gganimate)

years      <- 2015:2025
year_start <- min(years)

# ── 인구 데이터 (연령별 가중치용) ──────────────────────────────────
pop_2015 <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
  filter(year == 2015, age_group != "Total") %>%
  mutate(
    co_municipio = as.integer(code_muni),
    age_yrs = case_when(
      age_group == "From 0 to 4 years"     ~ 2L,   # 연령대 중간값
      age_group == "From 5 to 9 years"     ~ 7L,
      age_group == "From 10 to 14 years"   ~ 12L,
      age_group == "From 15 to 19 years"   ~ 17L,
      age_group == "From 20 to 24 years"   ~ 22L,
      age_group == "From 25 to 29 years"   ~ 27L,
      age_group == "From 30 to 34 years"   ~ 32L,
      age_group == "From 35 to 39 years"   ~ 37L,
      age_group == "From 40 to 44 years"   ~ 42L,
      age_group == "From 45 to 49 years"   ~ 47L,
      age_group == "From 50 to 54 years"   ~ 52L,
      age_group == "From 55 to 59 years"   ~ 57L,
      age_group == "From 60 to 64 years"   ~ 62L,
      age_group == "From 65 to 69 years"   ~ 67L,
      age_group == "From 70 to 74 years"   ~ 72L,
      age_group == "From 75 to 79 years"   ~ 77L,
      age_group == "From 80 years or more" ~ 82L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(age_yrs)) %>%
  group_by(co_municipio, age_yrs) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# ── municipality별 연도별 FOI (foi_full에서) ───────────────────────
# foi_full: co_municipio, year, foi_mean 컬럼 있음

foi_wide <- foi_full %>%
  select(co_municipio, year, foi_mean) %>%
  pivot_wider(names_from = year, values_from = foi_mean,
              names_prefix = "foi_")

# ── seroprevalence 계산 함수 ───────────────────────────────────────
# 2025년 기준, 나이 a인 사람은 (2025 - a)년생
# 그 사람이 경험한 FOI = 출생 이후 ~ 2025까지
# FOI < 2015이면 0으로 가정

calc_sero_pop <- function(foi_vec, survey_year, pop_df) {
  # foi_vec: named vector, names = years (2015:2025)
  # survey_year: 몇 년도 기준 seroprevalence
  # pop_df: co_municipio별 age_yrs, pop
  
  ages <- unique(pop_df$age_yrs)
  
  sero_by_age <- map_dfr(ages, function(a) {
    birth_yr   <- survey_year - a
    # 경험한 연도: max(2015, birth_yr) ~ survey_year
    exp_years  <- years[years >= max(year_start, birth_yr) &
                          years <= survey_year]
    cum_foi    <- sum(foi_vec[as.character(exp_years)], na.rm = TRUE)
    sero       <- 1 - exp(-cum_foi)
    tibble(age_yrs = a, sero = sero)
  })
  
  # 인구 가중 평균
  pop_df %>%
    left_join(sero_by_age, by = "age_yrs") %>%
    summarise(
      sero_pop = sum(sero * pop, na.rm = TRUE) / sum(pop, na.rm = TRUE),
      .groups  = "drop"
    ) %>%
    pull(sero_pop)
}

# ── 전체 municipality × 연도별 seroprevalence 계산 ────────────────
all_munis <- unique(foi_full$co_municipio)

cat("Calculating seroprevalence for", length(all_munis),
    "municipalities ×", length(years), "years...\n")

sero_annual <- map_dfr(all_munis, function(mc) {
  
  foi_mc <- foi_full %>%
    filter(co_municipio == mc) %>%
    select(year, foi_mean) %>%
    deframe()   # named vector: year → foi_mean
  
  pop_mc <- pop_2015 %>%
    filter(co_municipio == mc)
  
  # 인구 없으면 전국 평균 인구구조 사용
  if (nrow(pop_mc) == 0) {
    pop_mc <- pop_2015 %>%
      group_by(age_yrs) %>%
      summarise(pop = mean(pop), .groups = "drop") %>%
      mutate(co_municipio = mc)
  }
  
  map_dfr(years, function(yr) {
    sp <- calc_sero_pop(foi_mc, yr, pop_mc)
    tibble(co_municipio = mc, year = yr, sero_pop = sp)
  })
})

cat("Done. Rows:", nrow(sero_annual), "\n")
saveRDS(sero_annual, "results/seroprevalence_annual.rds")

# ── 지도 데이터 준비 ───────────────────────────────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 13,
                                      hjust = 0.5),
    plot.subtitle      = element_text(size = 9, color = "grey40",
                                      hjust = 0.5)
  )

# ── 2025년 기준 seroprevalence 지도 ───────────────────────────────
map_sero_annual <- map_sero_annual %>%
  mutate(sero_pop = pmax(sero_pop, 1e-4))   # 0.01% 하한

sero_2025 <- sero_annual %>% filter(year == 2025)

map_sero_2025 <- muni_geo %>%
  left_join(sero_2025, by = "co_municipio")

p_map_sero_2025 <- ggplot(map_sero_2025) +
  geom_sf(aes(fill = sero_pop), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Seroprevalence",
    # limits   = c(0, 1),
    # trans    = "log1p",
    trans    = "log10",
    limits   = c(1e-4, 1),
    labels   = percent_format(accuracy = 1),
    na.value = "grey85"
  ) +
  labs(
    title    = "Population-weighted seroprevalence — 2025",
    subtitle = "Based on cumulative FOI since 2015"
  ) +
  theme_map

# print(p_map_sero_2025)
ggsave("figures/c4_case/map_sero_2025.png", p_map_sero_2025,
       width = 6, height = 4, dpi = 500)

# ── 움짤: 연도별 seroprevalence ────────────────────────────────────
map_sero_annual <- muni_geo %>%
  cross_join(tibble(year = years)) %>%
  left_join(sero_annual, by = c("co_municipio", "year"))

map_sero_annual <- map_sero_annual %>%
  mutate(sero_pop = pmax(sero_pop, 1e-4))   # 0.01% 하한

p_map_sero_anim <- ggplot(map_sero_annual) +
  geom_sf(aes(fill = sero_pop), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Seroprevalence",
    # limits   = c(0, 1),
    # trans    = "log1p",
    trans    = "log10",
    limits   = c(1e-4, 1),
    labels   = percent_format(accuracy = 1),
    na.value = "grey85"
  ) +
  labs(title = "Population seroprevalence — {current_frame}") +
  theme_map +
  theme(legend.position = "none") +
  transition_manual(year)

anim_sero <- animate(
  p_map_sero_anim,
  nframes  = length(years),
  fps      = 1,
  width    = 600,
  height   = 400,
  renderer = gifski_renderer()
)

anim_save("figures/c4_case/map_sero_annual.gif", anim_sero)
cat("Saved: figures/c4_case/map_sero_annual.gif\n")

##
# ── seroprevalence 재계산 (q5/q95 포함) ───────────────────────────

calc_sero_pop_full <- function(foi_mean_vec, foi_q5_vec, foi_q95_vec,
                               survey_year, pop_df) {
  ages <- unique(pop_df$age_yrs)
  
  sero_by_age <- map_dfr(ages, function(a) {
    birth_yr  <- survey_year - a
    exp_years <- years[years >= max(year_start, birth_yr) &
                         years <= survey_year]
    yrs_chr   <- as.character(exp_years)
    
    cum_foi_mean <- sum(foi_mean_vec[yrs_chr], na.rm = TRUE)
    cum_foi_q5   <- sum(foi_q5_vec[  yrs_chr], na.rm = TRUE)
    cum_foi_q95  <- sum(foi_q95_vec[ yrs_chr], na.rm = TRUE)
    
    tibble(
      age_yrs   = a,
      sero_mean = 1 - exp(-cum_foi_mean),
      sero_lo   = 1 - exp(-cum_foi_q95),  # FOI 높을수록 sero 높음 → 반전
      sero_hi   = 1 - exp(-cum_foi_q5)
    )
  })
  
  pop_df %>%
    left_join(sero_by_age, by = "age_yrs") %>%
    summarise(
      sero_mean = sum(sero_mean * pop, na.rm = TRUE) / sum(pop, na.rm = TRUE),
      sero_lo   = sum(sero_lo   * pop, na.rm = TRUE) / sum(pop, na.rm = TRUE),
      sero_hi   = sum(sero_hi   * pop, na.rm = TRUE) / sum(pop, na.rm = TRUE),
      .groups   = "drop"
    )
}

cat("Calculating seroprevalence with CI...\n")

sero_annual_ci <- map_dfr(all_munis, function(mc) {
  
  foi_mc <- foi_full %>% filter(co_municipio == mc)
  
  foi_mean_vec <- deframe(foi_mc %>% select(year, foi_mean))
  foi_q5_vec   <- deframe(foi_mc %>% select(year, foi_q5))
  foi_q95_vec  <- deframe(foi_mc %>% select(year, foi_q95))
  
  pop_mc <- pop_2015 %>% filter(co_municipio == mc)
  if (nrow(pop_mc) == 0) {
    pop_mc <- pop_2015 %>%
      group_by(age_yrs) %>%
      summarise(pop = mean(pop), .groups = "drop") %>%
      mutate(co_municipio = mc)
  }
  
  map_dfr(years, function(yr) {
    res <- calc_sero_pop_full(foi_mean_vec, foi_q5_vec, foi_q95_vec,
                              yr, pop_mc)
    tibble(co_municipio = mc, year = yr,
           sero_mean = res$sero_mean,
           sero_lo   = res$sero_lo,
           sero_hi   = res$sero_hi)
  })
})

saveRDS(sero_annual_ci, "results/seroprevalence_annual_ci.rds")
cat("Done. Rows:", nrow(sero_annual_ci), "\n")

# ── 지역 매핑 ──────────────────────────────────────────────────────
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

# ── 2025년 strip plot ──────────────────────────────────────────────
sero_2025_ci <- sero_annual_ci %>%
  filter(year == 2025) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  arrange(region, desc(sero_mean)) %>%
  mutate(x_order = row_number())

# 지역 경계선 위치
region_breaks <- sero_2025_ci %>%
  group_by(region) %>%
  summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")

p_sero_strip <- ggplot(sero_2025_ci, aes(x = x_order)) +
  # 신뢰구간
  geom_linerange(
    aes(ymin = sero_lo, ymax = sero_hi, color = region),
    alpha = 0.3, linewidth = 0.4
  ) +
  # 평균
  geom_point(
    aes(y = sero_mean, color = region),
    size = 0.6, alpha = 0.8
  ) +
  # 지역 구분선
  geom_vline(
    data = region_breaks %>% filter(x_end < max(sero_2025_ci$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  # 지역 라벨
  geom_text(
    data = region_breaks,
    aes(x = x_mid, y = 1.02, label = region, color = region),
    size = 3, fontface = "bold", vjust = 0
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_y_continuous(
    limits = c(0, 1.08),
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25)
  ) +
  scale_x_continuous(breaks = NULL) +
  labs(
    title    = "Population seroprevalence — 2025",
    subtitle = "Dot: mean | Range: 90% CI from FOI uncertainty | Sorted by region then seroprevalence",
    x        = paste0("Municipality (n = ", nrow(sero_2025_ci), ")"),
    y        = "Seroprevalence"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

print(p_sero_strip)
ggsave("figures/c4_case/sero_strip_2025.png", p_sero_strip,
       width = 12, height = 4, dpi = 500)
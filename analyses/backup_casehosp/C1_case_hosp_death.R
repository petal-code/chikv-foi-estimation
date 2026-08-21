library(microdatasus)
library(dplyr)
library(ggplot2)

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

# --- Step 1: 필요 컬럼 선택 및 confirmed case 필터 ---
df_outcomes <- df_raw |>
  select(
    DT_NOTIFIC,
    ID_MUNICIP,
    SG_UF_NOT,
    NU_IDADE_N,
    CS_SEXO,
    CLASSI_FIN,
    CRITERIO,
    EVOLUCAO,    # 1=cura, 2=óbito, 3=óbito por outra causa, 9=ignorado
    HOSPITALIZ   # 1=Sim, 2=Não, 9=Ignorado
  ) |>
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) |>
  mutate(
    year       = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    death      = EVOLUCAO == "2",               # 치쿤구냐 직접 사망
    hosp       = HOSPITALIZ == "1",             # 입원
    mun_code   = as.integer(substr(ID_MUNICIP, 1, 6))
  )

# --- Step 2: Municipality별 집계 ---
df_mun_outcomes <- df_outcomes |>
  group_by(mun_code, SG_UF_NOT) |>
  summarise(
    n_cases  = n(),
    n_deaths = sum(death, na.rm = TRUE),
    n_hosp   = sum(hosp,  na.rm = TRUE),
    .groups  = "drop"
  ) |>
  mutate(
    cfr       = n_deaths / n_cases * 100,   # case fatality rate (%)
    hosp_rate = n_hosp   / n_cases * 100    # hospitalisation rate (%)
  ) |>
  filter(n_cases >= 50)   # 소규모 municipality 노이즈 제거 (임계값 조정 가능)

# --- Step 3: 분포 확인 ---
summary(df_mun_outcomes[, c("n_cases", "cfr", "hosp_rate")])

# --- Step 4: 시각화 ---
# CFR 분포
p_cfr <- ggplot(df_mun_outcomes, aes(x = cfr)) +
  geom_histogram(bins = 50, fill = "#D6604D", color = "white") +
  labs(
    title = "Distribution of case fatality rate by municipality",
    x     = "CFR (%)",
    y     = "Number of municipalities"
  ) +
  theme_minimal()

# Hospitalisation rate 분포
p_hosp <- ggplot(df_mun_outcomes, aes(x = hosp_rate)) +
  geom_histogram(bins = 50, fill = "#2166AC", color = "white") +
  labs(
    title = "Distribution of hospitalisation rate by municipality",
    x     = "Hospitalisation rate (%)",
    y     = "Number of municipalities"
  ) +
  theme_minimal()

print(p_cfr)
print(p_hosp)
####################
# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV - Cumulative Hospitalisation & Fatality Rate Maps
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(sf)
library(geobr)
library(viridis)

# ══════════════════════════════════════════════════════════════════
# 1. Load data
# ══════════════════════════════════════════════════════════════════

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

# ══════════════════════════════════════════════════════════════════
# 2. Filter confirmed cases & extract outcome variables
# ══════════════════════════════════════════════════════════════════

df_outcomes <- df_raw %>%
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
  filter(year >= 2014)

# ══════════════════════════════════════════════════════════════════
# 3. Cumulative aggregation per municipality (2014–2025)
# ══════════════════════════════════════════════════════════════════

cum_outcomes <- df_outcomes %>%
  group_by(co_municipio) %>%
  summarise(
    n_cases  = n(),
    n_deaths = sum(death, na.rm = TRUE),
    n_hosp   = sum(hosp,  na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    cfr       = if_else(n_cases >= 30, n_deaths / n_cases * 100, NA_real_),
    hosp_rate = if_else(n_cases >= 30, n_hosp   / n_cases * 100, NA_real_)
  )

# ══════════════════════════════════════════════════════════════════
# 4. Join to geometry
# ══════════════════════════════════════════════════════════════════

map_cum_outcomes <- muni_geo %>%
  left_join(cum_outcomes, by = "co_municipio")

# ══════════════════════════════════════════════════════════════════
# 5. Shared theme
# ══════════════════════════════════════════════════════════════════

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position   = "right",
    legend.key.width  = unit(0.4, "cm"),
    legend.key.height = unit(1.5, "cm"),
    plot.title        = element_text(face = "bold", size = 13),
    plot.subtitle     = element_text(size = 9, color = "grey40")
  )

# ══════════════════════════════════════════════════════════════════
# 6. Map A: Cumulative hospitalisation rate
# ══════════════════════════════════════════════════════════════════

p_hosp <- ggplot(map_cum_outcomes) +
  geom_sf(aes(fill = hosp_rate), color = NA) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Hosp. rate\n(%)",
    na.value = "grey85",
    limits   = c(0, 100),
    breaks   = c(0, 10, 25, 50, 75, 100),
    labels   = scales::number_format(accuracy = 1, suffix = "%")
  ) +
  theme_map +
  labs(
    title    = "Cumulative hospitalisation rate among confirmed CHIKV cases (2014–2025)",
    subtitle = "Municipalities with < 30 confirmed cases shown in grey"
  )

print(p_hosp)

# ══════════════════════════════════════════════════════════════════
# 7. Map B: Cumulative case fatality rate
# ══════════════════════════════════════════════════════════════════

cfr_max <- quantile(cum_outcomes$cfr, 0.995, na.rm = TRUE)

p_cfr <- ggplot(map_cum_outcomes) +
  geom_sf(aes(fill = cfr), color = NA) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "CFR (%)",
    na.value = "grey85",
    limits   = c(0, cfr_max),
    oob      = scales::squish,
    breaks   = scales::pretty_breaks(n = 5),
    labels   = scales::number_format(accuracy = 0.1, suffix = "%")
  ) +
  theme_map +
  labs(
    title    = "Cumulative case fatality rate among confirmed CHIKV cases (2014–2025)",
    subtitle = "Municipalities with < 30 confirmed cases shown in grey"
  )

print(p_cfr)





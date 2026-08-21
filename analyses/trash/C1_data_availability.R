
library(tidyverse)
library(sf)
library(geobr)

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

# ── 1. Geometry ────────────────────────────────────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

# ── 2. Municipalities with any confirmed case ──────────────────────
muni_cases <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2")) %>%
  mutate(co_municipio = as.integer(ID_MUNICIP)) %>%
  filter(as.integer(format(as.Date(DT_NOTIFIC), "%Y")) >= 2015) %>%
  distinct(co_municipio) %>%
  mutate(has_cases = TRUE)

# ── 3. Municipalities with any hospitalisation record ─────────────
muni_hosp <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2"),
         HOSPITALIZ == 1) %>%
  mutate(co_municipio = as.integer(ID_MUNICIP)) %>%
  filter(as.integer(format(as.Date(DT_NOTIFIC), "%Y")) >= 2015) %>%
  distinct(co_municipio) %>%
  mutate(has_hosp = TRUE)

# ── 4. Sero sites: cohort_muni_info (Sero-A, 7개) +
#                  unified_muni_info 전체 (Sero-B 포함, 24개) ──────
sero_sites <- unified_muni_info %>%
  mutate(has_sero = TRUE) %>%
  select(co_municipio, has_sero)

# ── 5. Join & classify ─────────────────────────────────────────────
map_df <- muni_geo %>%
  left_join(muni_cases, by = "co_municipio") %>%
  left_join(muni_hosp,  by = "co_municipio") %>%
  left_join(sero_sites,  by = "co_municipio") %>%
  replace_na(list(has_cases = FALSE, has_hosp = FALSE, has_sero = FALSE)) %>%
  mutate(
    coverage = case_when(
      has_sero  ~ "+ Sero data",
      has_hosp  ~ "+ Hosp data",
      has_cases ~ "Case data only",
      TRUE      ~ "No data"
    ),
    coverage = factor(coverage,
                      levels = c("No data", "Case data only",
                                 "+ Hosp data", "+ Sero data"))
  )

# ── 6. Plot ────────────────────────────────────────────────────────
coverage_colors <- c(
  "No data"        = "black",
  "Case data only" = "grey60",
  "+ Hosp data"      = "#2CA02C",
  "+ Sero data"      = "#D62728"
)

p_coverage <- ggplot(map_df) +
  geom_sf(aes(fill = coverage), color = NA, linewidth = 0) +
  scale_fill_manual(
    values = coverage_colors,
    name   = "Data availability",
    guide  = guide_legend(override.aes = list(color = NA))
  ) +
  coord_sf(expand = FALSE) +
  theme_void(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0.5),
    legend.position = "right",
    legend.title    = element_text(size = 9, face = "bold"),
    legend.text     = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA)
  )

print(p_coverage)
ggsave("figures/data_availble_map.png",      p_coverage,      width = 6, height = 5, dpi = 500)

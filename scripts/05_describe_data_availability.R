library(tidyverse)
library(sf)
library(viridis)

source("R/constants.R")
source("R/plotting.R")
source("R/data_gal.R")

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

state_geo <- state_outline(muni_geo)

cohort_muni_info <- tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030),
  Municipality = c("Belo Horizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "Rio de Janeiro", "São Paulo")
)

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus", "Macapá",
    "Fortaleza", "Juazeiro do Norte", "Quixadá",
    "Águas Belas", "Cabrobo", "Paulista",
    "Recife", "Feira de Santana", "Juazeiro",
    "Riacháo do Jacuípe", "Salvador", "Belo Horizonte",
    "Diamantina", "Rio de Janeiro", "Ribeirão Preto",
    "São Carlos", "São José do Rio Preto", "São Paulo",
    "São Sebastião", "Curitiba", "Brasília"
  )
)

# ── 1. Municipalities with any confirmed case ──────────────────────
# Cases come from the laboratory-confirmed source the model is fitted to;
# hospitalisations and deaths below stay on SINAN, which alone records them.
muni_cases <- load_df_gal() %>%
  distinct(co_municipio) %>%
  mutate(has_cases = TRUE)

# ── 2. Municipalities with any hospitalisation record ──────────────
muni_hosp <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2"),
         HOSPITALIZ == 1) %>%
  mutate(co_municipio = as.integer(ID_MUNICIP)) %>%
  filter(as.integer(format(as.Date(DT_NOTIFIC), "%Y")) >= 2015) %>%
  distinct(co_municipio) %>%
  mutate(has_hosp = TRUE)

# ── 3. Municipalities with any death record ─────────────────────────
muni_death <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2"),
         EVOLUCAO == 2) %>%
  mutate(co_municipio = as.integer(ID_MUNICIP)) %>%
  filter(as.integer(format(as.Date(DT_NOTIFIC), "%Y")) >= 2015) %>%
  distinct(co_municipio) %>%
  mutate(has_death = TRUE)

# ── 4. Sero sites: cohort_muni_info (Sero-A, 7개) +
#                  unified_muni_info 전체 (Sero-B 포함, 24개) ──────
sero_sites <- unified_muni_info %>%
  mutate(has_sero = TRUE) %>%
  select(co_municipio, has_sero)

# ── 5. Join & classify (fill = case/hosp coverage only) ─────────────
map_df <- muni_geo %>%
  left_join(muni_cases, by = "co_municipio") %>%
  left_join(muni_hosp,  by = "co_municipio") %>%
  left_join(muni_death, by = "co_municipio") %>%
  left_join(sero_sites, by = "co_municipio") %>%
  replace_na(list(has_cases = FALSE, has_hosp = FALSE,
                  has_death = FALSE, has_sero = FALSE)) %>%
  mutate(
    coverage = case_when(
      has_hosp  ~ "+ Hosp data",
      has_cases ~ "Case data only",
      TRUE      ~ "No data"
    ),
    coverage = factor(coverage,
                      levels = c("No data", "Case data only", "+ Hosp data"))
  )

# ── 6. Death points: sample scattered dots within each death municipality
death_geo <- map_df %>% filter(has_death)

set.seed(42)
death_points <- st_sample(death_geo, size = rep(6, nrow(death_geo)),
                          type = "random", exact = TRUE) %>%
  st_sf()

# ── 7. Sero outline: magenta border on top ───────────────────────────
sero_geo <- map_df %>% filter(has_sero)

# ── 8. Plot ────────────────────────────────────────────────────────
coverage_colors <- c(
  "No data"        = "black",
  "Case data only" = "orange",
  "+ Hosp data"    = "red"
)

p_coverage <- ggplot() +
  geom_sf(data = map_df, aes(fill = coverage, colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  geom_sf(data = sero_geo, fill = NA, color = "magenta", linewidth = 0.5) +
  geom_sf(data = death_points, size = 0.15, shape = 16,
          color = "cyan", alpha = 0.6) +
  scale_fill_manual(
    values = coverage_colors,
    name   = "Data availability",
    guide  = guide_legend(override.aes = list(color = NA))
  ) +
  coord_sf(expand = FALSE) +
  theme_void(base_size = fig_base_size) +
  theme(
    legend.position = "right",
    legend.title    = element_text(face = "bold"),
    legend.text     = element_text(),
    plot.background = element_rect(fill = "white", color = NA)
  )

dir.create("figures", showWarnings = FALSE)
ggsave("figures/data_availble_map.png", p_coverage, width = 6, height = 5, dpi = 500)
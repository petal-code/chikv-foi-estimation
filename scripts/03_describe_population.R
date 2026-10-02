# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV - Population map visualization (standalone)
# Maps: (1) Total population  (2) Mean age
# Reference year: 2021
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(sf)
library(viridis)
library(scales)

source("R/constants.R")
source("R/plotting.R")

# ── 0. Age group setup ─────────────────────────────────────────────
age_label_map <- c(
  "From 0 to 4 years"     = "0–4",
  "From 5 to 9 years"     = "5–9",
  "From 10 to 14 years"   = "10–14",
  "From 15 to 19 years"   = "15–19",
  "From 20 to 24 years"   = "20–24",
  "From 25 to 29 years"   = "25–29",
  "From 30 to 34 years"   = "30–34",
  "From 35 to 39 years"   = "35–39",
  "From 40 to 44 years"   = "40–44",
  "From 45 to 49 years"   = "45–49",
  "From 50 to 54 years"   = "50–54",
  "From 55 to 59 years"   = "55–59",
  "From 60 to 64 years"   = "60–64",
  "From 65 to 69 years"   = "65–69",
  "From 70 to 74 years"   = "70–74",
  "From 75 to 79 years"   = "75–79",
  "From 80 years or more" = "80+"
)

age_midpoint <- c(
  "0–4"   = 2.5,  "5–9"   = 7.5,  "10–14" = 12.5, "15–19" = 17.5,
  "20–24" = 22.5, "25–29" = 27.5, "30–34" = 32.5, "35–39" = 37.5,
  "40–44" = 42.5, "45–49" = 47.5, "50–54" = 52.5, "55–59" = 57.5,
  "60–64" = 62.5, "65–69" = 67.5, "70–74" = 72.5, "75–79" = 77.5,
  "80+"   = 82.5
)

# ── 1. Load geometry ───────────────────────────────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

state_geo <- state_outline(muni_geo)

# ── 2. Load & wrangle population data ─────────────────────────────
pop <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
  filter(age_group != "Total", year == 2021) %>%
  mutate(
    age_grp      = age_label_map[age_group],
    co_municipio = as.integer(code_muni),
    midpoint     = age_midpoint[age_grp]
  ) %>%
  filter(!is.na(age_grp))

# ── 3. Municipality-level summary ─────────────────────────────────
pop_muni <- pop %>%
  group_by(co_municipio) %>%
  summarise(
    total_pop = sum(pop, na.rm = TRUE),
    mean_age  = weighted.mean(midpoint, w = pop, na.rm = TRUE),
    .groups   = "drop"
  )

# ── 4. Join to geometry ────────────────────────────────────────────
map_pop <- muni_geo %>%
  left_join(pop_muni, by = "co_municipio")

# ── 5. Sero study sites (7 state capitals) ────────────────────────
sero_info <- tibble(
  co_municipio = c(130260, 230440, 261160, 310620, 330455, 355030, 410690),
  muni_name    = c("Manaus", "Fortaleza", "Recife",
                   "Belo Horizonte", "Rio de Janeiro", "São Paulo", "Curitiba")
)

sero_geo <- muni_geo %>%
  filter(co_municipio %in% sero_info$co_municipio)

sero_centroids <- sero_geo %>%
  st_centroid() %>%
  mutate(
    lon = st_coordinates(.)[, 1],
    lat = st_coordinates(.)[, 2]
  ) %>%
  st_drop_geometry() %>%
  left_join(sero_info, by = "co_municipio") %>%
  left_join(pop_muni %>% select(co_municipio, mean_age), by = "co_municipio") %>%
  mutate(
    label_text = muni_name,
    label_lon = case_when(
      muni_name == "Manaus"          ~ lon + 4,
      muni_name == "Fortaleza"       ~ lon + 5,
      muni_name == "Recife"          ~ lon + 3,
      muni_name == "Belo Horizonte"  ~ lon + 9,
      muni_name == "Rio de Janeiro"  ~ lon + 5,
      muni_name == "São Paulo"       ~ lon + 5,
      muni_name == "Curitiba"        ~ lon + 5
    ),
    label_lat = case_when(
      muni_name == "Manaus"          ~ lat + 1,
      muni_name == "Fortaleza"       ~ lat + 3,
      muni_name == "Recife"          ~ lat + 2,
      muni_name == "Belo Horizonte"  ~ lat + 2,
      muni_name == "Rio de Janeiro"  ~ lat - 2,
      muni_name == "São Paulo"       ~ lat - 4,
      muni_name == "Curitiba"        ~ lat - 4
    )
  )

sero_color <- "#1A6BB5"

sero_layers <- list(
  geom_point(
    data   = sero_centroids,
    aes(x = lon, y = lat),
    shape  = 21,
    size   = 3.0,
    color  = sero_color,
    fill   = NA,
    stroke = 1.1
  ),
  geom_segment(
    data = sero_centroids,
    aes(x    = label_lon - 0.8, y    = label_lat,
        xend = lon,             yend = lat),
    color     = sero_color,
    linewidth = 0.4
  ),
  geom_label(
    data       = sero_centroids,
    aes(x = label_lon, y = label_lat, label = label_text),
    fill       = "white",
    color      = "black",
    size       = 2.2,
    label.size = 0.15,
    label.r    = unit(0.08, "cm"),
    fontface   = "bold"
  )
)

# ── 6. Shared theme ────────────────────────────────────────────────
theme_map <- theme_void(base_size = fig_base_size) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm")
  )

# ══════════════════════════════════════════════════════════════════
# Map 1: Total population (log scale)
# ══════════════════════════════════════════════════════════════════

p_pop_total <- ggplot(map_pop) +
  geom_sf(aes(fill = total_pop, colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Population",
    trans    = "log10",
    na.value = "grey85",
    breaks   = c(1000, 10000, 100000, 10^6, 10^7),
    limits   = c(1000, 10^7),
    labels   = scales::label_number(scale_cut = cut_short_scale())
  ) +
  theme_map

# ══════════════════════════════════════════════════════════════════
# Map 2: Mean age — with sero sites
# ══════════════════════════════════════════════════════════════════

p_mean_age <- ggplot(map_pop) +
  geom_sf(aes(fill = mean_age, colour = after_scale(fill)), linewidth = 0.05) +
  geom_state_border(state_geo) +
  sero_layers +
  coord_sf(xlim = c(-75, -32)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Mean age\n(years)",
    na.value = "grey85",
    limits   = c(20, 45),
    oob      = scales::squish
  ) +
  theme_map

# ══════════════════════════════════════════════════════════════════
# Plot: Age distribution by geographic region
# National = black bars, Region = colored lines (proportion)
# ══════════════════════════════════════════════════════════════════

age_order <- c("0–4","5–9","10–14","15–19","20–24",
               "25–29","30–34","35–39","40–44",
               "45–49","50–54","55–59","60–64",
               "65–69","70–74","75–79","80+")

region_colors <- c(
  "Norte"        = "#2166AC",
  "Nordeste"     = "#E31A1C",
  "Centro Oeste" = "#33A02C",
  "Sudeste"      = "#FF7F00",
  "Sul"          = "#8B4513"
)

region_labels <- c(
  "Norte"        = "North",
  "Nordeste"     = "Northeast",
  "Centro Oeste" = "Central-West",
  "Sudeste"      = "Southeast",
  "Sul"          = "South"
)

region_order <- c("Norte", "Nordeste", "Centro Oeste", "Sudeste", "Sul")

# ── Region lookup from geometry ───────────────────────────────────
region_lookup <- muni_geo %>%
  st_drop_geometry() %>%
  distinct(co_municipio, name_region)

# ── Join region to pop ────────────────────────────────────────────
pop_with_region <- pop %>%
  left_join(region_lookup, by = "co_municipio") %>%
  filter(!is.na(name_region))

# ── National proportion ───────────────────────────────────────────
nat_prop <- pop_with_region %>%
  group_by(age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    age_grp = factor(age_grp, levels = age_order),
    prop    = pop / sum(pop)
  )

# ── Regional proportion ───────────────────────────────────────────
reg_prop <- pop_with_region %>%
  group_by(name_region, age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
  group_by(name_region) %>%
  mutate(
    age_grp = factor(age_grp, levels = age_order),
    prop    = pop / sum(pop)
  ) %>%
  ungroup() %>%
  mutate(name_region = factor(name_region, levels = region_order))

p_age_region <- ggplot() +
  geom_col(
    data  = nat_prop,
    aes(x = age_grp, y = prop),
    fill  = "black",
    width = 0.6,
    alpha = 0.15
  ) +
  geom_line(
    data      = reg_prop,
    aes(x = age_grp, y = prop, color = name_region, group = name_region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = reg_prop,
    aes(x = age_grp, y = prop, color = name_region, group = name_region),
    size  = 2.0
  ) +
  scale_color_manual(
    values = region_colors,
    labels = region_labels,
    breaks = region_order,
    name   = "Region"
  ) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 0.1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Proportion of population"
  ) +
  theme_bw(base_size = fig_base_size) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.position  = "right",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

dir.create("figures", showWarnings = FALSE)

ggsave("figures/pop_map_total.png",     p_pop_total,   width = 6, height = 4, dpi = 500)
ggsave("figures/pop_map_mean_age.png",  p_mean_age,    width = 6, height = 4, dpi = 500)
ggsave("figures/pop_age_region.png",    p_age_region,  width = 7, height = 4, dpi = 500)
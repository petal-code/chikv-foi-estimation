# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV - Case data visualization (standalone)
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(sf)
library(geobr)
library(viridis)
library(scales)

# ── 0. Setup ───────────────────────────────────────────────────────
region_map_df <- data.frame(
  SG_UF_NOT = c("11","12","13","14","15","16","17",
                "21","22","23","24","25","26","27","28","29",
                "50","51","52","53",
                "31","32","33","35",
                "41","42","43"),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MS","MT","GO","DF",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS"),
  region = c(rep("North", 7),
             rep("Northeast", 9),
             rep("Central-West", 4),
             rep("Southeast", 4),
             rep("South", 3))
)

region_colors <- c(
  "North"        = "#2166AC",   # 파랑
  "Northeast"    = "#E31A1C",   #
  "Central-West" = "#33A02C",   # 
  "Southeast"    = "#FF7F00",   # 
  "South"        = "#8B4513"    # 
)

region_order <- c("North", "Northeast", "Central-West", "Southeast", "South")

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, 80, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75–79","80+")

parse_age_years <- function(x) {
  x     <- as.integer(x)
  unit  <- x %/% 1000L
  value <- x  %% 1000L
  case_when(
    unit == 4L ~ value,
    unit == 3L ~ 0L,
    unit == 2L ~ 0L,
    unit == 1L ~ 0L,
    TRUE       ~ NA_integer_
  )
}

# ── 1. Load data ───────────────────────────────────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

# Municipality-level total population (2021)
pop_2021 <- pop_raw %>%
  filter(year == 2021, age_group != "Total") %>%
  mutate(co_municipio = as.integer(code_muni)) %>%
  group_by(co_municipio) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# Region × age group population (2021)
pop_2021_age_region <- pop_raw %>%
  filter(year == 2021, age_group != "Total") %>%
  mutate(
    co_municipio = as.integer(code_muni),
    uf_code      = as.character(co_municipio %/% 10000L),
    age_yrs = case_when(
      age_group == "From 0 to 4 years"     ~ 0L,
      age_group == "From 5 to 9 years"     ~ 5L,
      age_group == "From 10 to 14 years"   ~ 10L,
      age_group == "From 15 to 19 years"   ~ 15L,
      age_group == "From 20 to 24 years"   ~ 20L,
      age_group == "From 25 to 29 years"   ~ 25L,
      age_group == "From 30 to 34 years"   ~ 30L,
      age_group == "From 35 to 39 years"   ~ 35L,
      age_group == "From 40 to 44 years"   ~ 40L,
      age_group == "From 45 to 49 years"   ~ 45L,
      age_group == "From 50 to 54 years"   ~ 50L,
      age_group == "From 55 to 59 years"   ~ 55L,
      age_group == "From 60 to 64 years"   ~ 60L,
      age_group == "From 65 to 69 years"   ~ 65L,
      age_group == "From 70 to 74 years"   ~ 70L,
      age_group == "From 75 to 79 years"   ~ 75L,
      age_group == "From 80 years or more" ~ 80L,   # 75L → 80L
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(age_yrs)) %>%
  mutate(
    age_grp = cut(age_yrs,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  left_join(
    region_map_df %>% select(SG_UF_NOT, region) %>%
      rename(uf_code = SG_UF_NOT),
    by = "uf_code"
  ) %>%
  filter(!is.na(region)) %>%
  group_by(region, age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# Region-level total population (2021)
pop_2021_region <- pop_raw %>%
  filter(year == 2021, age_group != "Total") %>%
  mutate(
    co_municipio = as.integer(code_muni),
    uf_code      = as.character(co_municipio %/% 10000L)
  ) %>%
  left_join(
    region_map_df %>% select(SG_UF_NOT, region) %>%
      rename(uf_code = SG_UF_NOT),
    by = "uf_code"
  ) %>%
  filter(!is.na(region)) %>%
  group_by(region) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

pop_2021_age_region <- pop_2021_age_region %>%
  mutate(region = factor(region, levels = region_order))

pop_2021_region <- pop_2021_region %>%
  mutate(region = factor(region, levels = region_order))

# Case data
df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

df <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2")) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    age_yrs      = parse_age_years(NU_IDADE_N),
    age_grp      = cut(age_yrs,
                       breaks         = age_breaks,
                       labels         = age_labels,
                       right          = FALSE,
                       include.lowest = TRUE),
    co_municipio = as.integer(ID_MUNICIP)
  ) %>%
  filter(year >= 2015, year <= 2025, !is.na(age_grp)) %>%
  left_join(region_map_df, by = "SG_UF_NOT")

df <- df %>%
  mutate(region = factor(region, levels = region_order))

# ── 2. Shared themes ───────────────────────────────────────────────
theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

theme_age <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
    strip.text         = element_text(face = "bold", size = 9),
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

# ══════════════════════════════════════════════════════════════════
# Map 1: Total case count per municipality
# ══════════════════════════════════════════════════════════════════

case_count_muni <- df %>%
  group_by(co_municipio) %>%
  summarise(cases = n(), .groups = "drop")

map_cases <- muni_geo %>%
  left_join(case_count_muni, by = "co_municipio") %>%
  mutate(cases = replace_na(cases, 0))

p_map_count <- ggplot(map_cases) +
  geom_sf(aes(fill = cases), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Case count",
    trans    = "log1p",
    na.value = "grey85",
    breaks   = c(0, 10, 100, 1000, 10000, 100000),
    labels   = scales::label_number(scale_cut = cut_short_scale())
  ) +
  labs(
  ) +
  theme_map

print(p_map_count)

# ══════════════════════════════════════════════════════════════════
# Map 2: Cumulative incidence per 100,000 per municipality
# ══════════════════════════════════════════════════════════════════

map_inc <- muni_geo %>%
  left_join(case_count_muni, by = "co_municipio") %>%
  left_join(pop_2021, by = "co_municipio") %>%
  mutate(
    cases     = replace_na(cases, 0),
    incidence = if_else(pop > 0, cases / pop * 1e5, NA_real_)
  )

p_map_inc <- ggplot(map_inc) +
  geom_sf(aes(fill = incidence), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Cases\nper 100k",
    trans    = "log1p",
    na.value = "grey85",
    # breaks   = c(0, 10, 50, 100, 250, 500, 1000, 3000, 10000),
    breaks   = c(0, 10, 50, 100, 250, 500, 1000, 3000, 10000, 100000),
    labels   = scales::comma_format(accuracy = 1)
  ) +
  theme_map

print(p_map_inc)

# ══════════════════════════════════════════════════════════════════
# Plot 3: Case count by age group × geographic region
# ══════════════════════════════════════════════════════════════════

case_age_reg <- df %>%
  filter(!is.na(region)) %>%
  group_by(region, age_grp) %>%
  summarise(cases = n(), .groups = "drop")

p_age_count <- ggplot(case_age_reg,
                      aes(x = age_grp, y = cases,
                          color = region, group = region)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.0) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    labels = scales::label_number(scale_cut = cut_short_scale()),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Case count"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_age_count)

# ══════════════════════════════════════════════════════════════════
# Plot 4: Case per 100,000 by age group × geographic region
# ══════════════════════════════════════════════════════════════════

case_inc_age_reg <- df %>%
  filter(!is.na(region)) %>%
  group_by(region, age_grp) %>%
  summarise(cases = n(), .groups = "drop") %>%
  left_join(pop_2021_age_region, by = c("region", "age_grp")) %>%
  mutate(incidence = cases / pop * 1e5)

p_age_inc <- ggplot(case_inc_age_reg,
                    aes(x = age_grp, y = incidence,
                        color = region, group = region)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.0) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    labels = scales::comma_format(accuracy = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Cases per 100,000"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_age_inc)

# ══════════════════════════════════════════════════════════════════
# Plot 4b: Relative incidence by age group (0–4 = 1)
# ══════════════════════════════════════════════════════════════════

case_rel_age_reg <- case_inc_age_reg %>%
  group_by(region) %>%
  mutate(
    ref     = incidence[age_grp == "0–4"],
    rel_inc = incidence / ref
  ) %>%
  ungroup()

case_rel_age_nat <- df %>%
  group_by(age_grp) %>%
  summarise(cases = n(), .groups = "drop") %>%
  left_join(
    pop_2021_age_region %>%
      group_by(age_grp) %>%
      summarise(pop = sum(pop), .groups = "drop"),
    by = "age_grp"
  ) %>%
  mutate(
    incidence = cases / pop * 1e5,
    ref       = incidence[age_grp == "0–4"],
    rel_inc   = incidence / ref
  )

p_age_rel <- ggplot() +
  geom_col(
    data  = case_rel_age_nat,
    aes(x = age_grp, y = rel_inc),
    fill  = "black",
    alpha = 0.15,
    width = 0.6
  ) +
  geom_hline(yintercept = 1, linetype = "dotted",
             color = "grey40", linewidth = 0.5) +
  geom_line(
    data      = case_rel_age_reg,
    aes(x = age_grp, y = rel_inc, color = region, group = region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = case_rel_age_reg,
    aes(x = age_grp, y = rel_inc, color = region, group = region),
    size  = 2.0
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Relative incidence"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_age_rel)

# ══════════════════════════════════════════════════════════════════
# Plot 5: Annual incidence by geographic region (2014–2025)
# ══════════════════════════════════════════════════════════════════

case_annual_region_count <- df %>%
  filter(!is.na(region)) %>%
  group_by(region, year) %>%
  summarise(cases = n(), .groups = "drop") %>%
  complete(region, year = 2015:2025, fill = list(cases = 0))

p_annual_region <- ggplot(case_annual_region_count,
                          aes(x = year, y = cases,
                              fill = region)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = region_colors, name = "Region") +
  scale_x_continuous(breaks = 2015:2025) +
  scale_y_continuous(
    labels = scales::label_number(scale_cut = cut_short_scale()),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = NULL,
    y = "Case count"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    legend.position    = "right",
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

print(p_annual_region)

# ══════════════════════════════════════════════════════════════════
# Save figures
# ══════════════════════════════════════════════════════════════════

dir.create("figures", showWarnings = FALSE)

ggsave("figures/case_map_count.png",     p_map_count,     width = 6, height = 4, dpi = 500)
ggsave("figures/case_map_inc.png",       p_map_inc,       width = 6, height = 4, dpi = 500)
ggsave("figures/case_age_count.png",     p_age_count,     width = 5, height = 3, dpi = 500)
ggsave("figures/case_age_inc.png",       p_age_inc,       width = 5, height = 3, dpi = 500)
ggsave("figures/case_age_rel.png",       p_age_rel,       width = 5, height = 3, dpi = 500)
ggsave("figures/case_annual_region.png", p_annual_region, width = 5, height = 3, dpi = 500)

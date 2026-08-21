# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV - Hospitalisation visualization (standalone)
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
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
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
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
pop_2021 <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
  filter(year == 2021, age_group != "Total") %>%
  mutate(co_municipio = as.integer(code_muni)) %>%
  group_by(co_municipio) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

pop_2021_age_region <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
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
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
  mutate(region = factor(region, levels = region_order))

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
    hosp         = HOSPITALIZ == "1",
    co_municipio = as.integer(ID_MUNICIP)
  ) %>%
  filter(year >= 2014, year <= 2025, !is.na(age_grp)) %>%
  left_join(region_map_df, by = "SG_UF_NOT") %>%
  mutate(region = factor(region, levels = region_order))

# ── 2. Shared themes ───────────────────────────────────────────────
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
# Plot 1: Bubble plot — municipality-level incidence vs hosp ratio
# ══════════════════════════════════════════════════════════════════

bubble_data <- df %>%
  filter(!is.na(region)) %>%
  group_by(co_municipio, region) %>%
  summarise(
    cases  = n(),
    n_hosp = sum(hosp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(pop_2021, by = "co_municipio") %>%
  filter(cases > 0, pop > 0) %>%
  mutate(
    incidence  = cases / pop * 1e5,
    hosp_ratio = n_hosp / cases
  ) %>%
  filter(hosp_ratio > 0)   # log scale이라 0 제외

p_bubble <- ggplot(
  bubble_data,
  aes(x = incidence, y = hosp_ratio,
      size = incidence, color = region)
) +
  geom_point(alpha = 0.8) +
  scale_x_log10(
    name   = "Cumulative incidence (cases per 100,000)",
    labels = scales::comma_format(accuracy = 1),
    breaks = c(1, 10, 100, 1000, 10000, 100000)
  ) +
  scale_y_log10(
    name   = "Case hospitalization ratio",
    labels = scales::percent_format(accuracy = 0.1),
    breaks = c(0.001, 0.01, 0.1, 1),
    limits = c(0.001, 1)
  ) +
  scale_size_continuous(
    name   = "Cases per 100,000",
    range  = c(0.5, 8),
    breaks = c(100, 1000, 10000, 100000),
    labels = scales::label_number(scale_cut = cut_short_scale())
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", size = 11),
    plot.subtitle    = element_text(size = 11, color = "grey40"),
    legend.position  = "right"
  )+
  guides(
    color = guide_legend(override.aes = list(size = 4, alpha = 0.8)),
    size  = guide_legend()
  )

print(p_bubble)

# ══════════════════════════════════════════════════════════════════
# Plot 2: Age-specific hospitalization ratio by region
# ══════════════════════════════════════════════════════════════════

hosp_age_nat <- df %>%
  group_by(age_grp) %>%
  summarise(
    cases  = n(),
    n_hosp = sum(hosp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(hosp_ratio = n_hosp / cases * 100)

hosp_age_reg <- df %>%
  filter(!is.na(region)) %>%
  group_by(region, age_grp) %>%
  summarise(
    cases  = n(),
    n_hosp = sum(hosp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(hosp_ratio = n_hosp / cases * 100)

p_hosp_age <- ggplot() +
  geom_col(
    data  = hosp_age_nat,
    aes(x = age_grp, y = hosp_ratio),
    fill  = "grey80",
    width = 0.7
  ) +
  geom_line(
    data      = hosp_age_reg,
    aes(x = age_grp, y = hosp_ratio, color = region, group = region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = hosp_age_reg,
    aes(x = age_grp, y = hosp_ratio, color = region, group = region),
    size  = 2.0
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 0.1, scale = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Case hospitalization ratio (%)"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_hosp_age)

# ══════════════════════════════════════════════════════════════════
# Plot 3: Relative hospitalization risk by age group (0–4 = 1)
# ══════════════════════════════════════════════════════════════════

hosp_rel_nat <- hosp_age_nat %>%
  mutate(
    ref      = hosp_ratio[age_grp == "0–4"],
    rel_risk = hosp_ratio / ref
  )

hosp_rel_reg <- hosp_age_reg %>%
  group_by(region) %>%
  mutate(
    ref      = hosp_ratio[age_grp == "0–4"],
    rel_risk = hosp_ratio / ref
  ) %>%
  ungroup()

p_hosp_rel <- ggplot() +
  geom_col(
    data  = hosp_rel_nat,
    aes(x = age_grp, y = rel_risk),
    fill  = "grey80",
    width = 0.7
  ) +
  geom_hline(yintercept = 1, linetype = "dotted",
             color = "grey40", linewidth = 0.5) +
  geom_line(
    data      = hosp_rel_reg,
    aes(x = age_grp, y = rel_risk, color = region, group = region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = hosp_rel_reg,
    aes(x = age_grp, y = rel_risk, color = region, group = region),
    size  = 2.0
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Relative hospitalization risk"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_hosp_rel)


# ══════════════════════════════════════════════════════════════════
# Save figures
# ══════════════════════════════════════════════════════════════════

dir.create("figures", showWarnings = FALSE)

ggsave("figures/hosp_bubble.png",   p_bubble,   width = 6, height = 4, dpi = 500)
ggsave("figures/hosp_age_reg.png",  p_hosp_age, width = 5, height = 3, dpi = 500)
ggsave("figures/hosp_age_rel.png", p_hosp_rel, width = 5, height = 3, dpi = 500)


# ══════════════════════════════════════════════════════════════════
# Plot 4: Annual hospitalisation ratio by age group (faceted)
# ══════════════════════════════════════════════════════════════════

hosp_annual_age <- df %>%
  group_by(age_grp, year) %>%
  summarise(
    cases  = n(),
    n_hosp = sum(hosp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  complete(age_grp, year = 2014:2025,
           fill = list(cases = 0, n_hosp = 0)) %>%
  mutate(hosp_ratio = if_else(cases > 0, n_hosp / cases * 100, NA_real_))

p_hosp_annual_age <- ggplot(hosp_annual_age,
                            aes(x = year, y = hosp_ratio)) +
  geom_line(linewidth = 0.8, color = "#2166AC") +
  geom_point(size = 1.5, color = "#2166AC") +
  scale_x_continuous(breaks = c(2017, 2021, 2025)) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 0.1, scale = 1),
    limits = c(-0.4, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  facet_wrap(~ age_grp, ncol = 6) +
  labs(
    x        = "Year since 2015",
    y        = "Case hospitalization ratio (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank()
  )


print(p_hosp_annual_age)

ggsave("figures/hosp_annual_age.png", p_hosp_annual_age, width = 12, height = 4, dpi = 500)


p_hosp_annual_age_freey <- ggplot(hosp_annual_age,
                            aes(x = year, y = hosp_ratio)) +
  geom_line(linewidth = 0.8, color = "#2166AC") +
  geom_point(size = 1.5, color = "#2166AC") +
  scale_x_continuous(breaks = c(2017, 2021, 2025)) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 0.1, scale = 1),
    expand = expansion(mult = c(0.05, 0.1))
  ) +
  facet_wrap(~ age_grp, ncol = 6, scales = "free_y") +
  labs(
    x = "Year since 2015",
    y = "Case hospitalization ratio (%)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank()
  )
print(p_hosp_annual_age_freey)
ggsave("figures/hosp_annual_age_freey.png", p_hosp_annual_age_freey, width = 12, height = 4, dpi = 500)
# ══════════════════════════════════════════════════════════════════
# Plot: Dual-axis — hosp ratio vs case count by year
# Age groups: 0–4, 5–9, 75–79, 80+
# ══════════════════════════════════════════════════════════════════
library(patchwork)

make_dual_panel <- function(age, data) {
  d <- data %>% filter(age_grp == age)
  sf <- max(d$hosp_ratio, na.rm = TRUE) / max(d$cases, na.rm = TRUE)
  
  ggplot(d, aes(x = year)) +
    geom_line(aes(y = hosp_ratio),
              color = "#2166AC", linewidth = 0.9) +
    geom_point(aes(y = hosp_ratio),
               color = "#2166AC", size = 1.8) +
    geom_line(aes(y = cases * sf),
              color = "#D6604D", linewidth = 0.9, linetype = "dashed") +
    geom_point(aes(y = cases * sf),
               color = "#D6604D", size = 1.8) +
    scale_y_continuous(
      name     = "Case hosp. ratio (%)",
      labels   = scales::percent_format(accuracy = 0.1, scale = 1),
      limits   = c(0, NA),
      expand   = expansion(mult = c(0, 0.05)),
      sec.axis = sec_axis(
        transform = ~ . / sf,
        name      = "Case count",
        labels    = scales::label_number(scale_cut = cut_short_scale())
      )
    ) +
    scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
    labs(title = age, x = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.y.left  = element_text(color = "#2166AC", size = 9),
      axis.text.y.left   = element_text(color = "#2166AC"),
      axis.title.y.right = element_text(color = "#D6604D", size = 9),
      axis.text.y.right  = element_text(color = "#D6604D"),
      plot.title         = element_text(face = "bold", size = 11, hjust = 0.5)
    )
}

target_ages <- c("0–4", "5–9", "75–79", "80+")

panels <- map(target_ages, ~ make_dual_panel(.x, dual_data))

p_dual <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]])

print(p_dual)

ggsave("figures/hosp_dual_axis.png", p_dual, width = 6, height = 4, dpi = 500)

make_dual_panel_lag <- function(age, data) {
  d <- data %>% filter(age_grp == age)
  
  
  d_lag <- d %>%
    mutate(hosp_ratio_lag = lead(hosp_ratio, n = 1))
  
  sf <- max(d_lag$hosp_ratio_lag, na.rm = TRUE) / max(d_lag$cases, na.rm = TRUE)
  
  ggplot(d_lag, aes(x = year)) +
    geom_line(aes(y = hosp_ratio_lag),
              color = "#2166AC", linewidth = 0.9) +
    geom_point(aes(y = hosp_ratio_lag),
               color = "#2166AC", size = 1.8) +
    geom_line(aes(y = cases * sf),
              color = "#D6604D", linewidth = 0.9, linetype = "dashed") +
    geom_point(aes(y = cases * sf),
               color = "#D6604D", size = 1.8) +
    scale_y_continuous(
      name     = "Case hosp. ratio (%, lead 1yr)",
      labels   = scales::percent_format(accuracy = 0.1, scale = 1),
      limits   = c(0, NA),
      expand   = expansion(mult = c(0, 0.05)),
      sec.axis = sec_axis(
        transform = ~ . / sf,
        name      = "Case count",
        labels    = scales::label_number(scale_cut = cut_short_scale())
      )
    ) +
    scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
    labs(title = age, x = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.y.left  = element_text(color = "#2166AC", size = 9),
      axis.text.y.left   = element_text(color = "#2166AC"),
      axis.title.y.right = element_text(color = "#D6604D", size = 9),
      axis.text.y.right  = element_text(color = "#D6604D"),
      plot.title         = element_text(face = "bold", size = 11, hjust = 0.5)
    )
}

panels_lag <- map(target_ages, ~ make_dual_panel_lag(.x, dual_data))

p_dual_lag <- (panels_lag[[1]] | panels_lag[[2]]) / (panels_lag[[3]] | panels_lag[[4]])

print(p_dual_lag)

ggsave("figures/hosp_dual_axis_lag.png", p_dual_lag, width = 6, height = 4, dpi = 500)


make_dual_panel_lag <- function(age, data) {
  d <- data %>% filter(age_grp == age)
  
  d_lag <- d %>%
    mutate(hosp_ratio_lag = lead(hosp_ratio, n = 1))
  
  sf <- max(d_lag$hosp_ratio_lag, na.rm = TRUE) / max(d_lag$cases, na.rm = TRUE)
  
  y_max <- max(
    max(d_lag$hosp_ratio_lag, na.rm = TRUE),
    max(d_lag$cases * sf,     na.rm = TRUE)
  ) * 1.1
  
  ggplot(d_lag, aes(x = year)) +
    geom_line(aes(y = hosp_ratio_lag),
              color = "#2166AC", linewidth = 0.9) +
    geom_point(aes(y = hosp_ratio_lag),
               color = "#2166AC", size = 1.8) +
    geom_line(aes(y = cases * sf),
              color = "#D6604D", linewidth = 0.9, linetype = "dashed") +
    geom_point(aes(y = cases * sf),
               color = "#D6604D", size = 1.8) +
    scale_y_continuous(
      name     = "Case hosp. ratio (%, lead 1yr)",
      labels   = scales::percent_format(accuracy = 0.1, scale = 1),
      limits   = c(0, y_max),
      expand   = expansion(mult = c(0, 0)),
      sec.axis = sec_axis(
        transform = ~ . / sf,
        name      = "Case count",
        labels    = scales::label_number(scale_cut = cut_short_scale())
      )
    ) +
    scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
    labs(title = age, x = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.y.left  = element_text(color = "#2166AC", size = 9),
      axis.text.y.left   = element_text(color = "#2166AC"),
      axis.title.y.right = element_text(color = "#D6604D", size = 9),
      axis.text.y.right  = element_text(color = "#D6604D"),
      plot.title         = element_text(face = "bold", size = 11, hjust = 0.5)
    )
}

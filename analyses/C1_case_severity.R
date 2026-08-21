library(tidyverse)

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

region_map <- data.frame(
  SG_UF_NOT = c("11","12","13","14","15","16","17",
                "21","22","23","24","25","26","27","28","29",
                "50","51","52","53",
                "31","32","33","35",
                "41","42","43"),
  region = c(rep("North", 7),
             rep("Northeast", 9),
             rep("Central-West", 4),
             rep("Southeast", 4),
             rep("South", 3))
)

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

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75+")

df <- df_raw %>%
  filter(
    CLASSI_FIN == "13",
    CRITERIO %in% c("1", "2")
  ) %>%
  mutate(
    year    = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    age_yrs = parse_age_years(NU_IDADE_N),
    age_grp = cut(age_yrs,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE),
    hosp    = HOSPITALIZ == "1",
    death   = EVOLUCAO   == "2"
  ) %>%
  filter(year >= 2014, !is.na(age_grp)) %>%
  left_join(region_map, by = "SG_UF_NOT")

compute_rate <- function(df, outcome_col, ...) {
  df %>%
    group_by(..., age_grp) %>%
    summarise(
      n_cases = n(),
      n_event = sum(.data[[outcome_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(rate = n_event / n_cases * 100)
}

theme_age <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
    strip.text         = element_text(face = "bold", size = 9),
    plot.title          = element_text(face = "bold", size = 13),
    plot.subtitle       = element_text(size = 9, color = "grey40")
  )

region_colors <- c(
  "North"        = "#1B7837",
  "Northeast"    = "#D6604D",
  "Central-West" = "#F4A582",
  "Southeast"    = "#2166AC",
  "South"        = "#9970AB"
)

plot_absolute <- function(nat_df, reg_df, y_label) {
  ggplot() +
    geom_col(
      data  = nat_df,
      aes(x = age_grp, y = rate),
      fill  = "grey80",
      width = 0.7
    ) +
    geom_line(
      data      = reg_df,
      aes(x     = age_grp, y = rate, color = region, group = region),
      linewidth = 1.0
    ) +
    geom_point(
      data  = reg_df,
      aes(x = age_grp, y = rate, color = region, group = region),
      size  = 2
    ) +
    scale_color_manual(values = region_colors, name = "Region") +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1, scale = 1),
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    labs(x = "Age group", y = y_label) +
    theme_age +
    theme(legend.position = "right")
}

plot_relative <- function(nat_rel_df, reg_rel_df, y_label) {
  ggplot() +
    geom_col(
      data  = nat_rel_df,
      aes(x = age_grp, y = rel_risk),
      fill  = "grey80",
      width = 0.7
    ) +
    geom_hline(yintercept = 1, linetype = "dotted",
               color = "grey40", linewidth = 0.5) +
    geom_line(
      data      = reg_rel_df,
      aes(x     = age_grp, y = rel_risk, color = region, group = region),
      linewidth = 1.0
    ) +
    geom_point(
      data  = reg_rel_df,
      aes(x = age_grp, y = rel_risk, color = region, group = region),
      size  = 2
    ) +
    scale_color_manual(values = region_colors, name = "Region") +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    labs(x = "Age group", y = y_label) +
    theme_age +
    theme(legend.position = "right")
}

nat_hosp <- compute_rate(df, "hosp")
reg_hosp <- compute_rate(df, "hosp", region) %>% filter(!is.na(region))

nat_hosp_rel <- nat_hosp %>%
  mutate(rate_ref = rate[age_grp == "0–4"], rel_risk = rate / rate_ref)
reg_hosp_rel <- reg_hosp %>%
  group_by(region) %>%
  mutate(rate_ref = rate[age_grp == "0–4"], rel_risk = rate / rate_ref) %>%
  ungroup()

nat_death <- compute_rate(df, "death")
reg_death <- compute_rate(df, "death", region) %>% filter(!is.na(region))

nat_death_rel <- nat_death %>%
  mutate(rate_ref = rate[age_grp == "0–4"], rel_risk = rate / rate_ref)
reg_death_rel <- reg_death %>%
  group_by(region) %>%
  mutate(rate_ref = rate[age_grp == "0–4"], rel_risk = rate / rate_ref) %>%
  ungroup()

p_hosp_absolute  <- plot_absolute(nat_hosp, reg_hosp, "Case hospitalisation rate (%)")
p_hosp_relative  <- plot_relative(nat_hosp_rel, reg_hosp_rel, "Relative hospitalisation risk")
p_death_absolute <- plot_absolute(nat_death, reg_death, "Case fatality rate (%)")
p_death_relative <- plot_relative(nat_death_rel, reg_death_rel, "Relative fatality risk")

print(p_hosp_absolute)
print(p_hosp_relative)
print(p_death_absolute)
print(p_death_relative)

dir.create("figures", showWarnings = FALSE)

ggsave("figures/severe_hosp_absolute.png",  p_hosp_absolute,  width = 5, height = 3, dpi = 500)
ggsave("figures/severe_hosp_relative.png",  p_hosp_relative,  width = 5, height = 3, dpi = 500)
ggsave("figures/severe_death_absolute.png", p_death_absolute, width = 5, height = 3, dpi = 500)
ggsave("figures/severe_death_relative.png", p_death_relative, width = 5, height = 3, dpi = 500)
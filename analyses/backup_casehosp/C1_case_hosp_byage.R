# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV - Age-specific Hospitalisation Rate
# Levels: National / Geographic Region
# Age groups: 0–4, 5–9, ..., 75+
# ══════════════════════════════════════════════════════════════════

library(tidyverse)

# ── 0. Load data ───────────────────────────────────────────────────
df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

# ── 1. Geographic region mapping (IBGE UF codes) ──────────────────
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

# ── 2. Age parsing ─────────────────────────────────────────────────
# NU_IDADE_N encoding: 4XXX = years, 3XXX = months, 2XXX = days, 1XXX = hours
parse_age_years <- function(x) {
  x     <- as.integer(x)
  unit  <- x %/% 1000L
  value <- x  %% 1000L
  case_when(
    unit == 4L ~ value,   # years
    unit == 3L ~ 0L,      # months → 0–4 group
    unit == 2L ~ 0L,      # days   → 0–4 group
    unit == 1L ~ 0L,      # hours  → 0–4 group
    TRUE       ~ NA_integer_
  )
}

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75+")

# ── 3. Filter confirmed cases & engineer features ──────────────────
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
    hosp    = HOSPITALIZ == "1"
  ) %>%
  filter(year >= 2014, !is.na(age_grp)) %>%
  left_join(region_map, by = "SG_UF_NOT")

# ── 4. Helper: compute hospitalisation rate by age group ───────────
hosp_rate <- function(df, ...) {
  df %>%
    group_by(..., age_grp) %>%
    summarise(
      n_cases = n(),
      n_hosp  = sum(hosp, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(rate = n_hosp / n_cases * 100)
}

# ── 5. Shared theme ────────────────────────────────────────────────
theme_age <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 8),
    strip.text         = element_text(face = "bold", size = 9),
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

# ══════════════════════════════════════════════════════════════════
# Plot A: National hospitalisation rate
# ══════════════════════════════════════════════════════════════════

nat <- hosp_rate(df)

p_national <- ggplot(nat, aes(x = age_grp, y = rate)) +
  geom_col(fill = "#2166AC", width = 0.7) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1, scale = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Case hospitalisation rate (%)"
  ) +
  theme_age

print(p_national)

# ══════════════════════════════════════════════════════════════════
# Plot B: Absolute hospitalisation rate — national bars + region lines
# ══════════════════════════════════════════════════════════════════

region_colors <- c(
  "North"        = "#1B7837",
  "Northeast"    = "#D6604D",
  "Central-West" = "#F4A582",
  "Southeast"    = "#2166AC",
  "South"        = "#9970AB"
)

reg <- hosp_rate(df, region) %>% filter(!is.na(region))

p_absolute <- ggplot() +
  # National average as grey background bars
  geom_col(
    data  = nat,
    aes(x = age_grp, y = rate),
    fill  = "grey80",
    width = 0.7
  ) +
  # Region-specific lines overlay
  geom_line(
    data      = reg,
    aes(x     = age_grp, y = rate, color = region, group = region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = reg,
    aes(x = age_grp, y = rate, color = region, group = region),
    size  = 2
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1, scale = 1),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Case hospitalisation rate (%)"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_absolute)

# ══════════════════════════════════════════════════════════════════
# Plot C: Relative hospitalisation risk — 0–4 age group as reference (= 1)
# ══════════════════════════════════════════════════════════════════

# Normalise within each region relative to 0–4 age group
reg_rel <- reg %>%
  group_by(region) %>%
  mutate(
    rate_ref = rate[age_grp == "0–4"],
    rel_risk = rate / rate_ref
  ) %>%
  ungroup()

# Normalise national estimates relative to 0–4 age group
nat_rel <- nat %>%
  mutate(
    rate_ref = rate[age_grp == "0–4"],
    rel_risk = rate / rate_ref
  )

p_relative <- ggplot() +
  # National relative risk as grey background bars
  geom_col(
    data  = nat_rel,
    aes(x = age_grp, y = rel_risk),
    fill  = "grey80",
    width = 0.7
  ) +
  # Dotted reference line at 1 (= 0–4 age group baseline)
  geom_hline(yintercept = 1, linetype = "dotted",
             color = "grey40", linewidth = 0.5) +
  # Region-specific relative risk lines overlay
  geom_line(
    data      = reg_rel,
    aes(x     = age_grp, y = rel_risk, color = region, group = region),
    linewidth = 1.0
  ) +
  geom_point(
    data  = reg_rel,
    aes(x = age_grp, y = rel_risk, color = region, group = region),
    size  = 2
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x        = "Age group",
    y        = "Relative hospitalisation risk"
  ) +
  theme_age +
  theme(legend.position = "right")

print(p_relative)
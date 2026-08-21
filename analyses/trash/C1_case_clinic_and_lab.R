# remotes::install_github("rfsaldanha/microdatasus")
library(microdatasus)
library(dplyr)
library(ggplot2)

# df_raw <- fetch_datasus(
#   year_start=  2013,
#   year_end = 2025,
#   uf = "all",
#   information_system = "SINAN-CHIKUNGUNYA"
# )
# saveRDS(df_raw, "data/case/df_raw_SINAN_CHIKV_2013_2025.rds")
# 
# # there are dozens of unnecessary columns. Let us make it slim!
# df_raw_slim <- df_raw %>%
#   select(
#     DT_NOTIFIC,   # notification date
#     DT_SIN_PRI,   # symptom onset date
#     ID_MUNICIP,   # municipality code
#     SG_UF_NOT,    # estado code
#     NU_IDADE_N,   # age (unit-prefix encoded)
#     CS_SEXO,      # sex
#     CLASSI_FIN,   # classification (13 = chikungunya confirmed)
#     CRITERIO      # confirmation type (1 = lab, 2 = clinical)
#   )
# saveRDS(df_raw_slim, "data/case/df_raw_SINAN_CHIKV_2013_2025_slim.rds")

df_raw_slim <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025_slim.rds")

# --- Step 1: Classify cases ---
df_classified <- df_raw |>
  filter(CLASSI_FIN == "1") |>
  mutate(
    case_type = case_when(
      CRITERIO == "1" ~ "laboratory_confirmed",
      CRITERIO == "2" ~ "clinical_confirmed",
      TRUE            ~ NA_character_
    )
  ) |>
  filter(!is.na(case_type))

df_lab      <- df_classified |> filter(case_type == "laboratory_confirmed")
df_clin     <- df_classified |> filter(case_type == "clinical_confirmed")
df_combined <- df_classified  # both groups

# --- Step 2: Parse age from NU_IDADE_N (unit-prefix encoding) ---
parse_age_years <- function(df) {
  df |>
    mutate(
      idade_unit  = as.integer(substr(NU_IDADE_N, 1, 1)),
      idade_value = as.integer(substr(NU_IDADE_N, 2, 4)),
      age_years   = case_when(
        idade_unit == 4 ~ as.numeric(idade_value),          # years
        idade_unit == 3 ~ as.numeric(idade_value) / 12,     # months -> years
        idade_unit == 2 ~ as.numeric(idade_value) / 365,    # days -> years
        TRUE            ~ NA_real_
      )
    )
}

df_lab      <- parse_age_years(df_lab)
df_clin     <- parse_age_years(df_clin)
df_combined <- parse_age_years(df_combined)

# --- Step 3: Assign age groups ---
age_breaks  <- c(0, 5, 10, 20, 30, 40, 50, 60, 70, Inf)
age_labels  <- c("<5", "5-9", "10-19", "20-29", "30-39",
                 "40-49", "50-59", "60-69", "70+")

assign_age_group <- function(df) {
  df |>
    mutate(
      age_group = cut(age_years,
                      breaks = age_breaks,
                      labels = age_labels,
                      right  = FALSE,
                      include.lowest = TRUE)
    )
}

df_lab      <- assign_age_group(df_lab)
df_clin     <- assign_age_group(df_clin)
df_combined <- assign_age_group(df_combined)

# --- Step 4: Summarise age distribution ---
summarise_age <- function(df, label) {
  df |>
    filter(!is.na(age_group)) |>
    count(age_group) |>
    mutate(
      pct       = n / sum(n) * 100,
      case_type = label
    )
}

age_summary <- bind_rows(
  summarise_age(df_lab,      "Laboratory confirmed"),
  summarise_age(df_clin,     "Clinical confirmed"),
  summarise_age(df_combined, "Combined")
)

# --- Step 5: Plot ---
ggplot(age_summary, aes(x = age_group, y = pct, fill = case_type)) +
  geom_col(position = "dodge") +
  facet_wrap(~case_type, ncol = 1) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Age distribution of chikungunya cases by confirmation type",
    x     = "Age group (years)",
    y     = "Proportion (%)",
    fill  = "Confirmation type"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# ══════════════════════════════════════════════════════════════════
# Population data for incidence normalisation
# ══════════════════════════════════════════════════════════════════

pop_all_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")
# Total population per municipality (using 2019 as reference, consistent
# with map visualization code)
pop_muni <- pop_all_raw %>%
  mutate(co_municipio = as.integer(code_muni)) %>%
  filter(age_group != "Total", year == 2019) %>%
  group_by(co_municipio) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# ══════════════════════════════════════════════════════════════════
# Join population & compute cumulative incidence per 100k
# ══════════════════════════════════════════════════════════════════

cum_outcomes_region_inc <- cum_outcomes_region %>%
  left_join(pop_muni, by = "co_municipio") %>%
  mutate(
    cum_incidence = if_else(pop > 0, n_cases / pop * 1e5, NA_real_)
  )

sero_cap_outcomes_inc <- cum_outcomes_region_inc %>%
  inner_join(sero_capitals, by = "co_municipio")

sero_ref_outcomes_inc <- cum_outcomes_region_inc %>%
  inner_join(ref_sero, by = "co_municipio")

# ══════════════════════════════════════════════════════════════════
# Bubble chart: cumulative incidence per 100k vs hosp_rate
# ══════════════════════════════════════════════════════════════════

p_bubble_inc <- ggplot(
  cum_outcomes_region_inc,
  aes(x = cum_incidence, y = hosp_rate, size = n_hosp, color = region)
) +
  geom_point(alpha = 0.3) +
  # Ref sero municipalities — magenta
  geom_point(
    data   = sero_ref_outcomes_inc,
    aes(x = cum_incidence, y = hosp_rate, size = n_hosp),
    shape  = 21, color = "#CC00CC", fill = NA,
    stroke = 1.2, alpha = 0.9
  ) +
  ggrepel::geom_text_repel(
    data          = sero_ref_outcomes_inc,
    aes(x = cum_incidence, y = hosp_rate, label = Municipality),
    color         = "#CC00CC", size = 2.8,
    box.padding   = 0.4, point.padding = 0.3,
    show.legend   = FALSE
  ) +
  # 7 capitals — blue
  geom_point(
    data   = sero_cap_outcomes_inc,
    aes(x = cum_incidence, y = hosp_rate, size = n_hosp),
    shape  = 21, color = "#2166AC", fill = NA,
    stroke = 1.5, alpha = 0.9
  ) +
  ggrepel::geom_text_repel(
    data          = sero_cap_outcomes_inc,
    aes(x = cum_incidence, y = hosp_rate, label = muni_name),
    color         = "#2166AC", size = 3, fontface = "bold",
    box.padding   = 0.5, point.padding = 0.3,
    show.legend   = FALSE
  ) +
  scale_x_log10(
    labels = scales::comma_format(),
    breaks = c(1, 10, 100, 1000, 10000, 100000)
  ) +
  scale_y_log10(
    labels = scales::number_format(accuracy = 0.1, suffix = "%"),
    breaks = c(0.1, 0.5, 1, 5, 10, 25, 50, 100)
  ) +
  scale_size_continuous(
    name   = "No. hospitalised",
    range  = c(0.5, 10),
    breaks = c(10, 100, 500, 2000),
    labels = scales::comma_format()
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  labs(
    # title    = "Cumulative incidence vs hospitalisation rate (bubble = no. hospitalised)",
    # subtitle = "Blue = 7 sero capitals | Magenta = other sero municipalities | Each point = one municipality (2014–2025 cumulative)",
    x        = "Cumulative incidence per 100,000 (log scale)",
    y        = "Hospitalisation rate (%, log scale)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right")

print(p_bubble_inc)

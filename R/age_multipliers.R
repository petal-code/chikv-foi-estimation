# National age-specific relative risk profiles q[a], h[a], d[a], each
# max-normalised to 1. Sourced after R/constants.R.
#
# q[a] is incidence of cases per head of 2015 population, from the case source;
# h[a] and d[a] are the hospitalised and fatal fractions among SINAN
# notifications, which carry the only hospitalisation and outcome fields.

build_age_multipliers <- function(df_cases, df_severe, pop_national_age) {

  case_by_age <- df_cases %>%
    filter(!hosp) %>%
    group_by(age_grp) %>%
    summarise(cases = n(), .groups = "drop") %>%
    left_join(pop_national_age, by = "age_grp") %>%
    mutate(inc = cases / pop)

  q_vec <- case_by_age$inc / max(case_by_age$inc, na.rm = TRUE)
  names(q_vec) <- age_labels

  hosp_by_age <- df_severe %>%
    group_by(age_grp) %>%
    summarise(cases = n(), n_hosp = sum(hosp), .groups = "drop") %>%
    mutate(hosp_ratio = n_hosp / cases)

  h_vec <- hosp_by_age$hosp_ratio / max(hosp_by_age$hosp_ratio, na.rm = TRUE)
  names(h_vec) <- age_labels

  death_by_age <- df_severe %>%
    group_by(age_grp) %>%
    summarise(cases = n(), n_death = sum(death), .groups = "drop") %>%
    mutate(death_ratio = n_death / cases)

  d_vec <- death_by_age$death_ratio / max(death_by_age$death_ratio, na.rm = TRUE)
  names(d_vec) <- age_labels

  list(q = q_vec, h = h_vec, d = d_vec)
}

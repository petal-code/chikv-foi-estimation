# SINAN chikungunya notifications. Sourced after R/constants.R, which supplies
# age_breaks, age_labels and parse_age_years.

sinan_path <- "data/case/df_raw_SINAN_CHIKV_2013_2025.rds"

# Confirmed chikungunya is CLASSI_FIN "13" with CRITERIO 1 or 2, laboratory or
# clinical-epidemiological. Deliberately broader than the case definition used
# in the manuscript's descriptive sections.
build_df_national <- function(df_raw) {
  df_raw %>%
    filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2")) %>%
    mutate(
      year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
      age_yrs      = parse_age_years(NU_IDADE_N),
      age_grp      = cut(age_yrs,
                         breaks         = age_breaks,
                         labels         = age_labels,
                         right          = FALSE,
                         include.lowest = TRUE),
      hosp         = (!is.na(HOSPITALIZ) & HOSPITALIZ == 1),
      death        = (!is.na(EVOLUCAO)   & EVOLUCAO   == 2L),
      co_municipio = as.integer(ID_MUNICIP)
    ) %>%
    filter(year >= 2015, year <= 2025, !is.na(age_grp))
}

load_df_national <- function(path = sinan_path) {
  build_df_national(readRDS(path))
}

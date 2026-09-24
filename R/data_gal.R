# GAL laboratory-confirmed chikungunya tests. Sourced after R/constants.R,
# which supplies age_breaks and age_labels.
#
# Supplies the case channel only; hospitalisations and deaths come from SINAN
# via R/data_sinan.R, which this file does not replace.

gal_path <- "data/bd_CHIKV_cases_2014-2025 assigned week.RData"

# One row is a positive test result, so a patient with several samples appears
# more than once; co_requisicao is the request and is taken as the case unit.
# ELISA IgG marks past rather than recent infection and is dropped from the
# incidence series.
build_df_gal <- function(df_raw) {
  df_raw %>%
    filter(
      aux_virus == "Chikungunya",
      !grepl("IgG", ds_metodo_agrupado_tecnica, ignore.case = TRUE)
    ) %>%
    distinct(co_requisicao, .keep_all = TRUE) %>%
    mutate(
      year         = as.integer(ano_coleta),
      age_yrs      = as.numeric(age),
      age_grp      = cut(age_yrs,
                         breaks         = age_breaks,
                         labels         = age_labels,
                         right          = FALSE,
                         include.lowest = TRUE),
      hosp         = FALSE,
      death        = FALSE,
      co_municipio = as.integer(co_municipio)
    ) %>%
    filter(year >= 2015, year <= 2025, !is.na(age_grp), !is.na(co_municipio))
}

load_df_gal <- function(path = gal_path) {
  e  <- new.env()
  nm <- load(path, envir = e)
  df <- get(nm[which.max(sapply(nm, function(x) NROW(get(x, envir = e))))],
            envir = e)
  build_df_gal(df)
}

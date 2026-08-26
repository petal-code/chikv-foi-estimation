# DataSUS municipal population. Sourced after R/constants.R, which supplies
# age_breaks and age_labels.
#
# The model uses year 2015 population as the fixed initial susceptible
# population and never updates it — no births, deaths or migration.

pop_path <- "data/pop/pop_all_raw_datasus.rds"

# DataSUS carries one "municipio ignorado" placeholder per state, coded as the
# two-digit state code followed by four zeros (110000, 120000, ... 520000; the
# Federal District has none). No real IBGE code ends in four zeros. They carry
# no population and are not municipalities, but left in they inflate every
# municipality count by 26 and turn 5,570 into 5,596.
#
# The filter is guarded rather than blind: if a placeholder ever carries
# population, dropping it would silently lose people, so that stops the run.
drop_placeholder_munis <- function(df) {
  is_placeholder <- df$co_municipio %% 10000L == 0L
  if (!any(is_placeholder)) return(df)
  carried <- df[is_placeholder, ]
  pop_col <- intersect(c("pop_total", "pop"), names(carried))
  if (length(pop_col) && sum(carried[[pop_col[1]]], na.rm = TRUE) > 0)
    stop("state-level placeholder municipality codes carry population: ",
         paste(carried$co_municipio[carried[[pop_col[1]]] > 0], collapse = ", "))
  df[!is_placeholder, ]
}

# DataSUS age-group labels carry the band in text; this is the lower bound.
datasus_age_years <- function(age_group) {
  case_when(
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
    age_group == "From 80 years or more" ~ 80L,
    TRUE ~ NA_integer_
  )
}

# 2015 population by municipality and age group — the model's N_init.
build_pop_muni_age <- function(pop_raw) {
  pop_raw %>%
    filter(year == 2015, age_group != "Total") %>%
    mutate(
      co_municipio = as.integer(code_muni),
      age_yrs      = datasus_age_years(age_group)
    ) %>%
    filter(!is.na(age_yrs)) %>%
    mutate(
      age_grp = cut(age_yrs,
                    breaks         = age_breaks,
                    labels         = age_labels,
                    right          = FALSE,
                    include.lowest = TRUE)
    ) %>%
    group_by(co_municipio, age_grp) %>%
    summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
    drop_placeholder_munis()
}

# 2015 population by age group, nationally — the denominator for q[a].
build_pop_national_age <- function(pop_raw) {
  pop_raw %>%
    filter(year == 2015, age_group != "Total") %>%
    mutate(co_municipio = as.integer(code_muni)) %>%
    drop_placeholder_munis() %>%
    mutate(age_yrs = datasus_age_years(age_group)) %>%
    filter(!is.na(age_yrs)) %>%
    mutate(
      age_grp = cut(age_yrs,
                    breaks         = age_breaks,
                    labels         = age_labels,
                    right          = FALSE,
                    include.lowest = TRUE)
    ) %>%
    group_by(age_grp) %>%
    summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")
}

# 2015 population total by municipality — the CSV export denominator.
build_pop_muni_total <- function(pop_raw) {
  pop_raw %>%
    filter(year == 2015, age_group != "Total") %>%
    mutate(co_municipio = as.integer(code_muni)) %>%
    group_by(co_municipio) %>%
    summarise(pop_total = sum(pop, na.rm = TRUE), .groups = "drop") %>%
    drop_placeholder_munis()
}

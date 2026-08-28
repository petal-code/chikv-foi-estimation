# Shared constants. Sourced by scripts/ after their library() calls; defines
# objects only, reads nothing and writes nothing.

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, 80, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75–79","80+")
A_age <- length(age_labels)

# Hospitalisation counts enter the likelihood from 2017, deaths from 2015.
hosp_valid  <- as.integer(years >= 2017)
death_valid <- as.integer(years >= 2015)

# NU_IDADE_N is unit-prefixed: thousands digit 4 means the remainder is years,
# 1/2/3 mean hours/days/months and collapse to age 0, anything else is NA.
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

# One state table; the lookups below are views on it. SG_UF_NOT is SINAN's
# state field, uf_code is co_municipio %/% 10000L, abbrev_state keys geometry.
uf_table <- tibble::tibble(
  uf_code = c(11, 12, 13, 14, 15, 16, 17,
              21, 22, 23, 24, 25, 26, 27, 28, 29,
              31, 32, 33, 35,
              41, 42, 43,
              50, 51, 52, 53),
  SG_UF_NOT = c("11","12","13","14","15","16","17",
                "21","22","23","24","25","26","27","28","29",
                "31","32","33","35",
                "41","42","43",
                "50","51","52","53"),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF"),
  region = c(rep("North",        7),
             rep("Northeast",    9),
             rep("Southeast",    4),
             rep("South",        3),
             rep("Central-West", 4))
)

uf_map        <- uf_table[, c("uf_code", "abbrev_state")]
region_map    <- uf_table[, c("abbrev_state", "region")]
region_map_df <- as.data.frame(uf_table[, c("SG_UF_NOT", "abbrev_state", "region")])

# Base text size for every figure. Panels that need smaller text need a
# larger canvas instead.
fig_base_size <- 11

region_order <- c("North", "Northeast", "Central-West", "Southeast", "South")

region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)

# geobr returns Portuguese region names; plot labels are always English.
region_pt_en <- c(
  "Norte"        = "North",
  "Nordeste"     = "Northeast",
  "Centro Oeste" = "Central-West",
  "Sudeste"      = "Southeast",
  "Sul"          = "South"
)

outcome_colors <- c(
  case  = "#4575B4",
  hosp  = "#6A3D9A",
  death = "#000000",
  sero  = "#1B9E77",
  foi   = "#D73027"
)

# Blood-donor serosurvey capitals. Order matters: the first seven share one
# file schema, Cuiabá is parsed separately.
cohort_muni_info <- tibble::tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340),
  Municipality = c("Belo Horizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "Rio de Janeiro", "São Paulo", "Cuiabá"),
  region_label = c("BeloHorizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "RiodeJaneiro", "SãoPaulo", "Cuiabá")
)

# Every municipality with measured seroprevalence, blood-donor or published.
unified_muni_info <- tibble::tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010, 510340
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",             "Macapá",
    "Fortaleza",       "Juazeiro do Norte",  "Quixadá",
    "Águas Belas",     "Cabrobo",            "Paulista",
    "Recife",          "Feira de Santana",   "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",        "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",     "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "São Sebastião",   "Curitiba",           "Brasília",       "Cuiabá"
  )
)

# The eight capitals used as the sensitivity-2 anchor set.
cohort8_muni_codes <- cohort_muni_info$co_municipio

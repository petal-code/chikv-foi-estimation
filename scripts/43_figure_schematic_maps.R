# Brazil-shaped map icons for the conceptual figure: one per input or output.
#
#   population   2015 population per municipality, greys
#   cases        laboratory-confirmed cases, case blue; zero is white
#   severe       hospitalisations + deaths, hospitalisation purple to death
#                black; zero is white
#   serology     municipalities with measured seroprevalence, serology green
#   susceptible  remaining susceptible population, the main figure's five bins
#
# Pure colour: no legend, no axes, transparent background, and no municipal
# outlines; the only line is the country's own outline. Each fill is stroked
# in its own colour so that the shared edges do not show through once
# rasterised.

library(tidyverse)
library(sf)
library(viridis)

source("R/constants.R")
source("R/plotting.R")
source("R/data_gal.R")
source("R/data_sinan.R")
source("R/data_population.R")

# State outlines on the four input maps. The susceptible map never has them.
STATE_BORDERS <- FALSE

# Mainland only: the Atlantic islands would leave a band of empty ocean.
BR_XLIM <- c(-74.1, -34.7)
BR_YLIM <- c(-33.9,   5.4)

out_dir <- "figures/schematic"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

# ── Inputs ──────────────────────────────────────────────────────────

pop_muni <- build_pop_muni_total(readRDS("data/pop/pop_all_raw_datasus.rds"))

case_muni <- load_df_gal() %>%
  count(co_municipio, name = "cases")

# the same windows the likelihood uses: hospitalisations from 2017, deaths
# from 2015
severe_muni <- load_df_national() %>%
  group_by(co_municipio) %>%
  summarise(severe = sum(hosp & year >= 2017) + sum(death), .groups = "drop")

anchor_codes <- as.integer(names(readRDS("results/chikv_results.rds")))
stopifnot(!anyNA(anchor_codes), all(cohort8_muni_codes %in% anchor_codes))

susc_muni <- read_csv("results/susceptible_population_municipality.csv",
                      show_col_types = FALSE) %>%
  transmute(co_municipio,
            susc_bin = cut(susceptible_population, breaks = susc_breaks,
                           labels = susc_labels, right = FALSE))

map_df <- muni_geo %>%
  left_join(pop_muni,    by = "co_municipio") %>%
  left_join(case_muni,   by = "co_municipio") %>%
  left_join(severe_muni, by = "co_municipio") %>%
  left_join(susc_muni,   by = "co_municipio") %>%
  mutate(
    cases  = replace_na(cases, 0L),
    severe = replace_na(severe, 0L),
    # zero goes to na.value, which is white, rather than the bottom of a log
    # scale
    cases_fill  = if_else(cases  > 0, cases,  NA_integer_),
    severe_fill = if_else(severe > 0, severe, NA_integer_)
  )

anchor_pts <- muni_geo %>%
  filter(co_municipio %in% anchor_codes) %>%
  mutate(blood_donor = co_municipio %in% cohort8_muni_codes) %>%
  st_point_on_surface()

cat("Municipalities mapped        :", nrow(map_df), "\n")
cat("  with zero cases (white)    :", sum(map_df$cases  == 0), "\n")
cat("  with zero hosp + deaths    :", sum(map_df$severe == 0), "\n")
cat("  without a population value :", sum(is.na(map_df$pop_total)), "\n")
cat("Serology points              :", nrow(anchor_pts),
    "(", sum(anchor_pts$blood_donor), "blood-donor,",
    sum(!anchor_pts$blood_donor), "published )\n")

# ── Shared furniture ────────────────────────────────────────────────

state_geo <- state_outline(muni_geo)

# The whole country as one shape, interior rings dropped so that no seam
# between states survives the union.
country_geo   <- st_sf(geometry = outer_rings(st_union(st_geometry(state_geo))))
country_layer <- geom_sf(data = country_geo, fill = NA, colour = "#374151",
                         linewidth = 0.3, inherit.aes = FALSE)

icon <- function(p, borders = STATE_BORDERS, outline = TRUE) {
  if (borders) p <- p + geom_state_border(state_geo, colour = "white",
                                          linewidth = 0.2)
  if (outline) p <- p + country_layer
  p +
    coord_sf(xlim = BR_XLIM, ylim = BR_YLIM, expand = FALSE) +
    theme_void() +
    theme(
      legend.position  = "none",
      plot.background  = element_rect(fill = "transparent", colour = NA),
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.margin      = margin(0, 0, 0, 0)
    )
}

fill_layer <- function(var) {
  geom_sf(aes(fill = {{ var }}, colour = after_scale(fill)), linewidth = 0.05)
}

save_icon <- function(p, name) {
  ggsave(file.path(out_dir, paste0("map_", name, ".png")), p,
         width = 4, height = 4, dpi = 500, bg = "transparent")
}

# ── 1. Population ───────────────────────────────────────────────────

p_population <- icon(
  ggplot(map_df) +
    fill_layer(pop_total) +
    scale_fill_gradientn(colours = c("#F3F4F6", "#9CA3AF", "#4B5563", "#111827"),
                         trans = "log10", na.value = "white")
)

# ── 2. Cases ────────────────────────────────────────────────────────

p_cases <- icon(
  ggplot(map_df) +
    fill_layer(cases_fill) +
    scale_fill_gradientn(colours = c("#C6D6EC", "#4575B4", "#16325C"),
                         trans = "log10", na.value = "white")
)

# ── 3. Hospitalisations + deaths ────────────────────────────────────

p_severe <- icon(
  ggplot(map_df) +
    fill_layer(severe_fill) +
    scale_fill_gradientn(colours = c("#DCCDEA", "#6A3D9A", "#000000"),
                         trans = "log10", na.value = "white")
)

# ── 4. Serology ─────────────────────────────────────────────────────

# blood-donor capitals filled, published serosurveys as rings; the outline
# goes under the points so that coastal capitals are not crossed by it
p_serology <- icon(
  ggplot() +
    geom_sf(data = muni_geo, fill = "#E5E7EB", colour = "#E5E7EB",
            linewidth = 0.05) +
    country_layer +
    geom_sf(data = filter(anchor_pts, !blood_donor), shape = 21, size = 2.6,
            stroke = 1.1, fill = "white", colour = "#1B9E77") +
    geom_sf(data = filter(anchor_pts, blood_donor), shape = 21, size = 3,
            stroke = 0.6, fill = "#1B9E77", colour = "white"),
  outline = FALSE
)

# ── 5. Susceptible population ───────────────────────────────────────

p_susceptible <- icon(
  ggplot(map_df) +
    fill_layer(susc_bin) +
    scale_fill_manual(values = susc_colors, na.value = "white", drop = FALSE),
  borders = FALSE
)

save_icon(p_population,  "population")
save_icon(p_cases,       "cases")
save_icon(p_severe,      "severe")
save_icon(p_serology,    "serology")
save_icon(p_susceptible, "susceptible")

cat("\nSaved to", out_dir, "\n")

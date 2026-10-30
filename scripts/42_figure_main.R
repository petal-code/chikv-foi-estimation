# Main-text figure: remaining susceptible population and estimated
# seroprevalence, mapped and aggregated to state.
#
#   A  susceptible population by municipality, five bins
#   B  susceptible population by state, with credible intervals
#   C  seroprevalence by municipality, six bins
#   D  seroprevalence by state, with credible intervals
#
# Every panel covers all 5,570 municipalities, the two maps directly and the
# two state panels through the aggregated table.
#
# Each panel is built here rather than through the shared strip helper: this
# is the figure the paper prints, so its drawing lives in one file. Only the
# colour and bin definitions are shared, so that the seroprevalence map agrees
# with the supplementary annual maps.
#
# All text is one size except the panel letters.

library(tidyverse)
library(scales)
library(sf)
library(viridis)
library(patchwork)

source("R/constants.R")   # region_colors, region_order
source("R/plotting.R")    # sero_* and susc_* bins and colours

BASE_SIZE <- 11
TAG_SIZE  <- 16

# Mainland Brazil. The municipal geometry carries the Atlantic islands, which
# push the bounding box roughly six degrees east of Ponta do Seixas and leave a
# band of empty ocean down the right of the map. The eastern edge keeps a
# margin of that ocean, which is where the small coastal states put their
# labels.
BR_XLIM <- c(-74.1, -29.5)
BR_YLIM <- c(-33.9,   5.4)

csv_main  <- read_csv("results/susceptible_population_municipality.csv",
                      show_col_types = FALSE)
state_tbl <- read_csv("results/susceptible_population_state.csv",
                      show_col_types = FALSE)

stopifnot(all(c("q2.5_summed", "q97.5_summed", "population_2015")
              %in% names(state_tbl)))
stopifnot(all(c("susceptible_population", "seroprevalence_final")
              %in% names(csv_main)))

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

state_geo <- state_outline(muni_geo)

bb <- st_bbox(muni_geo)
cat("Geometry bounding box: lon", round(bb["xmin"], 1), "to", round(bb["xmax"], 1),
    "| lat", round(bb["ymin"], 1), "to", round(bb["ymax"], 1), "\n")
cat("Map cropped to lon", BR_XLIM[1], "to", BR_XLIM[2],
    "| lat", BR_YLIM[1], "to", BR_YLIM[2], "\n\n")

map_df <- muni_geo %>%
  left_join(csv_main %>% select(co_municipio, susceptible_population,
                                seroprevalence_final),
            by = "co_municipio") %>%
  mutate(sero_bin = cut(seroprevalence_final, breaks = sero_breaks,
                        labels = sero_labels, include.lowest = TRUE),
         susc_bin = cut(susceptible_population, breaks = susc_breaks,
                        labels = susc_labels, right = FALSE))

# Shared map furniture, so the two maps differ only in what they colour.
map_layers <- function(p, legend_pos = c(0.10, 0.10)) {
  p +
    coord_sf(xlim = BR_XLIM, ylim = BR_YLIM, expand = FALSE) +
    theme_void(base_size = BASE_SIZE) +
    theme(
      legend.position        = "inside",
      legend.position.inside = legend_pos,
      legend.justification   = c(0, 0),
      legend.direction       = "vertical",
      legend.background      = element_blank(),
      legend.key             = element_blank(),
      legend.title           = element_text(size = BASE_SIZE),
      legend.text            = element_text(size = BASE_SIZE),
      plot.margin            = margin(2, 2, 2, 2)
    )
}

# Shared bar furniture for the two state panels.
state_df <- state_tbl %>%
  mutate(region = factor(region, levels = region_order)) %>%
  arrange(region, state) %>%
  mutate(
    x_order  = row_number(),
    sero     = 1 - mean         / population_2015,
    # the susceptible bounds invert: the largest susceptible population is the
    # smallest seroprevalence
    sero_lo  = 1 - q97.5_summed / population_2015,
    sero_hi  = 1 - q2.5_summed  / population_2015
  )

state_annot <- state_df %>%
  group_by(region) %>%
  summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")

state_bars <- function(y, ymin, ymax, y_label, y_scale, y_limits = NULL) {
  p <- ggplot(state_df, aes(x = x_order)) +
    geom_col(aes(y = {{ y }}, fill = region), width = 0.75) +
    geom_errorbar(aes(ymin = {{ ymin }}, ymax = {{ ymax }}),
                  width = 0.35, linewidth = 0.35, color = "grey25") +
    geom_vline(
      data = state_annot %>% filter(x_end < max(state_df$x_order)),
      aes(xintercept = x_end + 0.5),
      color = "grey60", linewidth = 0.4, linetype = "dashed"
    ) +
    geom_text(
      data = state_annot,
      aes(x = x_mid, y = Inf, label = region, color = region),
      size = BASE_SIZE / .pt, fontface = "bold", vjust = 1.5
    ) +
    scale_fill_manual(values = region_colors, guide = "none") +
    scale_color_manual(values = region_colors, guide = "none") +
    scale_x_continuous(breaks = state_df$x_order, labels = state_df$state,
                       expand = expansion(mult = 0, add = 0.7)) +
    y_scale +
    labs(x = "State", y = y_label) +
    theme_bw(base_size = BASE_SIZE) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.title         = element_text(size = BASE_SIZE),
      axis.text          = element_text(size = BASE_SIZE),
      axis.text.x        = element_text(size = BASE_SIZE, angle = 90,
                                        hjust = 1, vjust = 0.5)
    )

  # the view is clipped rather than the data filtered: limits= on the scale
  # would drop out-of-range bars and their error bars before drawing
  if (is.null(y_limits)) p else p + coord_cartesian(ylim = y_limits)
}

# ── A. Susceptible population by municipality ───────────────────────

p_map_susc <- map_layers(
  ggplot(map_df) +
    geom_sf(aes(fill = susc_bin, colour = after_scale(fill)), linewidth = 0.05) +
    geom_state_border(state_geo) +
    state_label_layers(state_geo) +
    scale_fill_manual(values = susc_colors, name = "Susceptible\npopulation",
                      na.value = "grey90", drop = FALSE) +
    guides(fill = guide_legend(ncol = 1, reverse = TRUE,
                               title.position = "top",
                               keywidth  = unit(0.45, "cm"),
                               keyheight = unit(0.45, "cm"))),
  legend_pos = c(0.01, 0.10)
)

# ── B. Susceptible population by state ──────────────────────────────

p_state_susc <- state_bars(
  mean, q2.5_summed, q97.5_summed, "Susceptible population",
  scale_y_continuous(labels = label_number(scale = 1e-6, suffix = "M",
                                           accuracy = 1),
                     expand = expansion(mult = c(0, 0.14)))
)

# ── C. Seroprevalence by municipality ───────────────────────────────

p_map_sero <- map_layers(
  ggplot(map_df) +
    geom_sf(aes(fill = sero_bin, colour = after_scale(fill)), linewidth = 0.05) +
    geom_state_border(state_geo) +
    state_label_layers(state_geo) +
    scale_fill_manual(values = sero_colors, name = "Seroprevalence",
                      na.value = "grey90", drop = FALSE) +
    guides(fill = guide_legend(ncol = 1, reverse = TRUE,
                               title.position = "top",
                               keywidth  = unit(0.45, "cm"),
                               keyheight = unit(0.45, "cm"))),
  legend_pos = c(0.01, 0.10)
)

# ── D. Seroprevalence by state ──────────────────────────────────────

p_state_sero <- state_bars(
  sero, sero_lo, sero_hi, "Population seroprevalence",
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.14))),
  y_limits = c(0, 1)
)

# ── Assemble ────────────────────────────────────────────────────────

# In the assembled figure the two map legends sit lower than in the
# standalone panels, C's more than A's.
legend_a <- theme(legend.position.inside = c(0.01, 0.07))
legend_c <- theme(legend.position.inside = c(0.01, 0.00))

fig_main <-
  (p_map_susc + legend_a + p_state_susc + plot_layout(widths = c(3, 10))) /
  (p_map_sero + legend_c + p_state_sero + plot_layout(widths = c(3, 10))) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = TAG_SIZE))

dir.create("figures/main", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/main/figure_main_susceptible.png", fig_main,
       width = 13, height = 9, dpi = 1000)
# cairo, not the default pdf device, so that ≥ and – embed on Windows
ggsave("figures/main/figure_main_susceptible.pdf", fig_main,
       width = 13, height = 9, device = cairo_pdf)

ggsave("figures/main/panel_a_susceptible_map.png", p_map_susc,
       width = 4, height = 4, dpi = 1000)
ggsave("figures/main/panel_b_state_susceptible.png", p_state_susc,
       width = 9, height = 4, dpi = 1000)
ggsave("figures/main/panel_c_seroprevalence_map.png", p_map_sero,
       width = 4, height = 4, dpi = 1000)
ggsave("figures/main/panel_d_state_seroprevalence.png", p_state_sero,
       width = 9, height = 4, dpi = 1000)

cat("\nMunicipalities mapped in A and C:", nrow(csv_main), "\n")
cat("States in B and D              :", nrow(state_df), "\n\n")

cat("Municipalities per susceptible-population bin:\n")
print(table(cut(csv_main$susceptible_population, breaks = susc_breaks,
                labels = susc_labels, right = FALSE)))
cat("Municipalities per seroprevalence bin:\n")
print(table(cut(csv_main$seroprevalence_final, breaks = sero_breaks,
                labels = sero_labels, include.lowest = TRUE)))
cat("\nState seroprevalence range:",
    paste(percent(range(state_df$sero), accuracy = 0.1), collapse = " to "),
    "\n")

cat("\nSaved to figures/main/\n")

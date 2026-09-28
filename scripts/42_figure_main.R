# Main-text figure: estimated seroprevalence and remaining susceptible
# population at the municipal level.
#
#   A  seroprevalence by municipality, four bins, every municipality
#   B  susceptible population by state, with credible intervals
#   C  seroprevalence by municipality, ordered within region, only those fitted
#
# Every panel is built here rather than through the shared strip helper: this
# is the figure the paper prints, so its drawing lives in one file. Only the
# colour and bin definitions are shared, so that the map agrees with the
# supplementary seroprevalence maps.
#
# All text is one size. Panels A and C cover different sets of municipalities
# and both counts are printed at the end for the caption.

library(tidyverse)
library(scales)
library(sf)
library(viridis)
library(patchwork)

source("R/constants.R")   # region_colors, region_order
source("R/plotting.R")    # sero_breaks, sero_labels, sero_colors

BASE_SIZE <- 11

# Mainland Brazil. The municipal geometry carries the Atlantic islands, which
# push the bounding box roughly six degrees east of Ponta do Seixas and leave a
# band of empty ocean down the right of the map.
BR_XLIM <- c(-74.1, -34.6)
BR_YLIM <- c(-33.9,   5.4)

csv_main   <- read_csv("results/susceptible_population_municipality.csv",
                       show_col_types = FALSE)
state_tbl  <- read_csv("results/susceptible_population_state.csv",
                       show_col_types = FALSE)
thresholds <- read_csv("results/municipality_threshold_probabilities.csv",
                       show_col_types = FALSE)

stopifnot(all(c("q2.5_summed", "q97.5_summed") %in% names(state_tbl)))
stopifnot("fitted" %in% names(thresholds))

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

bb <- st_bbox(muni_geo)
cat("Geometry bounding box: lon", round(bb["xmin"], 1), "to", round(bb["xmax"], 1),
    "| lat", round(bb["ymin"], 1), "to", round(bb["ymax"], 1), "\n")
cat("Map cropped to lon", BR_XLIM[1], "to", BR_XLIM[2],
    "| lat", BR_YLIM[1], "to", BR_YLIM[2], "\n\n")

# ── A. Seroprevalence map, every municipality ───────────────────────

map_df <- muni_geo %>%
  left_join(csv_main %>% select(co_municipio, seroprevalence_final),
            by = "co_municipio") %>%
  mutate(sero_bin = cut(seroprevalence_final, breaks = sero_breaks,
                        labels = sero_labels, include.lowest = TRUE))

p_map <- ggplot(map_df) +
  geom_sf(aes(fill = sero_bin), color = NA) +
  coord_sf(xlim = BR_XLIM, ylim = BR_YLIM, expand = FALSE) +
  scale_fill_manual(values = sero_colors, name = "Seroprevalence",
                    na.value = "grey90", drop = FALSE) +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE,
                             title.position = "top",
                             keywidth  = unit(0.45, "cm"),
                             keyheight = unit(0.45, "cm"))) +
  theme_void(base_size = BASE_SIZE) +
  theme(
    legend.position        = "inside",
    legend.position.inside = c(0.1, 0.1),
    legend.justification   = c(0, 0),
    legend.direction       = "vertical",
    legend.background      = element_blank(),
    legend.key             = element_blank(),
    legend.title           = element_text(size = BASE_SIZE),
    legend.text            = element_text(size = BASE_SIZE),
    plot.margin            = margin(2, 2, 2, 2)
  )

# ── B. Susceptible population by state ──────────────────────────────

state_df <- state_tbl %>%
  mutate(region = factor(region, levels = region_order)) %>%
  arrange(region, state) %>%
  mutate(x_order = row_number())

state_annot <- state_df %>%
  group_by(region) %>%
  summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")

p_state <- ggplot(state_df, aes(x = x_order)) +
  geom_col(aes(y = mean, fill = region), width = 0.75) +
  geom_errorbar(aes(ymin = q2.5_summed, ymax = q97.5_summed),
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
  scale_y_continuous(labels = label_number(scale = 1e-6, suffix = "M",
                                           accuracy = 1),
                     expand = expansion(mult = c(0, 0.14))) +
  labs(x = "State", y = "Susceptible population") +
  theme_bw(base_size = BASE_SIZE) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.title         = element_text(size = BASE_SIZE),
    axis.text          = element_text(size = BASE_SIZE),
    axis.text.x        = element_text(size = BASE_SIZE, angle = 90,
                                      hjust = 1, vjust = 0.5)
  )

# ── C. Municipality strip, fitted municipalities only ───────────────

strip_df <- csv_main %>%
  inner_join(thresholds %>% filter(fitted) %>% select(co_municipio),
             by = "co_municipio") %>%
  filter(!is.na(region)) %>%
  transmute(
    region = factor(region, levels = region_order),
    mid    = seroprevalence_final,
    # 95%, matching the state bars in panel B
    lo     = seroprevalence_final_lo95,
    hi     = seroprevalence_final_hi95
  ) %>%
  arrange(region, mid) %>%
  mutate(x_order = row_number())

strip_annot <- strip_df %>%
  group_by(region) %>%
  summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")

p_strip <- ggplot(strip_df, aes(x = x_order)) +
  # the bin boundaries of panel A, so the two panels can be read together
  geom_hline(yintercept = sero_breaks[2:4], color = "grey55",
             linetype = "dotted", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi, color = region),
                 alpha = 0.3, linewidth = 0.4) +
  geom_point(aes(y = mid, color = region), size = 0.6, alpha = 0.8) +
  geom_vline(
    data = strip_annot %>% filter(x_end < max(strip_df$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = strip_annot,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = BASE_SIZE / .pt, fontface = "bold", vjust = 1.5
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_x_continuous(breaks = NULL, expand = expansion(mult = 0, add = 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0.02, 0.08))) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = paste0("Municipality (n = ", nrow(strip_df), ")"),
       y = "Population seroprevalence") +
  theme_bw(base_size = BASE_SIZE) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.title         = element_text(size = BASE_SIZE),
    axis.text          = element_text(size = BASE_SIZE)
  )

# ── Assemble ────────────────────────────────────────────────────────

fig_main <- (p_map + p_state + plot_layout(widths = c(3, 10))) / p_strip +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = BASE_SIZE))

dir.create("figures/main", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/main/figure_main_susceptible.png", fig_main,
       width = 13, height = 8, dpi = 1000)

ggsave("figures/main/panel_a_seroprevalence_map.png", p_map,
       width = 4, height = 4, dpi = 1000)
ggsave("figures/main/panel_b_state_susceptible.png", p_state,
       width = 9, height = 4, dpi = 1000)
ggsave("figures/main/panel_c_municipality_strip.png", p_strip,
       width = 13, height = 4, dpi = 1000)

cat("\nCounts for the caption — these differ and must not be conflated:\n")
cat("  panel A, all municipalities            :", nrow(csv_main), "\n")
cat("  panel B, states                        :", nrow(state_df), "\n")
cat("  panel C, municipalities fitted         :", nrow(strip_df), "\n")
cat("  of A, with no confirmed case (FOI 0)   :", sum(!thresholds$fitted), "\n")
cat("\nSaved to figures/main/\n")

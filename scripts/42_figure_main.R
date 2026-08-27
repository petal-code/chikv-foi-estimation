# Main-text figure: estimated seroprevalence and remaining susceptible
# population at the municipal level.
#
# Three panels, all from the merged anchor and national fits:
#   A  seroprevalence by municipality, four bins, every municipality
#   B  susceptible population by state, with credible intervals
#   C  seroprevalence by municipality, ordered within region, only those fitted
#
# Panels A and C cover different sets and both counts are printed at the end
# for the caption: A includes municipalities with no confirmed case, which are
# assigned a force of infection of zero; C includes only those fitted.
#
# Panels are combined with patchwork but no guide collection: each panel keeps
# its own scale, and the region identity in B and C is carried by direct labels
# rather than a legend, as in the strip plots elsewhere.

library(tidyverse)
library(scales)
library(sf)
library(viridis)
library(patchwork)

source("R/constants.R")
source("R/plotting.R")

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

# ── A. Seroprevalence map, every municipality ───────────────────────

map_df <- muni_geo %>%
  left_join(csv_main %>% select(co_municipio, seroprevalence_final),
            by = "co_municipio") %>%
  mutate(sero_bin = cut(seroprevalence_final, breaks = sero_breaks,
                        labels = sero_labels, include.lowest = TRUE))

cat("Municipalities on the map:", nrow(map_df),
    "| without an estimate:", sum(is.na(map_df$sero_bin)), "\n")

p_map <- ggplot(map_df) +
  geom_sf(aes(fill = sero_bin), color = NA) +
  scale_fill_manual(values = sero_colors, name = "Seroprevalence",
                    na.value = "grey90", drop = FALSE) +
  # The legend sits inside the map, in the empty south-west of the bounding
  # box: Brazil's western territory reaches that longitude only near the
  # equator, so the lower-left corner of the panel is free. Ordered high to
  # low, reading like a scale bar.
  guides(fill = guide_legend(ncol = 1, reverse = TRUE,
                             title.position = "top",
                             keywidth  = unit(0.45, "cm"),
                             keyheight = unit(0.45, "cm"))) +
  theme_void(base_size = 11) +
  theme(
    legend.position        = "inside",
    legend.position.inside = c(0.02, 0.03),
    legend.justification   = c(0, 0),
    legend.direction       = "vertical",
    legend.background      = element_blank(),
    legend.key             = element_blank(),
    legend.title           = element_text(size = 10),
    legend.text            = element_text(size = 9),
    plot.margin            = margin(2, 2, 2, 2)
  )

# ── B. Susceptible population by state ──────────────────────────────

state_df <- state_tbl %>%
  mutate(region = factor(region, levels = region_order)) %>%
  arrange(region, state) %>%
  mutate(x_order = row_number())

region_annot_state <- state_df %>%
  group_by(region) %>%
  summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")

p_state <- ggplot(state_df, aes(x = x_order)) +
  geom_col(aes(y = mean, fill = region), width = 0.75) +
  geom_errorbar(aes(ymin = q2.5_summed, ymax = q97.5_summed),
                width = 0.35, linewidth = 0.35, color = "grey25") +
  geom_vline(
    data = region_annot_state %>% filter(x_end < max(state_df$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = region_annot_state,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = 3, fontface = "bold", vjust = 1.5
  ) +
  scale_fill_manual(values = region_colors, guide = "none") +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_x_continuous(breaks = state_df$x_order, labels = state_df$state,
                     expand = expansion(add = 0.7)) +
  scale_y_continuous(labels = label_number(scale = 1e-6, suffix = "M",
                                           accuracy = 1),
                     expand = expansion(mult = c(0, 0.14))) +
  labs(x = "State", y = "Susceptible population") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                      size = 7)
  )

# ── C. Municipality strip, fitted municipalities only ───────────────

strip_df <- csv_main %>%
  inner_join(thresholds %>% filter(fitted) %>% select(co_municipio),
             by = "co_municipio") %>%
  filter(!is.na(region)) %>%
  transmute(
    co_municipio,
    region  = factor(region, levels = region_order),
    uf_mean = seroprevalence_final,
    uf_lo   = seroprevalence_final_lo,
    uf_hi   = seroprevalence_final_hi
  ) %>%
  arrange(region, uf_mean) %>%
  mutate(x_order = row_number())

p_strip <- make_uf_strip(
  strip_df,
  y_label     = "Population seroprevalence",
  y_labels_fn = percent_format(accuracy = 1),
  y_limits    = c(0, 1)
) +
  # the bin boundaries of panel A, so the two panels can be read against
  # one another despite encoding seroprevalence differently
  geom_hline(yintercept = sero_breaks[2:3], color = "grey55",
             linetype = "dotted", linewidth = 0.3) +
  geom_hline(yintercept = sero_breaks[4], color = "grey55",
             linetype = "dotted", linewidth = 0.3)

# ── Assemble ────────────────────────────────────────────────────────

fig_main <- (p_map | p_state) / p_strip +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14))

dir.create("figures/main", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/main/figure_main_susceptible.png", fig_main,
       width = 13, height = 7.5, dpi = 500)

ggsave("figures/main/panel_a_seroprevalence_map.png", p_map,
       width = 6, height = 5.5, dpi = 500)
ggsave("figures/main/panel_b_state_susceptible.png", p_state,
       width = 7, height = 4.5, dpi = 500)
ggsave("figures/main/panel_c_municipality_strip.png", p_strip,
       width = 13, height = 3.5, dpi = 500)

cat("\nCounts for the caption — these differ and must not be conflated:\n")
cat("  panel A, all municipalities            :", nrow(csv_main), "\n")
cat("  panel B, states                        :", nrow(state_df), "\n")
cat("  panel C, municipalities fitted         :", nrow(strip_df), "\n")
cat("  of A, with no confirmed case (FOI 0)   :", sum(!thresholds$fitted), "\n")
cat("\nSaved to figures/main/\n")

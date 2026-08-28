# Ratios of the reporting probability between outcome channels, at the anchor
# municipalities.
#
# The fits pair the numerator and denominator within the same posterior draw
# and store the summaries of that ratio, because the ratio of two independently
# summarised posteriors is not the posterior of the ratio. Those summaries are
# used here directly: inverting them afterwards would be wrong for the mean,
# since 1/mean(X) is not mean(1/X), though it is exact for the quantiles.
#
# Direction is case over severe outcome, matching 90_manuscript_numbers.R and
# the manuscript text: a value of 13 means roughly thirteen reported cases for
# every reported hospitalisation. The reciprocal reading is the ratio of
# under-reporting factors and is the same quantity.
#
# The y axis is log10 because these ratios span two orders of magnitude across
# the anchors; the dashed line marks equal reporting.

library(tidyverse)
library(scales)

results <- readRDS("results/chikv_results.rds")

color_hosp  <- "#6A3D9A"
color_death <- "#000000"

uf_ratio_all <- map_dfr(results, ~ .x$uf_ratio)

stopifnot(all(c("ratio_case_hosp_mean",  "ratio_case_hosp_q5",  "ratio_case_hosp_q95",
                "ratio_case_death_mean", "ratio_case_death_q5", "ratio_case_death_q95",
                "ratio_hosp_death_mean", "ratio_hosp_death_q5", "ratio_hosp_death_q95")
              %in% names(uf_ratio_all)))

make_ratio_plot <- function(mean_col, lo_col, hi_col, y_label, point_color) {
  uf_ratio_all %>%
    ggplot(aes(x = Municipality, y = .data[[mean_col]],
               ymin = .data[[lo_col]], ymax = .data[[hi_col]])) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey60",
               linewidth = 0.4) +
    geom_pointrange(color = point_color, size = 0.6) +
    scale_y_log10(labels = label_number(accuracy = 1, big.mark = ",")) +
    labs(x = NULL, y = y_label) +
    theme_bw(base_size = fig_base_size) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          axis.text.x        = element_text(angle = 45, hjust = 1))
}

p_ratio_case_hosp <- make_ratio_plot(
  "ratio_case_hosp_mean", "ratio_case_hosp_q5", "ratio_case_hosp_q95",
  "Case / hospitalization reporting probability", color_hosp)

p_ratio_case_death <- make_ratio_plot(
  "ratio_case_death_mean", "ratio_case_death_q5", "ratio_case_death_q95",
  "Case / death reporting probability", color_death)

p_ratio_hosp_death <- make_ratio_plot(
  "ratio_hosp_death_mean", "ratio_hosp_death_q5", "ratio_hosp_death_q95",
  "Hospitalization / death reporting probability", color_death)

dir.create("figures/C2", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C2/ratio_case_hosp.png",  p_ratio_case_hosp,  width = 7, height = 4.5, dpi = 500)
ggsave("figures/C2/ratio_case_death.png", p_ratio_case_death, width = 7, height = 4.5, dpi = 500)
ggsave("figures/C2/ratio_hosp_death.png", p_ratio_hosp_death, width = 7, height = 4.5, dpi = 500)

cat("Median across anchors of the draw-level mean ratio:\n")
cat("  case / hosp :", signif(median(uf_ratio_all$ratio_case_hosp_mean),  4), "\n")
cat("  case / death:", signif(median(uf_ratio_all$ratio_case_death_mean), 4), "\n")
cat("  hosp / death:", signif(median(uf_ratio_all$ratio_hosp_death_mean), 4), "\n")
cat("\nThese must match the STAGE 1 ratio block of 90_manuscript_numbers.R.\n")

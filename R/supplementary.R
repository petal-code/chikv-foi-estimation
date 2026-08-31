# Registry for the numbered supplementary figures.
#
# The caption document is written against these numbers, so an entry added,
# removed or renumbered here has to be matched in
# manuscript/supplementary_captions.html. save_supp() is the only way figures
# reach figures/supplementary/, so a script that writes one anywhere else has
# been missed.
#
# Composition follows the main figure: panels tagged A, B, C in caption order,
# bold, at the shared text size.

supp_figures <- tibble::tribble(
  ~n,  ~slug,
   1L, "anchor_posterior_predictive",
   2L, "anchor_age_distribution",
   3L, "anchor_seroprevalence_fit",
   4L, "anchor_seroprevalence_by_age",
   5L, "anchor_force_of_infection",
   6L, "anchor_reporting_probability",
   7L, "anchor_reported_fraction",
   8L, "anchor_reporting_ratios",
   9L, "prior_distance",
  10L, "prior_surveillance_capacity",
  11L, "prior_eight_capitals",
  12L, "main_calibration",
  13L, "main_reporting_probability",
  14L, "main_case_ascertainment",
  15L, "main_seroprevalence_and_foi",
  16L, "main_seroprevalence_maps",
  17L, "main_foi_maps",
  18L, "surveillance_calibration",
  19L, "surveillance_reporting_probability",
  20L, "surveillance_case_ascertainment",
  21L, "surveillance_seroprevalence_and_foi",
  22L, "surveillance_seroprevalence_maps",
  23L, "surveillance_foi_maps",
  24L, "eight_capitals_calibration",
  25L, "eight_capitals_reporting_probability",
  26L, "eight_capitals_case_ascertainment",
  27L, "eight_capitals_seroprevalence_and_foi",
  28L, "eight_capitals_seroprevalence_maps",
  29L, "eight_capitals_foi_maps",
  30L, "agreement_main_vs_surveillance",
  31L, "agreement_main_vs_eight_capitals",
  32L, "extrapolation_accuracy"
)

supp_dir <- "figures/supplementary"

supp_path <- function(n) {
  row <- supp_figures[supp_figures$n == n, ]
  stopifnot(nrow(row) == 1L)
  file.path(supp_dir, sprintf("SX%02d_%s.png", n, row$slug))
}

# Tag the panels A, B, C ... in the order they are combined.
tag_panels <- function(p) {
  p + patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold",
                                                    size = fig_base_size))
}

# A single-panel figure carries no tag; a combined one is tagged first.
save_supp <- function(n, plot, width, height, tag = TRUE) {
  dir.create(supp_dir, showWarnings = FALSE, recursive = TRUE)
  path <- supp_path(n)
  ggplot2::ggsave(path, if (tag) tag_panels(plot) else plot,
                  width = width, height = height, dpi = 500)
  cat(sprintf("  %-58s %g x %g in\n", path, width, height))
  invisible(path)
}

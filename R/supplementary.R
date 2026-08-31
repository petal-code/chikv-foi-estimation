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
   1L, "anchor_case_fit",
   2L, "anchor_hospitalization_fit",
   3L, "anchor_death_fit",
   4L, "anchor_case_age",
   5L, "anchor_hospitalization_age",
   6L, "anchor_death_age",
   7L, "anchor_seroprevalence_fit",
   8L, "anchor_seroprevalence_by_age",
   9L, "anchor_force_of_infection",
  10L, "anchor_reporting_probability",
  11L, "anchor_reported_fraction",
  12L, "anchor_reporting_ratios",
  13L, "prior_distance",
  14L, "prior_surveillance_capacity",
  15L, "prior_eight_capitals",
  16L, "main_calibration",
  17L, "main_reporting_probability",
  18L, "main_reported_fraction",
  19L, "main_seroprevalence_and_foi",
  20L, "main_seroprevalence_maps",
  21L, "main_foi_maps",
  22L, "surveillance_calibration",
  23L, "surveillance_reporting_probability",
  24L, "surveillance_reported_fraction",
  25L, "surveillance_seroprevalence_and_foi",
  26L, "surveillance_seroprevalence_maps",
  27L, "surveillance_foi_maps",
  28L, "eight_capitals_calibration",
  29L, "eight_capitals_reporting_probability",
  30L, "eight_capitals_reported_fraction",
  31L, "eight_capitals_seroprevalence_and_foi",
  32L, "eight_capitals_seroprevalence_maps",
  33L, "eight_capitals_foi_maps",
  34L, "agreement_main_vs_surveillance",
  35L, "agreement_main_vs_eight_capitals",
  36L, "extrapolation_accuracy"
)

supp_dir <- "figures/supplementary"

# One knob for the whole supplement. The main figure sets its own.
supp_dpi <- 1000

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
                  width = width, height = height, dpi = supp_dpi)
  cat(sprintf("  %-58s %g x %g in  (%.0f Mpx)\n", path, width, height,
              width * height * supp_dpi^2 / 1e6))
  invisible(path)
}

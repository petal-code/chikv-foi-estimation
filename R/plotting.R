# Shared plotting helpers. Sourced by scripts/ after R/constants.R; the
# functions read region_colors from there at call time.

# Map theme for the prior-surface maps (20 / 50 / 60).
theme_map_prior <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 12),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

# Map theme for the faceted annual maps (31 / 53).
theme_map_facet <- theme_void(base_size = 10) +
  theme(
    strip.text = element_text(face = "bold", size = 9)
  )

make_region_annot <- function(df) {
  df %>%
    group_by(region) %>%
    summarise(x_mid = mean(x_order), x_end = max(x_order), .groups = "drop")
}

make_uf_strip <- function(df, y_label, y_labels_fn, y_limits) {
  region_annot <- make_region_annot(df)
  has_prior    <- "prior_median" %in% names(df)
  
  p <- ggplot(df, aes(x = x_order)) +
    geom_linerange(
      aes(ymin = uf_lo, ymax = uf_hi, color = region),
      alpha = 0.3, linewidth = 0.4
    ) +
    geom_point(
      aes(y = uf_mean, color = region),
      size = 0.6, alpha = 0.8
    )
  
  if (has_prior) {
    p <- p + geom_point(
      aes(y = prior_median),
      color = "grey50", size = 0.1, alpha = 0.4
    )
  }
  
  p +
    geom_vline(
      data = region_annot %>% filter(x_end < max(df$x_order)),
      aes(xintercept = x_end + 0.5),
      color = "grey60", linewidth = 0.4, linetype = "dashed"
    ) +
    geom_text(
      data = region_annot,
      aes(x = x_mid, y = Inf, label = region, color = region),
      size = 3, fontface = "bold", vjust = 1.5
    ) +
    scale_color_manual(values = region_colors, guide = "none") +
    scale_y_continuous(labels = y_labels_fn) +
    # the view is clipped rather than the data filtered: limits= on the scale
    # drops out-of-range values before drawing, which silently removed the
    # credible interval of any municipality reaching past the axis
    coord_cartesian(ylim = y_limits) +
    # no proportional padding: the default 5% each side is ~190 blank
    # municipalities at this n. One unit keeps the end point-ranges whole.
    scale_x_continuous(breaks = NULL, expand = expansion(mult = 0, add = 1)) +
    labs(
      x = paste0("Municipality (n = ", nrow(df), ")"),
      y = y_label
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.subtitle      = element_text(size = 9, color = "grey40")
    )
}

get_region_shades <- function(base_color, n) {
  full_ramp <- colorRampPalette(c("white", base_color, "black"))(100)
  idx <- round(seq(20, 70, length.out = n))
  full_ramp[idx]
}

# Seroprevalence map bins, shared by every seroprevalence map.
sero_breaks <- c(0, 0.25, 0.50, 0.75, 1)
sero_labels <- c("0–25%", "25–50%", "50–75%", "75–100%")
sero_colors <- setNames(viridis(4, option = "plasma", begin = 0.05, end = 0.95),
                        sero_labels)

# Prior distribution strip for the prior-surface scripts, with the anchor
# municipalities highlighted (20 / 60).
make_prior_dist_plot <- function(median_vec, sigma, y_label, y_labels_fn, y_max) {
  
  mu_vec <- log(median_vec)
  lo_vec <- qlnorm(0.025, mu_vec, sigma)
  hi_vec <- pmin(qlnorm(0.975, mu_vec, sigma), y_max)
  
  df <- prior_tbl %>%
    mutate(median_val = median_vec, prior_lo = lo_vec, prior_hi = hi_vec) %>%
    arrange(median_val) %>%
    mutate(
      x_order   = row_number(),
      is_fitted = co_municipio %in% muni_info_fitted$co_municipio
    ) %>%
    left_join(muni_info_fitted %>% select(co_municipio, Municipality),
              by = "co_municipio")
  
  ggplot(df) +
    geom_linerange(
      data = df %>% filter(!is_fitted),
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi),
      color = "grey70", linewidth = 0.2, alpha = 0.2
    ) +
    geom_point(
      data = df %>% filter(!is_fitted),
      aes(x = x_order, y = median_val),
      color = "grey50", size = 0.3, alpha = 0.3
    ) +
    geom_linerange(
      data = df %>% filter(is_fitted),
      aes(x = x_order, ymin = prior_lo, ymax = prior_hi, color = Municipality),
      linewidth = 1, alpha = 1.0
    ) +
    geom_point(
      data = df %>% filter(is_fitted),
      aes(x = x_order, y = median_val, color = Municipality),
      size = 3.0, shape = 21, fill = "white", stroke = 1.5
    ) +
    scale_y_continuous(
      labels = y_labels_fn,
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(breaks = NULL) +
    scale_color_manual(values = muni_color_vec, name = NULL) +
    labs(x = "Municipality (sorted by prior median)", y = y_label) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position    = "bottom")
}

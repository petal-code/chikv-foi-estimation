# Shared plotting helpers. Sourced by scripts/ after R/constants.R; the
# functions read region_colors from there at call time.

# Map theme for the prior-surface maps (20 / 50 / 60).
theme_map_prior <- theme_void(base_size = fig_base_size) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm")
  )

# Map theme for the faceted annual maps (31 / 53).
theme_map_facet <- theme_void(base_size = fig_base_size) +
  theme(
    strip.text = element_text(face = "bold")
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
    theme_bw(base_size = fig_base_size) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank()
    )
}

get_region_shades <- function(base_color, n) {
  full_ramp <- colorRampPalette(c("white", base_color, "black"))(100)
  idx <- round(seq(20, 70, length.out = n))
  full_ramp[idx]
}

# Seroprevalence map bins, shared by every seroprevalence map. Zero stands on
# its own and is drawn white: it is not a low estimate but an absence of
# estimated transmission, and folding it into the lowest band hid a fifth of
# the municipalities inside a coloured category.
sero_breaks <- c(-Inf, 0, 0.15, 0.30, 0.45, 0.60, Inf)
sero_labels <- c("0%", ">0–15%", "15–30%", "30–45%", "45–60%", "≥60%")
sero_colors <- setNames(
  c("white", viridis(length(sero_labels) - 1, option = "plasma",
                     begin = 0.05, end = 0.95)),
  sero_labels)

# Susceptible population map bins, shared by the main figure and any
# supplementary map of the same quantity. Municipal totals run from about 440
# to 11.8 million but half lie below 8,300, so the cut-offs follow a 1-2-5
# sequence that keeps every bin between a twelfth and a third of the
# municipalities. Bins are left-closed: 5,000 belongs to 5K–10K.
susc_breaks <- c(0, 5e3, 1e4, 2e4, 5e4, Inf)
susc_labels <- c("<5K", "5K–10K", "10K–20K", "20K–50K", "≥50K")
susc_colors <- setNames(
  viridis(length(susc_labels), option = "mako", begin = 0.15, end = 0.9,
          direction = -1),
  susc_labels)

# Prior distribution strip for the prior-surface scripts, with the anchor

# ── State outlines over a municipality-level fill ────────────────────

# geobr fails on this machine and the union is slow, so the outlines are
# dissolved from the municipal geometry once and cached.
#
# Interior rings are dropped afterwards. Where two municipal polygons do not
# share an exact edge the union leaves a hairline hole along the boundary, and
# every one of those holes is stroked, which is indistinguishable from drawing
# the municipality borders. A state outline needs no holes: DF and the coastal
# lagoons are drawn by their own polygons.
outer_rings <- function(geom) {
  rings <- lapply(geom, function(g) {
    polys <- if (inherits(g, "POLYGON")) list(unclass(g)) else unclass(g)
    sf::st_multipolygon(lapply(polys, function(p) p[1]))
  })
  sf::st_sfc(rings, crs = sf::st_crs(geom))
}

state_outline <- function(muni_geo, cache = "results/state_geo.rds") {
  if (file.exists(cache)) {
    cached <- readRDS(cache)
    # the stamp is what makes a cache usable, not the file name: anything
    # written before the holes were dropped still carries the municipal edges
    if (isTRUE(attr(cached, "dissolved"))) return(cached)
    message("state_outline: rebuilding ", cache)
  }
  # geobr's own output already names the state, and joining uf_map on top of
  # it would split the column into .x and .y.
  g <- muni_geo
  if (!"abbrev_state" %in% names(g))
    g <- g %>%
      mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
      left_join(uf_map, by = "uf_code")
  g <- g[!is.na(g$abbrev_state), ]
  # The union is explicit: summarise() on a grouped sf dispatches on whichever
  # class comes first, and when it goes to dplyr the municipal outlines survive
  # into the result.
  geom  <- sf::st_make_valid(sf::st_geometry(g))
  parts <- lapply(split(seq_len(nrow(g)), g$abbrev_state),
                  function(i) sf::st_union(geom[i]))
  out <- sf::st_sf(abbrev_state = names(parts),
                   geometry = outer_rings(do.call(c, unname(parts))),
                   crs = sf::st_crs(g))
  stopifnot(nrow(out) <= 27)
  n_poly <- sum(lengths(sf::st_geometry(out)))
  cat("State outlines:", nrow(out), "states,", n_poly, "polygons\n")
  attr(out, "dissolved") <- TRUE
  dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache)
  out
}

# Without this the country loses its shape wherever the fill is white, which
# is every municipality with no estimated transmission.
#
# The municipal fills underneath are stroked in their own colour
# (colour = after_scale(fill)) rather than left unstroked: an unstroked
# polygon leaves a hairline of background along every shared edge once
# rasterised, and 5,570 of them read as a municipality border.
geom_state_border <- function(states, linewidth = 0.15, colour = "grey30")
  geom_sf(data = states, fill = NA, colour = colour, linewidth = linewidth,
          inherit.aes = FALSE)

# These nine are too small or too thin to hold a label inside, and all sit on
# the east coast, so their labels go out over the Atlantic on a leader line.
coastal_small_states <- c("AL", "DF", "ES", "PB", "PE", "RJ", "RN", "SC", "SE")

state_label_layers <- function(states, size = 2.9, colour = "grey10",
                               small = coastal_small_states) {
  xy  <- sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(states)))
  lab <- tibble::tibble(abbrev_state = states$abbrev_state,
                        x = xy[, 1], y = xy[, 2])
  big <- lab[!lab$abbrev_state %in% small, ]
  sml <- lab[ lab$abbrev_state %in% small, ]
  out <- list(geom_text(data = big, aes(x = x, y = y, label = abbrev_state),
                        size = size, colour = colour, inherit.aes = FALSE))
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    warning("ggrepel is not installed; the small states are labelled in place")
    return(c(out, list(geom_text(data = sml,
                                 aes(x = x, y = y, label = abbrev_state),
                                 size = size, colour = colour,
                                 fontface = "bold", inherit.aes = FALSE))))
  }
  c(out, list(ggrepel::geom_text_repel(
    data = sml, aes(x = x, y = y, label = abbrev_state),
    size = size, colour = colour, fontface = "bold", inherit.aes = FALSE,
    nudge_x = 8, direction = "y", hjust = 0, force = 0.5,
    segment.colour = "grey45", segment.size = 0.2,
    min.segment.length = 0, box.padding = 0.12, max.overlaps = Inf,
    seed = 42)))
}

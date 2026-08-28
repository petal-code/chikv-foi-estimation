library(tidyverse)
library(scales)

source("R/constants.R")

cohort_muni_codes <- c(310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340)

results              <- readRDS("results/chikv_results.rds")
results_full_cohort8 <- readRDS("results/chikv_national_full_cohort8.rds")

other8_codes <- setdiff(as.integer(names(results)), cohort_muni_codes)
cat("Other 8 (non-super-gold) municipalities:", length(other8_codes), "\n")
print(other8_codes)

other8_available <- intersect(as.character(other8_codes), names(results_full_cohort8))
cat("Available in cohort8 extrapolation:", length(other8_available), "/",
    length(other8_codes), "\n\n")

source_colors <- c(
  "Direct fit (16-municipality scheme)" = "#1B9E77",
  "8-cohort extrapolation"              = "#D95F02"
)

# ══════════════════════════════════════════════════════════════════
# Seroprevalence (final year)
# ══════════════════════════════════════════════════════════════════

sero_direct <- map_dfr(other8_available, function(mc) {
  res <- results[[mc]]
  res$lambda %>%
    arrange(year) %>%
    mutate(cum_foi     = cumsum(mean),
           cum_foi_q5  = cumsum(q5),
           cum_foi_q95 = cumsum(q95)) %>%
    filter(year == max(years)) %>%
    transmute(
      co_municipio = as.integer(mc),
      Municipality = res$lambda$Municipality[1],
      sero         = 1 - exp(-cum_foi),
      sero_lo      = 1 - exp(-cum_foi_q5),
      sero_hi      = 1 - exp(-cum_foi_q95),
      source       = "Direct fit (16-municipality scheme)"
    )
})

sero_extrap <- map_dfr(other8_available, function(mc) {
  res <- results_full_cohort8[[mc]]
  muni_name <- sero_direct$Municipality[sero_direct$co_municipio == as.integer(mc)]
  res$lambda %>%
    arrange(year) %>%
    mutate(cum_foi     = cumsum(mean),
           cum_foi_q5  = cumsum(q5),
           cum_foi_q95 = cumsum(q95)) %>%
    filter(year == max(years)) %>%
    transmute(
      co_municipio = as.integer(mc),
      Municipality = muni_name,
      sero         = 1 - exp(-cum_foi),
      sero_lo      = 1 - exp(-cum_foi_q5),
      sero_hi      = 1 - exp(-cum_foi_q95),
      source       = "8-cohort extrapolation"
    )
})

sero_compare_other8 <- bind_rows(sero_direct, sero_extrap) %>%
  mutate(source = factor(source, levels = names(source_colors)))

p_sero_other8 <- ggplot(sero_compare_other8,
                        aes(x = Municipality, y = sero, ymin = sero_lo, ymax = sero_hi,
                            color = source)) +
  geom_pointrange(position = position_dodge(width = 0.4), size = 0.6) +
  scale_color_manual(values = source_colors, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
  labs(x = NULL, y = paste0("Seroprevalence, ", max(years))) +
  theme_bw(base_size = fig_base_size) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    legend.position     = "bottom"
  )

# ══════════════════════════════════════════════════════════════════
# Case / Hosp / Death reporting probability (with CI)
# ══════════════════════════════════════════════════════════════════

extract_uf_paired <- function(res_direct, res_extrap, mc) {
  tibble(
    co_municipio     = as.integer(mc),
    Municipality     = res_direct$rho$Municipality[1],
    case_direct      = mean(res_direct$rho$mean),
    case_direct_lo   = mean(res_direct$rho$q5),
    case_direct_hi   = mean(res_direct$rho$q95),
    case_extrap      = mean(res_extrap$rho$mean),
    case_extrap_lo   = mean(res_extrap$rho$q5),
    case_extrap_hi   = mean(res_extrap$rho$q95),
    hosp_direct      = res_direct$rho_hosp$mean,
    hosp_direct_lo   = res_direct$rho_hosp$q5,
    hosp_direct_hi   = res_direct$rho_hosp$q95,
    hosp_extrap      = res_extrap$rho_hosp$mean,
    hosp_extrap_lo   = res_extrap$rho_hosp$q5,
    hosp_extrap_hi   = res_extrap$rho_hosp$q95,
    death_direct     = res_direct$rho_death$mean,
    death_direct_lo  = res_direct$rho_death$q5,
    death_direct_hi  = res_direct$rho_death$q95,
    death_extrap     = res_extrap$rho_death$mean,
    death_extrap_lo  = res_extrap$rho_death$q5,
    death_extrap_hi  = res_extrap$rho_death$q95
  )
}

uf_compare_other8 <- map_dfr(other8_available, function(mc) {
  extract_uf_paired(results[[mc]], results_full_cohort8[[mc]], mc)
})

uf_compare_long <- bind_rows(
  uf_compare_other8 %>% transmute(
    Municipality, type = "Case",
    direct_mean = case_direct, direct_lo = case_direct_lo, direct_hi = case_direct_hi,
    extrap_mean = case_extrap, extrap_lo = case_extrap_lo, extrap_hi = case_extrap_hi
  ),
  uf_compare_other8 %>% transmute(
    Municipality, type = "Hospitalization",
    direct_mean = hosp_direct, direct_lo = hosp_direct_lo, direct_hi = hosp_direct_hi,
    extrap_mean = hosp_extrap, extrap_lo = hosp_extrap_lo, extrap_hi = hosp_extrap_hi
  ),
  uf_compare_other8 %>% transmute(
    Municipality, type = "Death",
    direct_mean = death_direct, direct_lo = death_direct_lo, direct_hi = death_direct_hi,
    extrap_mean = death_extrap, extrap_lo = death_extrap_lo, extrap_hi = death_extrap_hi
  )
) %>%
  pivot_longer(
    cols = c(direct_mean, direct_lo, direct_hi, extrap_mean, extrap_lo, extrap_hi),
    names_to = c("source_raw", ".value"),
    names_pattern = "(direct|extrap)_(mean|lo|hi)"
  ) %>%
  mutate(
    source = if_else(source_raw == "direct",
                     "Direct fit (16-municipality scheme)",
                     "8-cohort extrapolation"),
    source = factor(source, levels = names(source_colors)),
    type   = factor(type, levels = c("Case", "Hospitalization", "Death"))
  )

p_uf_other8 <- ggplot(uf_compare_long,
                      aes(x = Municipality, y = mean, ymin = lo, ymax = hi,
                          color = source)) +
  geom_pointrange(position = position_dodge(width = 0.4), size = 0.6) +
  scale_color_manual(values = source_colors, name = NULL) +
  facet_wrap(~ type, scales = "free_y") +
  labs(x = NULL, y = "Reporting probability") +
  theme_bw(base_size = fig_base_size) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    strip.background   = element_blank(),
    strip.text         = element_text(face = "bold"),
    axis.text.x        = element_text(angle = 45, hjust = 1),
    legend.position     = "bottom"
  )

# ══════════════════════════════════════════════════════════════════
# Save
# ══════════════════════════════════════════════════════════════════

dir.create("figures/C3_compare_cohort8", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C3_compare_cohort8/sero_other8_direct_vs_extrap.png", p_sero_other8,
       width = 8, height = 5, dpi = 500)
ggsave("figures/C3_compare_cohort8/uf_other8_direct_vs_extrap.png", p_uf_other8,
       width = 10, height = 4, dpi = 500)

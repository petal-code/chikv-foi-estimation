library(tidyverse)
library(scales)
library(patchwork)

source("R/constants.R")
source("R/supplementary.R")
source("R/draws.R")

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

draws_anchor  <- readRDS("results/chikv_anchor_draws.rds")
draws_cohort8 <- readRDS("results/chikv_national_draws_cohort8.rds")

muni_names <- vapply(other8_available,
                     function(mc) results[[mc]]$lambda$Municipality[1],
                     character(1))

sero_direct <- sero_final_summary(draws_anchor, other8_available) %>%
  transmute(co_municipio, Municipality = muni_names,
            sero = sero_final, sero_lo = sero_final_lo, sero_hi = sero_final_hi,
            source = "Direct fit (16-municipality scheme)")

sero_extrap <- sero_final_summary(draws_cohort8, other8_available) %>%
  transmute(co_municipio, Municipality = muni_names,
            sero = sero_final, sero_lo = sero_final_lo, sero_hi = sero_final_hi,
            source = "8-cohort extrapolation")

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
# Case / Hosp / Death underreporting factor (with CI)
# ══════════════════════════════════════════════════════════════════

uf_direct <- uf_summary(draws_anchor,  other8_available)
uf_extrap <- uf_summary(draws_cohort8, other8_available)

uf_compare_other8 <- tibble(
  co_municipio    = uf_direct$co_municipio,
  Municipality    = muni_names,
  case_direct     = uf_direct$case,   case_direct_lo  = uf_direct$case_lo,
  case_direct_hi  = uf_direct$case_hi,
  case_extrap     = uf_extrap$case,   case_extrap_lo  = uf_extrap$case_lo,
  case_extrap_hi  = uf_extrap$case_hi,
  hosp_direct     = uf_direct$hosp,   hosp_direct_lo  = uf_direct$hosp_lo,
  hosp_direct_hi  = uf_direct$hosp_hi,
  hosp_extrap     = uf_extrap$hosp,   hosp_extrap_lo  = uf_extrap$hosp_lo,
  hosp_extrap_hi  = uf_extrap$hosp_hi,
  death_direct    = uf_direct$death,  death_direct_lo = uf_direct$death_lo,
  death_direct_hi = uf_direct$death_hi,
  death_extrap    = uf_extrap$death,  death_extrap_lo = uf_extrap$death_lo,
  death_extrap_hi = uf_extrap$death_hi
)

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
  labs(x = NULL, y = "Underreporting factor") +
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

# ── Supplementary figure ────────────────────────────────────────────

cat("\nSupplementary figures:\n")

save_supp(36, p_sero_other8 | p_uf_other8, width = 12, height = 5)

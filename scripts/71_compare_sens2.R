library(tidyverse)
library(scales)
library(ggpubr)

source("R/constants.R")

results_full_16 <- readRDS("results/chikv_national_full.rds")
results_full_8  <- readRDS("results/chikv_national_full_cohort8.rds")

common_munis <- intersect(names(results_full_16), names(results_full_8))
cat("Municipalities in both fits:", length(common_munis), "\n\n")

extract_uf <- function(results_list, muni_codes) {
  case_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(
      co_municipio = as.integer(mc),
      case_uf      = mean(res$rho$mean),
      case_uf_lo   = mean(res$rho$q5),
      case_uf_hi   = mean(res$rho$q95)
    )
  })
  hosp_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(
      co_municipio = as.integer(mc),
      hosp_uf      = res$rho_hosp$mean,
      hosp_uf_lo   = res$rho_hosp$q5,
      hosp_uf_hi   = res$rho_hosp$q95
    )
  })
  death_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(
      co_municipio = as.integer(mc),
      death_uf     = res$rho_death$mean,
      death_uf_lo  = res$rho_death$q5,
      death_uf_hi  = res$rho_death$q95
    )
  })
  case_uf %>%
    left_join(hosp_uf,  by = "co_municipio") %>%
    left_join(death_uf, by = "co_municipio")
}

uf_16 <- extract_uf(results_full_16, common_munis)
uf_8  <- extract_uf(results_full_8,  common_munis)

compare_df <- uf_16 %>%
  rename(
    case_16 = case_uf, case_16_lo = case_uf_lo, case_16_hi = case_uf_hi,
    hosp_16 = hosp_uf, hosp_16_lo = hosp_uf_lo, hosp_16_hi = hosp_uf_hi,
    death_16 = death_uf, death_16_lo = death_uf_lo, death_16_hi = death_uf_hi
  ) %>%
  left_join(
    uf_8 %>%
      rename(
        case_8 = case_uf, case_8_lo = case_uf_lo, case_8_hi = case_uf_hi,
        hosp_8 = hosp_uf, hosp_8_lo = hosp_uf_lo, hosp_8_hi = hosp_uf_hi,
        death_8 = death_uf, death_8_lo = death_uf_lo, death_8_hi = death_uf_hi
      ),
    by = "co_municipio"
  )

cat("Case reporting probability — 16 vs 8 anchor extrapolation:\n")
print(cor.test(compare_df$case_16, compare_df$case_8, method = "spearman"))

cat("\nHospitalization reporting probability — 16 vs 8 anchor extrapolation:\n")
print(cor.test(compare_df$hosp_16, compare_df$hosp_8, method = "spearman"))

cat("\nDeath reporting probability — 16 vs 8 anchor extrapolation:\n")
print(cor.test(compare_df$death_16, compare_df$death_8, method = "spearman"))

theme_scatter <- theme_bw(base_size = fig_base_size) +
  theme(panel.grid.minor = element_blank())

p_case_compare <- ggplot(compare_df, aes(x = case_16, y = case_8)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = case_16_lo, xmax = case_16_hi),
                 color = "#4575B4", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = case_8_lo, ymax = case_8_hi),
                color = "#4575B4", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#4575B4") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(labels = number_format(accuracy = 0.01)) +
  labs(x = "Case reporting probability (16-municipality extrapolation)",
       y = "Case reporting probability (8-cohort extrapolation)") +
  theme_scatter

p_hosp_compare <- ggplot(compare_df, aes(x = hosp_16, y = hosp_8)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = hosp_16_lo, xmax = hosp_16_hi),
                 color = "#6A3D9A", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = hosp_8_lo, ymax = hosp_8_hi),
                color = "#6A3D9A", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#6A3D9A") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.001)) +
  labs(x = "Hospitalization reporting probability (16-municipality extrapolation)",
       y = "Hospitalization reporting probability (8-cohort extrapolation)") +
  theme_scatter

p_death_compare <- ggplot(compare_df, aes(x = death_16, y = death_8)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = death_16_lo, xmax = death_16_hi),
                 color = "#000000", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = death_8_lo, ymax = death_8_hi),
                color = "#000000", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#000000") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "Death reporting probability (16-municipality extrapolation)",
       y = "Death reporting probability (8-cohort extrapolation)") +
  theme_scatter

dir.create("figures/C3_compare_cohort8", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C3_compare_cohort8/case_uf_16_vs_8.png",  p_case_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare_cohort8/hosp_uf_16_vs_8.png",  p_hosp_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare_cohort8/death_uf_16_vs_8.png", p_death_compare,
       width = 6, height = 5, dpi = 500)

# ══════════════════════════════════════════════════════════════════
# Seroprevalence (final year) and FOI (time-averaged)
# ══════════════════════════════════════════════════════════════════

sero_16 <- map_dfr(results_full_16, function(res) {
  res$lambda %>%
    arrange(year) %>%
    mutate(
      cum_foi_mean = cumsum(mean),
      cum_foi_q5   = cumsum(q5),
      cum_foi_q95  = cumsum(q95)
    ) %>%
    filter(year == max(years)) %>%
    transmute(
      co_municipio,
      sero_final    = 1 - exp(-cum_foi_mean),
      sero_final_lo = 1 - exp(-cum_foi_q5),
      sero_final_hi = 1 - exp(-cum_foi_q95)
    )
})

sero_8 <- map_dfr(results_full_8, function(res) {
  res$lambda %>%
    arrange(year) %>%
    mutate(
      cum_foi_mean = cumsum(mean),
      cum_foi_q5   = cumsum(q5),
      cum_foi_q95  = cumsum(q95)
    ) %>%
    filter(year == max(years)) %>%
    transmute(
      co_municipio,
      sero_final    = 1 - exp(-cum_foi_mean),
      sero_final_lo = 1 - exp(-cum_foi_q5),
      sero_final_hi = 1 - exp(-cum_foi_q95)
    )
})

foi_16 <- map_dfr(results_full_16, function(res) {
  tibble(
    co_municipio = res$lambda$co_municipio[1],
    foi_mean     = mean(res$lambda$mean),
    foi_lo       = mean(res$lambda$q5),
    foi_hi       = mean(res$lambda$q95)
  )
})

foi_8 <- map_dfr(results_full_8, function(res) {
  tibble(
    co_municipio = res$lambda$co_municipio[1],
    foi_mean     = mean(res$lambda$mean),
    foi_lo       = mean(res$lambda$q5),
    foi_hi       = mean(res$lambda$q95)
  )
})

sero_compare <- sero_16 %>%
  rename(sero_16 = sero_final, sero_16_lo = sero_final_lo, sero_16_hi = sero_final_hi) %>%
  left_join(
    sero_8 %>%
      rename(sero_8 = sero_final, sero_8_lo = sero_final_lo, sero_8_hi = sero_final_hi),
    by = "co_municipio"
  ) %>%
  filter(co_municipio %in% as.integer(common_munis))

foi_compare <- foi_16 %>%
  rename(foi_16 = foi_mean, foi_16_lo = foi_lo, foi_16_hi = foi_hi) %>%
  left_join(
    foi_8 %>%
      rename(foi_8 = foi_mean, foi_8_lo = foi_lo, foi_8_hi = foi_hi),
    by = "co_municipio"
  ) %>%
  filter(co_municipio %in% as.integer(common_munis))

cat("Seroprevalence (final year) — 16-muni vs 8-cohort:\n")
print(cor.test(sero_compare$sero_16, sero_compare$sero_8, method = "spearman"))

cat("\nFOI (time-averaged) — 16-muni vs 8-cohort:\n")
print(cor.test(foi_compare$foi_16, foi_compare$foi_8, method = "spearman"))

p_sero_compare <- ggplot(sero_compare, aes(x = sero_16, y = sero_8)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = sero_16_lo, xmax = sero_16_hi),
                 color = "#1B9E77", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = sero_8_lo, ymax = sero_8_hi),
                color = "#1B9E77", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#1B9E77") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = paste0("Seroprevalence ", max(years), " (16-municipality extrapolation)"),
       y = paste0("Seroprevalence ", max(years), " (8-cohort extrapolation)")) +
  theme_scatter

p_foi_compare <- ggplot(foi_compare, aes(x = foi_16, y = foi_8)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = foi_16_lo, xmax = foi_16_hi),
                 color = "#D73027", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = foi_8_lo, ymax = foi_8_hi),
                color = "#D73027", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#D73027") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "FOI, time-averaged (16-municipality extrapolation)",
       y = "FOI, time-averaged (8-cohort extrapolation)") +
  theme_scatter

ggsave("figures/C3_compare_cohort8/sero_final_16_vs_8.png", p_sero_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare_cohort8/foi_mean_16_vs_8.png",   p_foi_compare,
       width = 6, height = 5, dpi = 500)

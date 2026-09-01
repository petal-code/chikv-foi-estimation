library(tidyverse)
library(scales)
library(ggpubr)
library(patchwork)

source("R/constants.R")
source("R/supplementary.R")

results_full_idw     <- readRDS("results/chikv_national_full.rds")
results_full_surveil <- readRDS("results/chikv_national_full_surveil.rds")

common_munis <- intersect(names(results_full_idw), names(results_full_surveil))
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

uf_idw     <- extract_uf(results_full_idw,     common_munis)
uf_surveil <- extract_uf(results_full_surveil, common_munis)

compare_df <- uf_idw %>%
  rename(
    case_idw = case_uf, case_idw_lo = case_uf_lo, case_idw_hi = case_uf_hi,
    hosp_idw = hosp_uf, hosp_idw_lo = hosp_uf_lo, hosp_idw_hi = hosp_uf_hi,
    death_idw = death_uf, death_idw_lo = death_uf_lo, death_idw_hi = death_uf_hi
  ) %>%
  left_join(
    uf_surveil %>%
      rename(
        case_surveil = case_uf, case_surveil_lo = case_uf_lo,
        case_surveil_hi = case_uf_hi,
        hosp_surveil = hosp_uf, hosp_surveil_lo = hosp_uf_lo,
        hosp_surveil_hi = hosp_uf_hi,
        death_surveil = death_uf, death_surveil_lo = death_uf_lo,
        death_surveil_hi = death_uf_hi
      ),
    by = "co_municipio"
  )

cat("Case reporting probability — IDW vs surveillance:\n")
print(cor.test(compare_df$case_idw, compare_df$case_surveil, method = "spearman"))

cat("\nHospitalization reporting probability — IDW vs surveillance:\n")
print(cor.test(compare_df$hosp_idw, compare_df$hosp_surveil, method = "spearman"))

cat("\nDeath reporting probability — IDW vs surveillance:\n")
print(cor.test(compare_df$death_idw, compare_df$death_surveil, method = "spearman"))

theme_scatter <- theme_bw(base_size = fig_base_size) +
  theme(panel.grid.minor = element_blank())

p_case_compare <- ggplot(compare_df, aes(x = case_idw, y = case_surveil)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = case_idw_lo, xmax = case_idw_hi),
                 color = "#4575B4", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = case_surveil_lo, ymax = case_surveil_hi),
                color = "#4575B4", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#4575B4") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(labels = number_format(accuracy = 0.01)) +
  labs(x = "Case reporting probability (distance-based IDW)",
       y = "Case reporting probability (surveillance-based)") +
  theme_scatter

p_hosp_compare <- ggplot(compare_df, aes(x = hosp_idw, y = hosp_surveil)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = hosp_idw_lo, xmax = hosp_idw_hi),
                 color = "#6A3D9A", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = hosp_surveil_lo, ymax = hosp_surveil_hi),
                color = "#6A3D9A", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#6A3D9A") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.001)) +
  labs(x = "Hospitalization reporting probability (distance-based IDW)",
       y = "Hospitalization reporting probability (surveillance-based)") +
  theme_scatter

p_death_compare <- ggplot(compare_df, aes(x = death_idw, y = death_surveil)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = death_idw_lo, xmax = death_idw_hi),
                 color = "#000000", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = death_surveil_lo, ymax = death_surveil_hi),
                color = "#000000", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#000000") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "Death reporting probability (distance-based IDW)",
       y = "Death reporting probability (surveillance-based)") +
  theme_scatter

extract_sero <- function(results_list) {
  map_dfr(results_list, function(res) {
    res$lambda %>%
      arrange(year) %>%
      mutate(cum_foi     = cumsum(mean),
             cum_foi_q5  = cumsum(q5),
             cum_foi_q95 = cumsum(q95)) %>%
      filter(year == max(years)) %>%
      transmute(
        co_municipio,
        sero_final    = 1 - exp(-cum_foi),
        sero_final_lo = 1 - exp(-cum_foi_q5),
        sero_final_hi = 1 - exp(-cum_foi_q95)
      )
  })
}

extract_foi <- function(results_list) {
  map_dfr(results_list, function(res) {
    tibble(co_municipio = res$lambda$co_municipio[1],
           foi_mean     = mean(res$lambda$mean),
           foi_lo       = mean(res$lambda$q5),
           foi_hi       = mean(res$lambda$q95))
  })
}

sero_idw     <- extract_sero(results_full_idw)
sero_surveil <- extract_sero(results_full_surveil)

foi_idw     <- extract_foi(results_full_idw)
foi_surveil <- extract_foi(results_full_surveil)

sero_compare <- sero_idw %>%
  rename(sero_idw = sero_final, sero_idw_lo = sero_final_lo,
         sero_idw_hi = sero_final_hi) %>%
  left_join(
    sero_surveil %>%
      rename(sero_surveil = sero_final, sero_surveil_lo = sero_final_lo,
             sero_surveil_hi = sero_final_hi),
    by = "co_municipio"
  ) %>%
  filter(co_municipio %in% as.integer(common_munis))

foi_compare <- foi_idw %>%
  rename(foi_idw = foi_mean, foi_idw_lo = foi_lo, foi_idw_hi = foi_hi) %>%
  left_join(
    foi_surveil %>%
      rename(foi_surveil = foi_mean, foi_surveil_lo = foi_lo,
             foi_surveil_hi = foi_hi),
    by = "co_municipio"
  ) %>%
  filter(co_municipio %in% as.integer(common_munis))

cat("Seroprevalence (final year) — IDW vs surveillance:\n")
print(cor.test(sero_compare$sero_idw, sero_compare$sero_surveil,
               method = "spearman"))

cat("\nFOI (time-averaged) — IDW vs surveillance:\n")
print(cor.test(foi_compare$foi_idw, foi_compare$foi_surveil,
               method = "spearman"))

p_sero_compare <- ggplot(sero_compare, aes(x = sero_idw, y = sero_surveil)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = sero_idw_lo, xmax = sero_idw_hi),
                 color = "#1B9E77", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = sero_surveil_lo, ymax = sero_surveil_hi),
                color = "#1B9E77", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#1B9E77") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(x = paste0("Seroprevalence ", max(years), " (distance-based IDW)"),
       y = paste0("Seroprevalence ", max(years), " (surveillance-based)")) +
  theme_scatter

p_foi_compare <- ggplot(foi_compare, aes(x = foi_idw, y = foi_surveil)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40",
              linewidth = 0.5, linetype = "dashed") +
  geom_errorbarh(aes(xmin = foi_idw_lo, xmax = foi_idw_hi),
                 color = "#D73027", alpha = 0.03, height = 0) +
  geom_errorbar(aes(ymin = foi_surveil_lo, ymax = foi_surveil_hi),
                color = "#D73027", alpha = 0.03, width = 0) +
  geom_point(size = 0.5, alpha = 0.15, color = "#D73027") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "FOI, time-averaged (distance-based IDW)",
       y = "FOI, time-averaged (surveillance-based)") +
  theme_scatter

# ── Supplementary figure ────────────────────────────────────────────

cat("\nSupplementary figures:\n")

save_supp(34, (p_case_compare | p_hosp_compare | p_death_compare) /
              (p_sero_compare | p_foi_compare),
          width = 15, height = 10)

library(tidyverse)
library(scales)
library(ggpubr)

source("R/constants.R")

results_full_idw     <- readRDS("results/chikv_national_full.rds")
results_full_surveil <- readRDS("results/chikv_national_full_surveil.rds")

common_munis <- intersect(names(results_full_idw), names(results_full_surveil))
cat("Municipalities in both fits:", length(common_munis), "\n\n")

extract_uf <- function(results_list, muni_codes) {
  case_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(co_municipio = as.integer(mc), case_uf = mean(res$rho$mean))
  })
  hosp_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(co_municipio = as.integer(mc), hosp_uf = res$rho_hosp$mean)
  })
  death_uf <- map_dfr(muni_codes, function(mc) {
    res <- results_list[[mc]]
    tibble(co_municipio = as.integer(mc), death_uf = res$rho_death$mean)
  })
  case_uf %>%
    left_join(hosp_uf,  by = "co_municipio") %>%
    left_join(death_uf, by = "co_municipio")
}

uf_idw     <- extract_uf(results_full_idw,     common_munis)
uf_surveil <- extract_uf(results_full_surveil, common_munis)

compare_df <- uf_idw %>%
  rename(case_idw = case_uf, hosp_idw = hosp_uf, death_idw = death_uf) %>%
  left_join(
    uf_surveil %>%
      rename(case_surveil = case_uf, hosp_surveil = hosp_uf, death_surveil = death_uf),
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
  geom_point(size = 0.5, alpha = 0.15, color = "#000000") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "Death reporting probability (distance-based IDW)",
       y = "Death reporting probability (surveillance-based)") +
  theme_scatter

dir.create("figures/C3_compare", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C3_compare/case_uf_idw_vs_surveil.png",  p_case_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare/hosp_uf_idw_vs_surveil.png",  p_hosp_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare/death_uf_idw_vs_surveil.png", p_death_compare,
       width = 6, height = 5, dpi = 500)

sero_idw <- map_dfr(results_full_idw, function(res) {
  res$lambda %>%
    arrange(year) %>%
    mutate(cum_foi = cumsum(mean)) %>%
    filter(year == max(years)) %>%
    transmute(co_municipio, sero_final = 1 - exp(-cum_foi))
})

sero_surveil <- map_dfr(results_full_surveil, function(res) {
  res$lambda %>%
    arrange(year) %>%
    mutate(cum_foi = cumsum(mean)) %>%
    filter(year == max(years)) %>%
    transmute(co_municipio, sero_final = 1 - exp(-cum_foi))
})

foi_idw <- map_dfr(results_full_idw, function(res) {
  tibble(co_municipio = res$lambda$co_municipio[1],
         foi_mean = mean(res$lambda$mean))
})

foi_surveil <- map_dfr(results_full_surveil, function(res) {
  tibble(co_municipio = res$lambda$co_municipio[1],
         foi_mean = mean(res$lambda$mean))
})

sero_compare <- sero_idw %>%
  rename(sero_idw = sero_final) %>%
  left_join(
    sero_surveil %>% rename(sero_surveil = sero_final),
    by = "co_municipio"
  ) %>%
  filter(co_municipio %in% as.integer(common_munis))

foi_compare <- foi_idw %>%
  rename(foi_idw = foi_mean) %>%
  left_join(
    foi_surveil %>% rename(foi_surveil = foi_mean),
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
  geom_point(size = 0.5, alpha = 0.15, color = "#D73027") +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  scale_x_continuous(labels = number_format(accuracy = 0.0001)) +
  scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
  labs(x = "FOI, time-averaged (distance-based IDW)",
       y = "FOI, time-averaged (surveillance-based)") +
  theme_scatter

ggsave("figures/C3_compare/sero_final_idw_vs_surveil.png", p_sero_compare,
       width = 6, height = 5, dpi = 500)
ggsave("figures/C3_compare/foi_mean_idw_vs_surveil.png",   p_foi_compare,
       width = 6, height = 5, dpi = 500)

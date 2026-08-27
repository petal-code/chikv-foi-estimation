library(tidyverse)
library(scales)

results <- readRDS("results/chikv_results.rds")

color_hosp  <- "#6A3D9A"
color_death <- "#000000"

# The fits store case/hosp, case/death and hosp/death ratios of the reporting
# probability, paired within each posterior draw. These are inverted here, so
# what is plotted is hosp/case, death/case and death/hosp — small numbers. The
# axis labels previously named the reciprocal.
uf_ratio_all <- map_dfr(results, ~ .x$uf_ratio) %>%
  mutate(
    ratio_hosp_case_mean  = 1 / ratio_case_hosp_mean,
    ratio_hosp_case_q5    = 1 / ratio_case_hosp_q95,
    ratio_hosp_case_q95   = 1 / ratio_case_hosp_q5,
    ratio_death_case_mean = 1 / ratio_case_death_mean,
    ratio_death_case_q5   = 1 / ratio_case_death_q95,
    ratio_death_case_q95  = 1 / ratio_case_death_q5,
    ratio_death_hosp_mean = 1 / ratio_hosp_death_mean,
    ratio_death_hosp_q5   = 1 / ratio_hosp_death_q95,
    ratio_death_hosp_q95  = 1 / ratio_hosp_death_q5
  )

p_ratio_hosp_case <- uf_ratio_all %>%
  ggplot(aes(x = Municipality, y = ratio_hosp_case_mean,
             ymin = ratio_hosp_case_q5, ymax = ratio_hosp_case_q95)) +
  geom_pointrange(color = color_hosp, size = 0.6) +
  scale_y_continuous(limits = c(0, NA),
                     labels = number_format(accuracy = 0.01)) +
  labs(x = NULL, y = "Hospitalization / case reporting probability") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1))

p_ratio_death_case <- uf_ratio_all %>%
  ggplot(aes(x = Municipality, y = ratio_death_case_mean,
             ymin = ratio_death_case_q5, ymax = ratio_death_case_q95)) +
  geom_pointrange(color = color_death, size = 0.6) +
  scale_y_continuous(limits = c(0, NA),
                     labels = number_format(accuracy = 0.001)) +
  labs(x = NULL, y = "Death / case reporting probability") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1))

p_ratio_death_hosp <- uf_ratio_all %>%
  ggplot(aes(x = Municipality, y = ratio_death_hosp_mean,
             ymin = ratio_death_hosp_q5, ymax = ratio_death_hosp_q95)) +
  geom_pointrange(color = color_death, size = 0.6) +
  scale_y_continuous(limits = c(0, NA),
                     labels = number_format(accuracy = 0.01)) +
  labs(x = NULL, y = "Death / hospitalization reporting probability") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1))

dir.create("figures/C2", showWarnings = FALSE, recursive = TRUE)

ggsave("figures/C2/ratio_hosp_case.png",  p_ratio_hosp_case,  width = 5, height = 4, dpi = 500)
ggsave("figures/C2/ratio_death_case.png", p_ratio_death_case, width = 5, height = 4, dpi = 500)
ggsave("figures/C2/ratio_death_hosp.png", p_ratio_death_hosp, width = 5, height = 4, dpi = 500)
# Susceptible population aggregated to state, region and national level from
# the posterior draws, plus municipality-level threshold probabilities.
#
# Every total here is summed inside each draw before quantiles are taken. The
# per-municipality CSVs cannot be used for this: adding their _lo/_hi columns
# across municipalities is a sum of quantiles, which is not the quantile of the
# sum. The script prints both so the difference is visible.
#
# Municipalities with no confirmed cases were never fitted. Their susceptible
# population is their whole population with no uncertainty, and enters each
# group as a fixed offset rather than as draws.

library(tidyverse)

source("R/constants.R")
source("R/draws.R")
source("R/data_population.R")

pop_raw        <- readRDS(pop_path)
pop_muni_total <- build_pop_muni_total(pop_raw)

muni_meta <- pop_muni_total %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state")

bad <- muni_meta %>% filter(is.na(abbrev_state) | is.na(region))
if (nrow(bad) > 0)
  stop(nrow(bad), " municipalities have no state or region and would drop out ",
       "of the aggregated tables: ",
       paste(head(bad$co_municipio, 10), collapse = ", "))
cat("Municipalities in the population file:", nrow(muni_meta), "\n\n")

anchor_draws <- readRDS("results/chikv_anchor_draws.rds")
cat("Anchor municipalities with draws:", length(anchor_draws), "\n")

ANALYSES <- list(
  main = list(
    label   = "main",
    file    = "results/chikv_national_draws.rds",
    anchors = names(anchor_draws),
    suffix  = ""
  ),
  surveil = list(
    label   = "sens1 (surveillance capacity)",
    file    = "results/chikv_national_draws_surveil.rds",
    anchors = names(anchor_draws),
    suffix  = "_surveil"
  ),
  cohort8 = list(
    label   = "sens2 (eight capitals)",
    file    = "results/chikv_national_draws_cohort8.rds",
    anchors = as.character(cohort8_muni_codes),
    suffix  = "_cohort8"
  )
)

dir.create("results", showWarnings = FALSE)

aggregate_one <- function(spec) {

  cat("\n", strrep("=", 66), "\n", spec$label, "\n", strrep("=", 66), "\n", sep = "")

  nat <- readRDS(spec$file)
  anc <- anchor_draws[intersect(spec$anchors, names(anchor_draws))]

  overlap <- intersect(names(nat), names(anc))
  if (length(overlap) > 0)
    stop(length(overlap), " municipalities appear in both the anchor and ",
         "national draw sets")

  draws_list <- c(anc, nat)

  # Fits that lost a chain come back with fewer draws. Resample everything to a
  # common count before anything is summed across municipalities.
  cat("Draws per municipality:", draws_count_summary(draws_list), "\n")
  n_short <- sum(draws_counts(draws_list) < max(draws_counts(draws_list)))
  if (n_short > 0)
    cat("  ", n_short, "municipalities lost at least one chain; resampling to",
        max(draws_counts(draws_list)), "draws\n")
  draws_list <- harmonise_draws(draws_list)

  codes      <- as.integer(names(draws_list))

  meta <- tibble(co_municipio = codes) %>%
    left_join(muni_meta, by = "co_municipio")
  if (any(is.na(meta$pop_total)))
    stop(sum(is.na(meta$pop_total)), " fitted municipalities are absent from ",
         "the population file")

  n_draws <- draws_n(draws_list)
  cat("Fitted municipalities:", length(draws_list),
      "| draws per municipality:", n_draws, "\n")

  cum_foi <- cum_foi_draws(draws_list)
  sero    <- sero_draws(cum_foi)
  susc    <- susceptible_draws(cum_foi, meta$pop_total)

  # Municipalities never fitted: fully susceptible, deterministic.
  unfitted <- muni_meta %>% filter(!(co_municipio %in% codes))
  cat("Municipalities not fitted (force of infection 0):", nrow(unfitted),
      "|", format(round(sum(unfitted$pop_total)), big.mark = ","), "people\n")

  offset_state  <- tapply(unfitted$pop_total, unfitted$abbrev_state, sum)
  offset_region <- tapply(unfitted$pop_total, unfitted$region,       sum)
  offset_total  <- sum(unfitted$pop_total)

  # Both correlation extremes per group, so the choice can be made on the
  # numbers rather than asserted. The inflation factor is not constant: it
  # grows with how many comparably sized municipalities a group contains, so
  # summed quantiles would make error bars encode municipality count rather
  # than uncertainty.
  comonotonic_by <- function(group, offset) {
    lo <- tapply(apply(susc, 2, quantile, 0.025), group, sum)
    hi <- tapply(apply(susc, 2, quantile, 0.975), group, sum)
    lv <- union(names(lo), names(offset))
    # tapply returns a 1-d array; as.numeric drops the dim attribute that would
    # otherwise make these matrix columns and break write_csv
    pick <- function(x) { v <- as.numeric(x[lv]); v[is.na(v)] <- 0; v }
    tibble(group             = lv,
           q2.5_comonotonic  = pick(lo) + pick(offset),
           q97.5_comonotonic = pick(hi) + pick(offset))
  }

  by_state <- summarise_draw_matrix(
    aggregate_draws(susc, meta$abbrev_state, offset = offset_state), "state"
  ) %>%
    left_join(comonotonic_by(meta$abbrev_state, offset_state) %>%
                rename(state = group), by = "state") %>%
    left_join(
      muni_meta %>%
        group_by(state = abbrev_state) %>%
        summarise(region = first(region),
                  n_municipalities = n(),
                  population_2015  = sum(pop_total), .groups = "drop"),
      by = "state"
    ) %>%
    mutate(susceptible_pct = 100 * mean / population_2015,
           region = factor(region, levels = region_order)) %>%
    arrange(region, state) %>%
    relocate(state, region, n_municipalities, population_2015)

  by_region <- summarise_draw_matrix(
    aggregate_draws(susc, meta$region, offset = offset_region), "region"
  ) %>%
    left_join(comonotonic_by(meta$region, offset_region) %>%
                rename(region = group), by = "region") %>%
    left_join(
      muni_meta %>%
        group_by(region) %>%
        summarise(n_municipalities = n(),
                  population_2015  = sum(pop_total), .groups = "drop"),
      by = "region"
    ) %>%
    mutate(susceptible_pct = 100 * mean / population_2015,
           region = factor(region, levels = region_order)) %>%
    arrange(region) %>%
    relocate(region, n_municipalities, population_2015)

  # Summing per-municipality quantiles is not a credible interval: it is the
  # value the total would take if every municipality landed on the same
  # quantile of its own posterior at once. That is exactly the comonotonic
  # case, in which quantiles are additive. The two calculations therefore
  # bracket the truth rather than one being right and the other wrong:
  # draw-level assumes the municipalities are independent, summed quantiles
  # assumes they move in perfect lockstep. They are not independent — they
  # share the anchor fits, the interpolation and the national age profiles —
  # so the honest interval is wider than the draw-level one.
  comono_lo <- sum(apply(susc, 2, quantile, 0.05)) + offset_total
  comono_hi <- sum(apply(susc, 2, quantile, 0.95)) + offset_total

  national <- summarise_draw_vector(total_draws(susc, offset = offset_total)) %>%
    mutate(analysis         = spec$label,
           n_municipalities = nrow(muni_meta),
           n_fitted         = length(draws_list),
           population_2015  = sum(muni_meta$pop_total),
           susceptible_pct  = 100 * mean / population_2015,
           q5_comonotonic   = comono_lo,
           q95_comonotonic  = comono_hi) %>%
    relocate(analysis, n_municipalities, n_fitted, population_2015)

  cat(sprintf(
    "\nNational susceptible population — mean %s\n",
    format(round(national$mean), big.mark = ",")))
  cat(sprintf(
    "  90%% interval, municipalities independent   : [%s, %s]\n",
    format(round(national$q5),  big.mark = ","),
    format(round(national$q95), big.mark = ",")))
  cat(sprintf(
    "  90%% interval, municipalities comonotonic   : [%s, %s]   (%.1fx wider)\n",
    format(round(comono_lo), big.mark = ","),
    format(round(comono_hi), big.mark = ","),
    (comono_hi - comono_lo) / (national$q95 - national$q5)))
  cat("  the two bracket the truth; the model shares priors across\n")
  cat("  municipalities, so neither extreme holds exactly\n")

  # Municipality-level threshold probabilities. A categorical map built on
  # these is honest about municipalities sitting near a bin boundary; one
  # built by thresholding a point estimate is not.
  susc_frac <- exp(-cum_foi)
  thresholds <- tibble(
    co_municipio      = codes,
    p_sero_gt_25      = unname(prob_exceeds(sero, 0.25)),
    p_sero_gt_50      = unname(prob_exceeds(sero, 0.50)),
    p_sero_gt_75      = unname(prob_exceeds(sero, 0.75)),
    p_susceptible_gt_50 = unname(prob_exceeds(susc_frac, 0.50))
  ) %>%
    right_join(muni_meta %>% select(co_municipio, abbrev_state, region),
               by = "co_municipio") %>%
    # never fitted: seroprevalence 0, susceptible fraction 1, with certainty
    mutate(across(starts_with("p_sero"),    ~ replace_na(.x, 0)),
           p_susceptible_gt_50 = replace_na(p_susceptible_gt_50, 1),
           fitted = co_municipio %in% codes) %>%
    arrange(co_municipio)

  cat("Municipalities more likely than not to be >50% susceptible:",
      sum(thresholds$p_susceptible_gt_50 > 0.5), "\n")
  cat("  of which the call is uncertain (probability 0.25-0.75):",
      sum(thresholds$p_susceptible_gt_50 > 0.25 &
          thresholds$p_susceptible_gt_50 < 0.75), "\n")

  cat("\nInterval width, comonotonic / independent, by state.\n")
  cat("A constant factor would mean the choice only rescales the error bars;\n")
  cat("a varying one means it also reorders which states look uncertain.\n")
  infl <- by_state %>%
    transmute(state, region, n_municipalities,
              independent = q97.5 - q2.5,
              comonotonic = q97.5_comonotonic - q2.5_comonotonic,
              factor      = comonotonic / independent) %>%
    arrange(desc(factor))
  print(infl %>% mutate(across(where(is.numeric), ~ signif(.x, 4))), n = Inf)
  cat("range of the factor:", signif(range(infl$factor), 4), "\n")

  write_csv(by_state,
            sprintf("results/susceptible_population_state%s.csv", spec$suffix))
  write_csv(by_region,
            sprintf("results/susceptible_population_region%s.csv", spec$suffix))
  write_csv(thresholds,
            sprintf("results/municipality_threshold_probabilities%s.csv", spec$suffix))


  print(by_region %>% mutate(across(where(is.numeric), ~ signif(.x, 6))),
        width = Inf)

  national
}

national_all <- map_dfr(ANALYSES, aggregate_one)

write_csv(national_all, "results/susceptible_population_national.csv")

cat("\n", strrep("=", 66), "\nNATIONAL TOTALS\n", strrep("=", 66), "\n", sep = "")
print(national_all %>% mutate(across(where(is.numeric), ~ signif(.x, 6))),
      width = Inf)
cat("\nWritten to results/susceptible_population_national.csv\n")

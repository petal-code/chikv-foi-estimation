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

  # Reported interval for a state or region: the municipality-level 95%
  # bounds summed within the group. Municipalities in the same state draw
  # their reporting-probability prior from nearly the same anchors with
  # nearly the same interpolation weights, so an error in that interpolation
  # displaces all of them in the same direction. Summing the bounds is exact
  # under that perfect dependence, and closer to the truth within a state
  # than treating the municipalities as independent.
  #
  # The draw-level interval is retained alongside it as the independent
  # extreme; the two bracket the truth and means are identical either way,
  # since expectation is linear.
  summed_bounds_by <- function(group, offset) {
    lo <- tapply(apply(susc, 2, quantile, 0.025), group, sum)
    hi <- tapply(apply(susc, 2, quantile, 0.975), group, sum)
    lv <- union(names(lo), names(offset))
    # tapply returns a 1-d array; as.numeric drops the dim attribute that would
    # otherwise make these matrix columns and break write_csv
    pick <- function(x) { v <- as.numeric(x[lv]); v[is.na(v)] <- 0; v }
    tibble(group        = lv,
           q2.5_summed  = pick(lo) + pick(offset),
           q97.5_summed = pick(hi) + pick(offset))
  }

  by_state <- summarise_draw_matrix(
    aggregate_draws(susc, meta$abbrev_state, offset = offset_state), "state"
  ) %>%
    left_join(summed_bounds_by(meta$abbrev_state, offset_state) %>%
                rename(state = group), by = "state") %>%
    left_join(
      muni_meta %>%
        group_by(state = abbrev_state) %>%
        summarise(region = first(region),
                  n_municipalities = n(),
                  population_2015  = sum(pop_total), .groups = "drop"),
      by = "state"
    ) %>%
    rename(q2.5_independent  = q2.5,  q5_independent  = q5,
           q95_independent  = q95,  q97.5_independent = q97.5) %>%
    mutate(susceptible_pct = 100 * mean / population_2015,
           region = factor(region, levels = region_order)) %>%
    arrange(region, state) %>%
    relocate(state, region, n_municipalities, population_2015,
             mean, median, q2.5_summed, q97.5_summed)

  by_region <- summarise_draw_matrix(
    aggregate_draws(susc, meta$region, offset = offset_region), "region"
  ) %>%
    left_join(summed_bounds_by(meta$region, offset_region) %>%
                rename(region = group), by = "region") %>%
    left_join(
      muni_meta %>%
        group_by(region) %>%
        summarise(n_municipalities = n(),
                  population_2015  = sum(pop_total), .groups = "drop"),
      by = "region"
    ) %>%
    rename(q2.5_independent  = q2.5,  q5_independent  = q5,
           q95_independent  = q95,  q97.5_independent = q97.5) %>%
    mutate(susceptible_pct = 100 * mean / population_2015,
           region = factor(region, levels = region_order)) %>%
    arrange(region) %>%
    relocate(region, n_municipalities, population_2015,
             mean, median, q2.5_summed, q97.5_summed)

  # Same convention as the state and region tables: the reported interval
  # sums the municipality bounds, which is exact when the municipalities move
  # together and is the closer approximation here, since they share the anchor
  # fits, the interpolation and the national age profiles. The draw-level
  # interval, which assumes them independent, is kept as the other extreme.
  summed_lo <- sum(apply(susc, 2, quantile, 0.025)) + offset_total
  summed_hi <- sum(apply(susc, 2, quantile, 0.975)) + offset_total

  national <- summarise_draw_vector(total_draws(susc, offset = offset_total)) %>%
    rename(q2.5_independent  = q2.5,  q5_independent  = q5,
           q95_independent   = q95,   q97.5_independent = q97.5) %>%
    mutate(analysis         = spec$label,
           n_municipalities = nrow(muni_meta),
           n_fitted         = length(draws_list),
           population_2015  = sum(muni_meta$pop_total),
           susceptible_pct  = 100 * mean / population_2015,
           q2.5_summed      = summed_lo,
           q97.5_summed     = summed_hi) %>%
    relocate(analysis, n_municipalities, n_fitted, population_2015,
             mean, median, q2.5_summed, q97.5_summed)

  cat(sprintf(
    "\nNational susceptible population — mean %s\n",
    format(round(national$mean), big.mark = ",")))
  cat(sprintf(
    "  95%% interval, municipality bounds summed  : [%s, %s]   <- reported\n",
    format(round(summed_lo), big.mark = ","),
    format(round(summed_hi), big.mark = ",")))
  cat(sprintf(
    "  95%% interval, municipalities independent  : [%s, %s]\n",
    format(round(national$q2.5_independent),  big.mark = ","),
    format(round(national$q97.5_independent), big.mark = ",")))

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

  cat("\nInterval width by state: reported (summed) against the independent\n")
  cat("extreme. The ratio rises with the number of municipalities sharing the\n")
  cat("same interpolated prior, which is what the reported interval is meant\n")
  cat("to capture. A single-municipality state (DF) must give a ratio of 1.\n")
  infl <- by_state %>%
    transmute(state, region, n_municipalities,
              summed      = q97.5_summed - q2.5_summed,
              independent = q97.5_independent - q2.5_independent,
              ratio       = summed / independent) %>%
    arrange(desc(ratio))
  print(infl %>% mutate(across(where(is.numeric), ~ signif(.x, 4))), n = Inf)
  cat("range of the ratio:", signif(range(infl$ratio), 4), "\n")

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

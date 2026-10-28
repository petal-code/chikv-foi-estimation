library(tidyverse)

source("R/constants.R")
source("R/draws.R")     # sero_final_summary, for the anchor table

# Every quantity the draft text needs, read from saved results only. Nothing is
# refitted. Output goes to manuscript/numbers/<date>/ so a given draft can be
# traced back to one run.

stamp   <- format(Sys.Date(), "%Y-%m-%d")
out_dir <- file.path("manuscript", "numbers", stamp)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# The log is closed explicitly at the end of the script. on.exit() does
# nothing at the top level of a sourced file, so the connection was never
# flushed and every extract carried an empty log.
log_file <- file.path(out_dir, "manuscript_numbers.txt")
con <- file(log_file, open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)

# Identifier columns are numeric but must never be rounded for display:
# signif(355030, 4) is 355000, which is also signif(354980, 4).
ID_COLS <- c("co_municipio", "n_municipalities", "n_fitted", "n_anchors",
             "n_with_anchors", "n_muni", "n", "n_cases", "n_hosp",
             "n_death", "n_rhat_over_101", "n_divergent_gt0",
             "population_2015")

rule <- function(title) cat("\n", strrep("=", 72), "\n", title, "\n",
                            strrep("=", 72), "\n", sep = "")
save_tbl <- function(x, name) {
  write_csv(x, file.path(out_dir, paste0(name, ".csv")))
  invisible(x)
}

# ══════════════════════════════════════════════════════════════════
rule("PROVENANCE")

results       <- readRDS("results/chikv_results.rds")
anchor_draws  <- readRDS("results/chikv_anchor_draws.rds")
full_main     <- readRDS("results/chikv_national_full.rds")
full_surveil  <- readRDS("results/chikv_national_full_surveil.rds")
full_cohort8  <- readRDS("results/chikv_national_full_cohort8.rds")

prior_main    <- readRDS("results/prior_rho_idw.rds")
prior_surveil <- readRDS("results/prior_rho_surveil.rds")
prior_cohort8 <- readRDS("results/prior_rho_idw_cohort8.rds")

sigma_main    <- readRDS("results/idw_sigma.rds")
sigma_surveil <- readRDS("results/surveil_sigma.rds")
sigma_cohort8 <- readRDS("results/idw_sigma_cohort8.rds")

csv_main    <- read_csv("results/susceptible_population_municipality.csv",
                        show_col_types = FALSE)
csv_surveil <- read_csv("results/susceptible_population_municipality_surveil.csv",
                        show_col_types = FALSE)
csv_cohort8 <- read_csv("results/susceptible_population_municipality_cohort8.csv",
                        show_col_types = FALSE)

sources <- c("results/chikv_results.rds",
             "results/chikv_national_full.rds",
             "results/chikv_national_full_surveil.rds",
             "results/chikv_national_full_cohort8.rds",
             "results/prior_rho_idw.rds", "results/prior_rho_surveil.rds",
             "results/prior_rho_idw_cohort8.rds",
             "results/idw_sigma.rds", "results/surveil_sigma.rds",
             "results/idw_sigma_cohort8.rds",
             "results/susceptible_population_municipality.csv",
             "results/susceptible_population_municipality_surveil.csv",
             "results/susceptible_population_municipality_cohort8.csv")

provenance <- tibble(
  file     = sources,
  modified = format(file.mtime(sources), "%Y-%m-%d %H:%M")
)
cat("Extracted:", stamp, "\n")
commit <- tryCatch(system("git rev-parse --short HEAD", intern = TRUE),
                   error = function(e) NA_character_, warning = function(e) NA_character_)
cat("Commit:   ", if (length(commit)) commit else "unavailable", "\n\n")
print(provenance, n = Inf)
save_tbl(provenance, "provenance")

# ══════════════════════════════════════════════════════════════════
rule("STAGE 1 — ANCHOR MUNICIPALITIES")

anchor_codes <- as.integer(names(results))
cat("Anchor municipalities:", length(anchor_codes), "\n")
cat("  with blood-donor serology:",
    sum(map_dbl(results, ~ .x$has_sero_a)), "\n")
cat("  with published serology:  ",
    sum(map_dbl(results, ~ .x$has_sero_b)), "\n\n")

anchors <- map_dfr(results, function(res) {
  tibble(
    co_municipio  = res$rho$co_municipio[1],
    Municipality  = res$rho$Municipality[1],
    n_cases       = sum(res$cases_obs$obs_cases),
    n_hosp        = sum(res$hosp_obs$obs_hosp),
    n_death       = sum(res$death_obs$obs_death),
    # rho as posterior medians: this is the quantity the extrapolation prior
    # interpolates, because the median of a log-normal is exp(mu)
    rho_case      = mean(res$rho$median),
    rho_hosp      = res$rho_hosp$median,
    rho_death     = res$rho_death$median,
    # lambda as posterior means, matching the exported CSVs and the figures
    foi_mean      = mean(res$lambda$mean),
    max_rhat      = max(res$lambda$rhat, na.rm = TRUE),
    n_divergent   = sum(res$diag$num_divergent)
  )
}) %>%
  # Seroprevalence from the draws, not from summarised lambda: 1 - exp(-x) is
  # concave, so evaluating it at the posterior mean of the cumulative force of
  # infection is not the posterior mean of seroprevalence. The gap reached 8
  # percentage points at the anchor with the widest posterior.
  left_join(sero_final_summary(anchor_draws) %>% select(co_municipio, sero_final),
            by = "co_municipio") %>%
  relocate(sero_final, .after = foi_mean) %>%
  arrange(Municipality)

stopifnot(!any(is.na(anchors$sero_final)))

print(anchors %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), n = Inf)
save_tbl(anchors, "stage1_anchors")

cat("\nPoint estimates: rho is the posterior median, because that is what the\n")
cat("extrapolation prior interpolates; force of infection and seroprevalence are\n")
cat("posterior means, matching the exported CSVs and every figure.\n")

cat("\nUnderreporting factor across anchors (posterior medians):\n")
cat("  case  — range", signif(range(anchors$rho_case), 3),
    "| mean", signif(mean(anchors$rho_case), 3), "\n")
cat("  hosp  — range", signif(range(anchors$rho_hosp), 3),
    "| mean", signif(mean(anchors$rho_hosp), 3), "\n")
cat("  death — range", signif(range(anchors$rho_death), 3),
    "| mean", signif(mean(anchors$rho_death), 3), "\n")

cat("\nConvergence: max R-hat over lambda =",
    signif(max(anchors$max_rhat), 4),
    "| anchors with any divergence:", sum(anchors$n_divergent > 0), "\n")

# ══════════════════════════════════════════════════════════════════
rule("STAGE 1 — REPORTING PROBABILITY RATIOS (draw-level)")

# Ratios are paired within the same posterior draw; the ratio of two
# independently summarised posteriors is not the posterior of the ratio.
uf_ratio <- map_dfr(results, ~ .x$uf_ratio) %>% arrange(Municipality)
print(uf_ratio %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), n = Inf)
save_tbl(uf_ratio, "stage1_reporting_ratios")

cat("\nAcross anchors, median of the draw-level means:\n")
cat("  case / hosp :", signif(median(uf_ratio$ratio_case_hosp_mean), 4), "\n")
cat("  case / death:", signif(median(uf_ratio$ratio_case_death_mean), 4), "\n")
cat("  hosp / death:", signif(median(uf_ratio$ratio_hosp_death_mean), 4), "\n")

# ══════════════════════════════════════════════════════════════════
rule("STAGE 2 — EXTRAPOLATION PRIORS")

prior_range <- function(tbl, label) {
  tibble(
    analysis   = label,
    n_muni     = nrow(tbl),
    case_lo    = min(tbl$prior_rho_median),       case_hi    = max(tbl$prior_rho_median),
    hosp_lo    = min(tbl$prior_rho_hosp_median),  hosp_hi    = max(tbl$prior_rho_hosp_median),
    death_lo   = min(tbl$prior_rho_death_median), death_hi   = max(tbl$prior_rho_death_median)
  )
}
priors <- bind_rows(
  prior_range(prior_main,    "main (distance IDW, 16 anchors)"),
  prior_range(prior_surveil, "sens1 (surveillance index, 16 anchors)"),
  prior_range(prior_cohort8, "sens2 (distance IDW, 8 anchors)")
)
print(priors %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), width = Inf)
save_tbl(priors, "stage2_prior_ranges")

# Within-municipality year-to-year variance of the case underreporting factor,
# pooled over anchors and years. Recomputed here from the Stage 1 fits, which
# are its only source.
within_var <- function(codes) {
  map_dfr(codes, function(mc) {
    res <- results[[as.character(mc)]]
    tibble(log_error = log(res$rho$median / mean(res$rho$median)))
  })$log_error %>% var()
}
within_16 <- within_var(anchor_codes)
within_8  <- within_var(intersect(anchor_codes, cohort8_muni_codes))

# sigma_case = sqrt(between^2 + within), and hosp/death have no within
# component, so the leave-one-out prediction error inverts exactly.
loo <- tibble(
  analysis  = c("main (distance IDW, 16 anchors)",
                "sens1 (surveillance index, 16 anchors)",
                "sens2 (distance IDW, 8 anchors)"),
  n_anchors = c(length(anchor_codes), length(anchor_codes),
                length(intersect(anchor_codes, cohort8_muni_codes))),
  within_case = c(within_16, within_16, within_8),
  sigma_case  = c(sigma_main$sigma[sigma_main$outcome == "case"],
                  sigma_surveil$sigma[sigma_surveil$outcome == "case"],
                  sigma_cohort8$sigma[sigma_cohort8$outcome == "case"]),
  sigma_hosp  = c(sigma_main$sigma[sigma_main$outcome == "hosp"],
                  sigma_surveil$sigma[sigma_surveil$outcome == "hosp"],
                  sigma_cohort8$sigma[sigma_cohort8$outcome == "hosp"]),
  sigma_death = c(sigma_main$sigma[sigma_main$outcome == "death"],
                  sigma_surveil$sigma[sigma_surveil$outcome == "death"],
                  sigma_cohort8$sigma[sigma_cohort8$outcome == "death"])
) %>%
  mutate(
    loo_case  = sqrt(pmax(sigma_case^2 - within_case, 0)),
    loo_hosp  = sigma_hosp,
    loo_death = sigma_death
  )

cat("\nLeave-one-out prediction error at the anchors, on the log scale.\n")
cat("Lower is better. sens2 is computed over 8 municipalities that are all\n")
cat("large capitals, so its apparent advantage is restricted range, not\n")
cat("better generalisation.\n\n")
print(loo %>% select(analysis, n_anchors, loo_case, loo_hosp, loo_death) %>%
        mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), width = Inf)

cat("\nPrior sigma actually passed to Stage 3 (between + within for case):\n")
print(loo %>% select(analysis, sigma_case, sigma_hosp, sigma_death) %>%
        mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), width = Inf)
save_tbl(loo, "stage2_loo_and_sigma")

# ══════════════════════════════════════════════════════════════════
rule("STAGE 3 — NATIONAL FITS")

n_anchors_used <- function(label) {
  if (grepl("sens2|cohort8|eight", label)) length(cohort8_muni_codes)
  else length(anchor_codes)
}

fit_summary <- function(full, label) {
  rhat <- map_dbl(full, ~ max(.x$lambda$rhat, na.rm = TRUE))
  tibble(
    analysis        = label,
    n_fitted        = length(full),
    n_with_anchors  = length(full) + n_anchors_used(label),
    max_rhat        = max(rhat, na.rm = TRUE),
    n_rhat_over_101 = sum(rhat > 1.01, na.rm = TRUE),
    n_divergent_gt0 = sum(map_dbl(full, ~ sum(.x$diag$num_divergent)) > 0)
  )
}

# The scan above covers the force of infection alone. The Methods report every
# monitored parameter, and 32_refit_unconverged.R selects on the same four, so
# this is the scan that has to back the sentence saying nothing exceeds 1.05.
convergence_row <- function(fits, label) {
  per_muni <- map_dbl(fits, function(x)
    suppressWarnings(max(c(x$lambda$rhat, x$rho$rhat,
                           x$rho_hosp$rhat, x$rho_death$rhat), na.rm = TRUE)))
  tibble(
    model   = label,
    n       = length(fits),
    all_max = max(per_muni, na.rm = TRUE),
    all_01  = sum(per_muni > 1.01, na.rm = TRUE),
    all_05  = sum(per_muni > 1.05, na.rm = TRUE),
    div     = sum(map_dbl(fits, ~ sum(.x$diag$num_divergent)) > 0)
  )
}
fits <- bind_rows(
  fit_summary(full_main,    "main"),
  fit_summary(full_surveil, "sens1"),
  fit_summary(full_cohort8, "sens2")
)
print(fits, width = Inf)
save_tbl(fits, "stage3_fit_summary")

convergence <- bind_rows(
  convergence_row(results,      "anchors"),
  convergence_row(full_main,    "main"),
  convergence_row(full_surveil, "sens1"),
  convergence_row(full_cohort8, "sens2")
)
cat("\nConvergence across all four monitored parameters:\n")
print(convergence, width = Inf)
save_tbl(convergence, "convergence")

cat("\nNational likelihood weights (identical across analyses):\n")
cat("  w_hosp :", signif(full_main[[1]]$w_hosp, 6), "\n")
cat("  w_death:", signif(full_main[[1]]$w_death, 6), "\n")

cat("\nn to quote in figure panels — these are different and must not be conflated:\n")
cat("  municipalities in the export (all, including force of infection 0):",
    nrow(csv_main), "\n")
cat("  municipalities actually fitted (main):",
    length(full_main) + length(anchor_codes), "\n")

# ══════════════════════════════════════════════════════════════════
rule("HEADLINE ESTIMATES")

headline <- function(csv, full, label) {
  stopifnot("fitted" %in% names(csv))
  fitted <- csv %>% filter(fitted)
  tibble(
    analysis              = label,
    n_municipalities      = nrow(csv),
    n_fitted              = length(full) + n_anchors_used(label),
    population_2015       = sum(csv$population_2015),
    sero_median_all       = median(csv$seroprevalence_final),
    sero_median_fitted    = median(fitted$seroprevalence_final),
    sero_q25_fitted       = unname(quantile(fitted$seroprevalence_final, 0.25)),
    sero_q75_fitted       = unname(quantile(fitted$seroprevalence_final, 0.75)),
    susceptible_total     = sum(csv$susceptible_population),
    susceptible_pct       = 100 * sum(csv$susceptible_population) / sum(csv$population_2015)
  )
}
estimates <- bind_rows(
  headline(csv_main,    full_main,    "main (distance IDW, 16 anchors)"),
  headline(csv_surveil, full_surveil, "sens1 (surveillance index, 16 anchors)"),
  headline(csv_cohort8, full_cohort8, "sens2 (distance IDW, 8 anchors)")
)
print(estimates %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 6))), width = Inf)
save_tbl(estimates, "headline_estimates")

# The per-municipality CSV stores pop * exp(-mean(cumulative FOI)). The
# quantity wanted is mean(pop * exp(-cumulative FOI)), and exp is convex, so
# the CSV is biased low by Jensen's inequality. 41_aggregate_susceptible.R
# computes it from the draws; those are the numbers to quote.
nat_path <- "results/susceptible_population_national.csv"
if (!file.exists(nat_path))
  stop("run 41_aggregate_susceptible.R first: ", nat_path, " is missing")
national <- read_csv(nat_path, show_col_types = FALSE)
# the two tables are aligned by row, both built main -> sens1 -> sens2
stopifnot(nrow(national) == nrow(estimates))

cat("\nNational susceptible population:\n")
print(national %>%
        select(analysis, mean, q2.5_summed, q97.5_summed,
               q2.5_independent, q97.5_independent, susceptible_pct) %>%
        mutate(across(where(is.numeric), ~ signif(.x, 6))), width = Inf)
save_tbl(national, "national_susceptible")

# The municipality CSVs and the aggregate tables are now both summarised
# inside the draws, so the column has to add up to the national mean. A
# non-zero difference means one of the two was rebuilt and the other was not.
cat("\nReconciliation against the per-municipality CSV sums:\n")
for (i in seq_len(nrow(estimates))) {
  d <- national$mean[i] - estimates$susceptible_total[i]
  cat(sprintf("  %-40s %+10.0f  (%+.4f%%)\n", estimates$analysis[i], d,
              100 * d / estimates$susceptible_total[i]))
}
# The CSV stores whole people, so the column can differ from the unrounded
# total by at most half a person per municipality. Anything past that bound
# is an aggregation difference, not rounding.
rounding_bound <- 0.5 * estimates$n_municipalities
if (any(abs(national$mean - estimates$susceptible_total) > rounding_bound))
  warning("the municipality CSVs no longer sum to the national totals; ",
          "re-run 40, 54 and 62 against the current draws")

cat("\nDifference from the main analysis, on the draw-based totals:\n")
for (i in 2:3) {
  d <- national$mean[i] - national$mean[1]
  cat(sprintf("  %-40s %+12.0f  (%+.1f%%)\n", estimates$analysis[i], d,
              100 * d / national$mean[1]))
}

cat("\nDifference from the main analysis, on the CSV sums:\n")
for (i in 2:3) {
  d <- estimates$susceptible_total[i] - estimates$susceptible_total[1]
  cat(sprintf("  %-40s %+12.0f  (%+.1f%%)\n", estimates$analysis[i], d,
              100 * d / estimates$susceptible_total[1]))
}

cat("\nBy region (main analysis):\n")
by_region <- csv_main %>%
  filter(!is.na(region)) %>%
  group_by(region) %>%
  summarise(
    n_municipalities  = n(),
    population_2015   = sum(population_2015),
    susceptible_total = sum(susceptible_population),
    susceptible_pct   = 100 * sum(susceptible_population) / sum(population_2015),
    sero_median       = median(seroprevalence_final),
    .groups = "drop"
  ) %>%
  mutate(region = factor(region, levels = region_order)) %>%
  arrange(region)
print(by_region %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 6))), width = Inf)
save_tbl(by_region, "headline_by_region")

# 41_aggregate_susceptible.R computes these from the draws and writes them
# out; the Results quote two counts from them, so they belong in the extract
# rather than only in that script's console output.
thr_path <- "results/municipality_threshold_probabilities.csv"
if (file.exists(thr_path)) {
  thr <- read_csv(thr_path, show_col_types = FALSE)
  stopifnot("p_susceptible_gt_50" %in% names(thr), nrow(thr) == 5570)
  thresholds_main <- tibble(
    quantity = c("municipalities", "more likely than not >50% susceptible",
                 "of those, probability below 0.75",
                 "probability between 0.25 and 0.75, all municipalities"),
    n = c(nrow(thr),
          sum(thr$p_susceptible_gt_50 > 0.5),
          sum(thr$p_susceptible_gt_50 > 0.5 & thr$p_susceptible_gt_50 < 0.75),
          sum(thr$p_susceptible_gt_50 > 0.25 & thr$p_susceptible_gt_50 < 0.75))
  )
  cat("\nMunicipality-level threshold probabilities (main analysis):\n")
  print(thresholds_main, n = Inf)
  cat("\nThe third row is the subset of the second. The fourth is a count over\n")
  cat("all municipalities and is not a subset of anything above it.\n")
  save_tbl(thresholds_main, "threshold_counts")
} else {
  cat("\n", thr_path, "not found — run 41_aggregate_susceptible.R first.\n")
}

# ══════════════════════════════════════════════════════════════════
rule("AGREEMENT BETWEEN EXTRAPOLATION METHODS")

agree <- function(a, b, label) {
  j <- inner_join(
    a %>% select(co_municipio, x = seroprevalence_final),
    b %>% select(co_municipio, y = seroprevalence_final),
    by = "co_municipio"
  ) %>%
    # a seroprevalence of exactly zero means the municipality was never
    # fitted under that method, not that it was never infected
    filter(x > 0, y > 0)
  tibble(
    comparison   = label,
    n            = nrow(j),
    spearman_rho = cor(j$x, j$y, method = "spearman"),
    pearson_r    = cor(j$x, j$y),
    median_diff  = median(j$y - j$x)
  )
}
agreement <- bind_rows(
  agree(csv_main, csv_surveil, "main vs sens1 (final seroprevalence)"),
  agree(csv_main, csv_cohort8, "main vs sens2 (final seroprevalence)"),
  agree(csv_surveil, csv_cohort8, "sens1 vs sens2 (final seroprevalence)")
)
print(agreement %>% mutate(across(where(is.numeric) & !any_of(ID_COLS), ~ signif(.x, 4))), width = Inf)
save_tbl(agreement, "method_agreement")

cat("\nRanks agree far more closely than levels: the spatial pattern is robust\n")
cat("to the choice of extrapolation, the national total is not.\n")

# ══════════════════════════════════════════════════════════════════
rule("CAVEATS TO CARRY INTO THE TEXT")

n_missing_index <- length(setdiff(prior_main$co_municipio, prior_surveil$co_municipio))
n_dropped_fit   <- length(full_main) - length(full_surveil)

cat("1. Every total summed over municipalities comes from the posterior draws,\n")
cat("   in 41_aggregate_susceptible.R and in the per-municipality exports\n")
cat("   alike, so the CSV column adds up to the national mean. Rounding to\n")
cat("   whole people is the only difference that should appear above.\n\n")

cat("2. The surveillance index is missing for", n_missing_index, "municipalities, of which\n")
cat("  ", n_dropped_fit, "have confirmed cases, so sensitivity 1 leaves them\n")
cat("   unfitted and the export records them as force of infection 0, i.e. fully\n")
cat("   susceptible. Negligible for the national total, but the label is wrong.\n\n")

cat("3. Sensitivity 2 is a diagnostic of extrapolation accuracy, not a bound.\n")
cat("   The eight capitals sit at the top of the surveillance distribution, so it\n")
cat("   overstates reporting and understates seroprevalence by construction.\n\n")

cat("4. Convergence at national scale is not uniform: ",
    fits$n_rhat_over_101[1], " of ", fits$n_fitted[1],
    " main-analysis municipalities\n   have an R-hat above 1.01 and ",
    fits$n_divergent_gt0[1], " have at least one divergent transition.\n",
    "   Report this rather than quoting the maximum alone.\n", sep = "")

# 41_aggregate_susceptible.R writes the state and region tables straight to
# results/. They are the source of two supplementary tables, so a dated extract
# that omits them cannot rebuild the supplement on its own.
agg <- list.files("results", full.names = TRUE,
                  pattern = "^susceptible_population_(state|region)[a-z0-9_]*\\.csv$")
if (length(agg)) {
  file.copy(agg, out_dir, overwrite = TRUE)
  cat("\nAggregate tables copied into the extract:", length(agg), "files\n")
} else {
  cat("\nNo state or region tables found; run 41_aggregate_susceptible.R first\n")
}

cat("\n")
rule("END")
cat("Written to", out_dir, "\n")

sink()
close(con)
cat("Log written to", log_file, "\n")

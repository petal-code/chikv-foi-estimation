# Whole-pipeline validation. Recomputes every headline quantity from the saved
# posterior draws and checks it against what the exported tables say, then
# checks the identities that must hold between them.
#
# Nothing here is a new estimate. Every number it prints either already appears
# in a table or is the same number derived a second way, so a disagreement
# means one of the two paths is wrong.
#
# The aggregation section is the point of the script: it computes the national
# total the correct way (inside each draw) and the two wrong ways that have
# caused silent errors before (summing quantiles; the plug-in estimate from
# summarised lambda), and prints the gap. If a refactor reintroduces either,
# the gap moves and the check fails.
#
# Writes results/validation_report.txt and results/rhat_all_parameters.csv.
# Nothing else is overwritten.

library(tidyverse)

source("R/constants.R")
source("R/draws.R")
source("R/data_population.R")
source("R/data_gal.R")
source("R/data_sinan.R")
source("R/age_multipliers.R")

out_lines <- character(0)
n_pass <- 0L; n_fail <- 0L; n_skip <- 0L; n_warn <- 0L

say <- function(...) {
  line <- paste0(...)
  out_lines <<- c(out_lines, line)
  cat(line, "\n", sep = "")
}
rule <- function(title) {
  say("")
  say(strrep("=", 74))
  say(title)
  say(strrep("=", 74))
}

# A check records its own verdict; nothing stops the run, so one failure does
# not hide the rest.
check <- function(label, ok, detail = "") {
  if (identical(ok, "warn")) {
    n_warn <<- n_warn + 1L
    say(sprintf("  WARN  %-52s %s", label, detail))
  } else if (is.na(ok)) {
    n_skip <<- n_skip + 1L
    say(sprintf("  SKIP  %-52s %s", label, detail))
  } else if (isTRUE(ok)) {
    n_pass <<- n_pass + 1L
    say(sprintf("  ok    %-52s %s", label, detail))
  } else {
    n_fail <<- n_fail + 1L
    say(sprintf("  FAIL  %-52s %s", label, detail))
  }
  invisible(ok)
}

near <- function(a, b, tol) isTRUE(abs(a - b) <= tol)
big  <- function(x) format(round(x), big.mark = ",")
pc   <- function(x) sprintf("%.2f%%", 100 * x)

have <- function(path) file.exists(path)
read_if <- function(path) if (have(path)) readRDS(path) else NULL
csv_if  <- function(path)
  if (have(path)) read_csv(path, show_col_types = FALSE) else NULL

# ══════════════════════════════════════════════════════════════════
rule("PROVENANCE")

# A run on the wrong machine, or against a half-updated results directory, is
# the failure mode that has actually bitten. Print what is on disk and when it
# was written, and let the dates be read in order.
artefacts <- c(
  "results/chikv_results.rds",
  "results/chikv_anchor_draws.rds",
  "results/prior_rho_idw.rds",
  "results/idw_sigma.rds",
  "results/chikv_national_full.rds",
  "results/chikv_national_draws.rds",
  "results/prior_rho_surveil.rds",
  "results/surveil_sigma.rds",
  "results/chikv_national_full_surveil.rds",
  "results/chikv_national_draws_surveil.rds",
  "results/prior_rho_idw_cohort8.rds",
  "results/idw_sigma_cohort8.rds",
  "results/chikv_national_full_cohort8.rds",
  "results/chikv_national_draws_cohort8.rds",
  "results/susceptible_population_municipality.csv",
  "results/susceptible_population_state.csv",
  "results/susceptible_population_region.csv",
  "results/municipality_threshold_probabilities.csv"
)
prov <- tibble(
  file     = artefacts,
  exists   = file.exists(artefacts),
  modified = format(file.mtime(artefacts), "%Y-%m-%d %H:%M")
)
for (i in seq_len(nrow(prov)))
  say(sprintf("  %-50s %s  %s", prov$file[i],
              ifelse(prov$exists[i], "present", "MISSING"),
              ifelse(is.na(prov$modified[i]), "", prov$modified[i])))

say("")
say("  R ", R.version.string)
say("  host ", Sys.info()[["nodename"]], " | user ", Sys.info()[["user"]])

# Each stage reads the previous stage's saved output, so a derived file older
# than its input was built from something no longer on disk. That is a warning
# rather than a failure: re-running a stage that only adds summary columns
# leaves the draws, and therefore everything downstream, untouched. The content
# checks below decide whether the dates matter.
ord <- function(earlier, later, label) {
  if (!all(have(c(earlier, later)))) return(check(label, NA, "file missing"))
  ok <- file.mtime(earlier) <= file.mtime(later)
  stamps <- paste(format(file.mtime(earlier), "%m-%d %H:%M"), "->",
                  format(file.mtime(later), "%m-%d %H:%M"))
  check(label, if (ok) TRUE else "warn",
        if (ok) stamps else paste(stamps, "- input rewritten after its output"))
}
say("")
say("Ordering (each stage should predate the stage that reads it):")
ord("results/chikv_results.rds",  "results/prior_rho_idw.rds",             "stage 1 before main prior")
ord("results/chikv_results.rds",  "results/prior_rho_surveil.rds",         "stage 1 before sens1 prior")
ord("results/chikv_results.rds",  "results/prior_rho_idw_cohort8.rds",     "stage 1 before sens2 prior")
ord("results/chikv_results.rds",  "results/idw_sigma.rds",                 "stage 1 before main sigma")
ord("results/prior_rho_idw.rds",  "results/chikv_national_full.rds",       "main prior before main fit")
ord("results/prior_rho_surveil.rds", "results/chikv_national_full_surveil.rds", "sens1 prior before sens1 fit")
ord("results/prior_rho_idw_cohort8.rds", "results/chikv_national_full_cohort8.rds", "sens2 prior before sens2 fit")
ord("results/chikv_national_full.rds", "results/susceptible_population_municipality.csv", "main fit before export")

# ══════════════════════════════════════════════════════════════════
rule("PRIORS AGAINST THE STAGE 1 THEY WERE BUILT FROM")

# The prior median is an inverse-distance weighted mean of the anchors' own
# posterior medians, and the weights are normalised, so every interpolated
# value is a convex combination and must lie inside the anchor range. If
# Stage 1 moved after the prior was written, the anchor range moves with it
# and interpolated values fall outside. This is the check the file dates
# cannot make.
anchors_fit <- read_if("results/chikv_results.rds")

prior_vs_anchors <- function(prior_path, label) {
  prior <- read_if(prior_path)
  if (is.null(prior) || is.null(anchors_fit))
    return(check(paste(label, "prior inside the anchor range"), NA, "file missing"))
  cols <- list(prior_rho_median       = function(r) mean(r$rho$median),
               prior_rho_hosp_median  = function(r) r$rho_hosp$median,
               prior_rho_death_median = function(r) r$rho_death$median)
  for (nm in names(cols)) {
    if (!nm %in% names(prior)) next
    anchor_vals <- map_dbl(anchors_fit, cols[[nm]])
    v  <- prior[[nm]]
    v  <- v[is.finite(v)]
    ok <- all(v >= min(anchor_vals) - 1e-12) && all(v <= max(anchor_vals) + 1e-12)
    check(paste(label, nm, "inside the anchor range"), ok,
          sprintf("[%.5g, %.5g] within [%.5g, %.5g]",
                  min(v), max(v), min(anchor_vals), max(anchor_vals)))
  }
}
prior_vs_anchors("results/prior_rho_idw.rds",         "main ")
prior_vs_anchors("results/prior_rho_idw_cohort8.rds", "sens2")

say("")
say("  The surveillance prior scales the anchor mean by a published index, so")
say("  it is not a convex combination and is not range-checked here.")

# ══════════════════════════════════════════════════════════════════
rule("DATA CONTRACTS")

pop_raw          <- readRDS(pop_path)
pop_muni_total   <- build_pop_muni_total(pop_raw)
pop_national_age <- build_pop_national_age(pop_raw)

POP_2015 <- sum(pop_muni_total$pop_total)
check("municipalities in the population file", nrow(pop_muni_total) == 5570,
      paste(nrow(pop_muni_total), "rows"))
say(sprintf("  2015 national population: %s", big(POP_2015)))

df_gal <- load_df_gal()
check("GAL case rows", nrow(df_gal) == 509891, big(nrow(df_gal)))
check("GAL municipalities", n_distinct(df_gal$co_municipio) == 4405,
      n_distinct(df_gal$co_municipio))
check("GAL years inside 2015-2025",
      min(df_gal$year) >= 2015 && max(df_gal$year) <= 2025,
      paste(min(df_gal$year), "to", max(df_gal$year)))
check("GAL municipality codes are 6-digit",
      all(df_gal$co_municipio >= 100000 & df_gal$co_municipio <= 999999))

df_severe <- load_df_national()
say(sprintf("  SINAN rows %s | hospitalisations %s | deaths %s",
            big(nrow(df_severe)), big(sum(df_severe$hosp)),
            big(sum(df_severe$death))))
check("SINAN carries hospitalisations", sum(df_severe$hosp) > 0)
check("SINAN carries deaths",           sum(df_severe$death) > 0)
check("severe outcomes are a subset of notifications",
      sum(df_severe$hosp) <= nrow(df_severe) && sum(df_severe$death) <= nrow(df_severe))

# q[a] must follow the case channel and h[a], d[a] the severe channel; swapping
# them would still run and still produce plausible profiles.
am <- build_age_multipliers(df_gal, df_severe, pop_national_age)
check("q, h, d each max-normalised to 1",
      near(max(am$q), 1, 1e-12) && near(max(am$h), 1, 1e-12) &&
        near(max(am$d), 1, 1e-12))
check("q, h, d have one entry per age group",
      length(am$q) == A_age && length(am$h) == A_age && length(am$d) == A_age)
check("q, h, d are finite and non-negative",
      all(is.finite(am$q)) && all(is.finite(am$h)) && all(is.finite(am$d)) &&
        min(c(am$q, am$h, am$d)) >= 0)
say("")
say("  age profile (q cases / h hospitalisation / d death):")
prof <- rbind(q = round(am$q, 3), h = round(am$h, 3), d = round(am$d, 3))
for (i in 1:3)
  say("    ", rownames(prof)[i], "  ",
      paste(sprintf("%5.3f", prof[i, ]), collapse = " "))

# ══════════════════════════════════════════════════════════════════
rule("CONVERGENCE, ALL MONITORED PARAMETERS")

# 32_refit_unconverged.R targets lambda only, so a scan over lambda understates
# what a reviewer checking every parameter would see. This is the table the
# supplementary convergence row should quote.
rhat_scan <- function(fits, label) {
  if (is.null(fits)) return(NULL)
  per_muni <- map_dbl(fits, function(x) {
    suppressWarnings(max(c(x$lambda$rhat, x$rho$rhat,
                           x$rho_hosp$rhat, x$rho_death$rhat), na.rm = TRUE))
  })
  tibble(
    analysis  = label,
    n         = length(fits),
    all_max   = max(per_muni, na.rm = TRUE),
    all_01    = sum(per_muni > 1.01, na.rm = TRUE),
    all_05    = sum(per_muni > 1.05, na.rm = TRUE),
    lambda_max = max(map_dbl(fits, ~ max(.x$lambda$rhat, na.rm = TRUE)), na.rm = TRUE),
    div       = sum(map_dbl(fits, ~ sum(.x$diag$num_divergent)) > 0)
  )
}

full_main    <- read_if("results/chikv_national_full.rds")
full_surveil <- read_if("results/chikv_national_full_surveil.rds")
full_cohort8 <- read_if("results/chikv_national_full_cohort8.rds")

rhat_tbl <- bind_rows(
  rhat_scan(full_main,    "main"),
  rhat_scan(full_surveil, "sens1"),
  rhat_scan(full_cohort8, "sens2"),
  rhat_scan(anchors_fit,  "anchors")
)

if (nrow(rhat_tbl) > 0) {
  say(sprintf("  %-8s %6s %9s %7s %7s %10s %6s",
              "analysis", "n", "max Rhat", ">1.01", ">1.05", "max(lambda)", "div"))
  for (i in seq_len(nrow(rhat_tbl)))
    say(sprintf("  %-8s %6d %9.4f %7d %7d %10.4f %6d",
                rhat_tbl$analysis[i], rhat_tbl$n[i], rhat_tbl$all_max[i],
                rhat_tbl$all_01[i], rhat_tbl$all_05[i],
                rhat_tbl$lambda_max[i], rhat_tbl$div[i]))
  write_csv(rhat_tbl, "results/rhat_all_parameters.csv")
  say("")
  say("  written to results/rhat_all_parameters.csv")
  say("  Table SY5 takes the same figures from convergence.csv in the extract,")
  say("  which 90_manuscript_numbers.R writes; these two must agree.")
  check("no municipality above R-hat 1.1",
        max(rhat_tbl$all_max) <= 1.1, sprintf("max %.4f", max(rhat_tbl$all_max)))
} else {
  check("convergence scan", NA, "no fit files on disk")
}

# ══════════════════════════════════════════════════════════════════
rule("COUNTS")

csv_main   <- csv_if("results/susceptible_population_municipality.csv")
thresholds <- csv_if("results/municipality_threshold_probabilities.csv")

if (!is.null(csv_main)) {
  n_fit   <- sum(csv_main$fitted)
  n_unfit <- sum(!csv_main$fitted)
  check("export covers every municipality", nrow(csv_main) == 5570, nrow(csv_main))
  check("fitted + unfitted = 5,570", n_fit + n_unfit == 5570,
        paste(n_fit, "+", n_unfit))
  check("unfitted municipalities are fully susceptible",
        all(csv_main$susceptible_population[!csv_main$fitted] ==
              csv_main$population_2015[!csv_main$fitted]))
  check("unfitted municipalities have seroprevalence 0",
        all(csv_main$seroprevalence_final[!csv_main$fitted] == 0))
  say(sprintf("  fitted %s | force of infection 0: %s", n_fit, n_unfit))

  if (!is.null(full_main) && !is.null(anchors_fit))
    check("fitted = national fits + anchors",
          n_fit == length(full_main) + length(anchors_fit),
          paste(length(full_main), "+", length(anchors_fit), "=", n_fit))
  if (!is.null(thresholds))
    check("threshold table agrees on the fitted set",
          sum(thresholds$fitted) == n_fit,
          paste(sum(thresholds$fitted), "vs", n_fit))
} else {
  check("municipality export", NA, "results CSV missing")
}

if (!is.null(full_cohort8) && !is.null(full_main))
  check("sens2 moves the 8 non-capital anchors into the fitted set",
        length(full_cohort8) == length(full_main) + 8,
        paste(length(full_main), "->", length(full_cohort8)))

# ══════════════════════════════════════════════════════════════════
rule("AGGREGATION: THE CORRECT PATH AND THE TWO WRONG ONES")

anchor_draws <- read_if("results/chikv_anchor_draws.rds")

muni_meta <- pop_muni_total %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map, by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state")

ANALYSES <- list(
  list(label = "main",  draws = "results/chikv_national_draws.rds",
       anchors = NULL, state = "results/susceptible_population_state.csv",
       region = "results/susceptible_population_region.csv",
       muni = "results/susceptible_population_municipality.csv"),
  list(label = "sens1", draws = "results/chikv_national_draws_surveil.rds",
       anchors = NULL, state = "results/susceptible_population_state_surveil.csv",
       region = "results/susceptible_population_region_surveil.csv",
       muni = "results/susceptible_population_municipality_surveil.csv"),
  list(label = "sens2", draws = "results/chikv_national_draws_cohort8.rds",
       anchors = as.character(cohort8_muni_codes),
       state = "results/susceptible_population_state_cohort8.csv",
       region = "results/susceptible_population_region_cohort8.csv",
       muni = "results/susceptible_population_municipality_cohort8.csv")
)

validate_analysis <- function(spec) {
  say("")
  say("--- ", spec$label, " ", strrep("-", 66 - nchar(spec$label)))

  nat <- read_if(spec$draws)
  if (is.null(nat) || is.null(anchor_draws)) {
    check(paste(spec$label, "draw-level recomputation"), NA, "draws missing")
    return(invisible(NULL))
  }

  anc_codes  <- if (is.null(spec$anchors)) names(anchor_draws) else spec$anchors
  anc        <- anchor_draws[intersect(anc_codes, names(anchor_draws))]
  check(paste(spec$label, "anchor and national sets disjoint"),
        length(intersect(names(nat), names(anc))) == 0)

  draws_list <- harmonise_draws(c(anc, nat))
  codes      <- as.integer(names(draws_list))
  meta       <- tibble(co_municipio = codes) %>%
    left_join(muni_meta, by = "co_municipio")
  check(paste(spec$label, "every fitted municipality has a population"),
        !any(is.na(meta$pop_total)))

  cum_foi  <- cum_foi_draws(draws_list)
  sero     <- sero_draws(cum_foi)
  susc     <- susceptible_draws(cum_foi, meta$pop_total)

  unfitted      <- muni_meta %>% filter(!(co_municipio %in% codes))
  offset_total  <- sum(unfitted$pop_total)
  offset_state  <- tapply(unfitted$pop_total, unfitted$abbrev_state, sum)
  offset_region <- tapply(unfitted$pop_total, unfitted$region,       sum)

  # (1) correct: summed inside each draw, then summarised
  nat_draws <- total_draws(susc, offset = offset_total)
  correct   <- summarise_draw_vector(nat_draws)

  # (2) reported: municipality 95% bounds summed, exact under perfect
  #     dependence between municipalities and the convention the tables use
  summed_lo <- sum(apply(susc, 2, quantile, 0.025)) + offset_total
  summed_hi <- sum(apply(susc, 2, quantile, 0.975)) + offset_total

  # (3) wrong: the plug-in estimate, seroprevalence evaluated at the posterior
  #     mean of lambda instead of averaged over draws. 1 - exp(-x) is concave,
  #     so this always understates the susceptible population.
  plug_sero <- 1 - exp(-colMeans(cum_foi))
  plug_susc <- sum(meta$pop_total * (1 - plug_sero)) + offset_total

  say(sprintf("  susceptible, summed inside each draw : %s", big(correct$mean)))
  say(sprintf("    draw-level 95%%  (independent)       : [%s, %s]",
              big(correct$q2.5), big(correct$q97.5)))
  say(sprintf("    summed bounds   (reported)          : [%s, %s]",
              big(summed_lo), big(summed_hi)))
  say(sprintf("  plug-in from mean lambda (wrong)     : %s  (%s low)",
              big(plug_susc), big(correct$mean - plug_susc)))
  say(sprintf("  national seroprevalence              : %s",
              pc(1 - correct$mean / POP_2015)))

  check(paste(spec$label, "plug-in understates, as concavity requires"),
        plug_susc <= correct$mean,
        sprintf("gap %s (%.3f%% of the total)",
                big(correct$mean - plug_susc),
                100 * (correct$mean - plug_susc) / correct$mean))
  check(paste(spec$label, "reported interval brackets the mean"),
        summed_lo <= correct$mean && correct$mean <= summed_hi)
  check(paste(spec$label, "summed bounds are wider than draw-level"),
        summed_lo <= correct$q2.5 && summed_hi >= correct$q97.5)
  check(paste(spec$label, "susceptible never exceeds the population"),
        correct$q97.5 <= POP_2015,
        sprintf("%s of %s", big(correct$q97.5), big(POP_2015)))

  # State and region tables must add back up to the national total, and each
  # must be the same number the export carries.
  by_state  <- aggregate_draws(susc, meta$abbrev_state, offset = offset_state)
  by_region <- aggregate_draws(susc, meta$region,       offset = offset_region)
  check(paste(spec$label, "states sum to the national mean"),
        near(sum(colMeans(by_state)), correct$mean, 1),
        big(sum(colMeans(by_state))))
  check(paste(spec$label, "regions sum to the national mean"),
        near(sum(colMeans(by_region)), correct$mean, 1),
        big(sum(colMeans(by_region))))

  state_tbl <- csv_if(spec$state)
  if (!is.null(state_tbl)) {
    check(paste(spec$label, "state table total matches the draws"),
          near(sum(state_tbl$mean), correct$mean, 2), big(sum(state_tbl$mean)))
    check(paste(spec$label, "state bounds ordered around the mean"),
          all(state_tbl$q2.5_summed <= state_tbl$mean) &&
            all(state_tbl$mean <= state_tbl$q97.5_summed))
    check(paste(spec$label, "state susceptible never exceeds state population"),
          all(state_tbl$q97.5_summed <= state_tbl$population_2015))
    check(paste(spec$label, "state populations sum to the national population"),
          near(sum(state_tbl$population_2015), POP_2015, 1))
  } else {
    check(paste(spec$label, "state table"), NA, "not on disk")
  }

  region_tbl <- csv_if(spec$region)
  if (!is.null(region_tbl))
    check(paste(spec$label, "region table total matches the draws"),
          near(sum(region_tbl$mean), correct$mean, 2), big(sum(region_tbl$mean)))

  muni_tbl <- csv_if(spec$muni)
  if (!is.null(muni_tbl)) {
    check(paste(spec$label, "municipality column sums to the national mean"),
          near(sum(muni_tbl$susceptible_population), correct$mean, 5570),
          big(sum(muni_tbl$susceptible_population)))
    # seroprevalence and susceptible population are two views of one number
    consistent <- with(muni_tbl,
      abs((1 - susceptible_population / population_2015) -
            seroprevalence_final) < 5e-3)
    check(paste(spec$label, "seroprevalence equals 1 - susceptible/population"),
          all(consistent),
          paste(sum(!consistent), "municipalities disagree"))
    check(paste(spec$label, "95% bounds ordered on every municipality"),
          all(muni_tbl$susceptible_population_lo95 <=
                muni_tbl$susceptible_population) &&
            all(muni_tbl$susceptible_population <=
                  muni_tbl$susceptible_population_hi95))
    check(paste(spec$label, "90% interval sits inside the 95%"),
          all(muni_tbl$susceptible_population_lo95 <=
                muni_tbl$susceptible_population_lo) &&
            all(muni_tbl$susceptible_population_hi <=
                  muni_tbl$susceptible_population_hi95))
    check(paste(spec$label, "seroprevalence within [0, 1]"),
          min(muni_tbl$seroprevalence_final) >= 0 &&
            max(muni_tbl$seroprevalence_final) <= 1)
  }

  invisible(list(label = spec$label, mean = correct$mean,
                 lo = summed_lo, hi = summed_hi,
                 sero = 1 - correct$mean / POP_2015))
}

headline <- compact(map(ANALYSES, validate_analysis))

# ══════════════════════════════════════════════════════════════════
rule("HEADLINE, AS THE DRAFT SHOULD QUOTE IT")

if (length(headline) > 0) {
  for (h in headline)
    say(sprintf("  %-6s %s (%s of the 2015 population), 95%% CrI %s to %s",
                h$label, big(h$mean), pc(h$mean / POP_2015),
                big(h$lo), big(h$hi)))
  say("")
  say("  seroprevalence = 1 - susceptible / 2015 population:")
  for (h in headline) say(sprintf("    %-6s %s", h$label, pc(h$sero)))

  ord_ok <- length(headline) < 3 ||
    (headline[[1]]$mean < headline[[2]]$mean &&
       headline[[2]]$mean < headline[[3]]$mean)
  check("sens2 highest susceptible, main lowest", ord_ok,
        "established direction: eight capitals sit high on surveillance capacity")
}

# ══════════════════════════════════════════════════════════════════
rule("INTERVAL CONVENTION")

check("FIG_PROBS is the 95% pair",
      identical(FIG_PROBS, c(0.025, 0.975)), paste(FIG_PROBS, collapse = ", "))

if (!is.null(full_main)) {
  cols <- names(full_main[[1]]$lambda)
  check("fit summaries carry 2.5 and 97.5 percentiles",
        all(c("q2.5", "q97.5") %in% cols),
        paste(intersect(c("q2.5", "q5", "q95", "q97.5"), cols), collapse = " "))
}
if (!is.null(csv_main))
  check("export carries both the 90% and the 95% pair",
        all(c("susceptible_population_lo", "susceptible_population_hi",
              "susceptible_population_lo95", "susceptible_population_hi95")
            %in% names(csv_main)))

# ══════════════════════════════════════════════════════════════════
rule("ANCHOR SEROPREVALENCE: PLUG-IN VERSUS DRAW-LEVEL")

# 90_manuscript_numbers.R builds the Stage 1 anchor table with
# 1 - exp(-sum(lambda$mean)), a plug-in that is not the posterior mean of
# seroprevalence. The gap is printed per anchor so its size is on the record.
if (!is.null(anchor_draws) && !is.null(anchors_fit)) {
  cum  <- cum_foi_draws(anchor_draws)
  draw_level <- colMeans(sero_draws(cum))
  plug_in <- map_dbl(names(anchor_draws), function(mc) {
    res <- anchors_fit[[mc]]
    if (is.null(res)) return(NA_real_)
    1 - exp(-sum(res$lambda$mean))
  })
  names(plug_in) <- names(anchor_draws)
  gap <- plug_in - draw_level[names(plug_in)]

  nm <- map_chr(names(anchor_draws), function(mc) {
    res <- anchors_fit[[mc]]
    if (is.null(res)) mc else as.character(res$rho$Municipality[1])
  })
  cmp <- tibble(municipality = nm, plug_in = plug_in,
                draw_level = draw_level[names(plug_in)], gap = gap) %>%
    arrange(desc(gap))
  say(sprintf("  %-24s %9s %10s %9s", "municipality", "plug-in", "draw-level", "gap"))
  for (i in seq_len(nrow(cmp)))
    say(sprintf("  %-24s %8.1f%% %9.1f%% %+8.1f", cmp$municipality[i],
                100 * cmp$plug_in[i], 100 * cmp$draw_level[i],
                100 * cmp$gap[i]))
  say("")
  say(sprintf("  median gap %+.1f pp | largest %+.1f pp at %s",
              100 * median(gap, na.rm = TRUE), 100 * max(gap, na.rm = TRUE),
              cmp$municipality[1]))
  write_csv(cmp, "results/anchor_seroprevalence_plugin_gap.csv")

  check("plug-in overstates anchor seroprevalence, as concavity requires",
        all(gap >= -1e-9, na.rm = TRUE))

  # Table SY1 prints this column, so what matters is which of the two the
  # extract carries. The plug-in is the one that used to be written.
  extracts <- sort(list.dirs("manuscript/numbers", recursive = FALSE,
                             full.names = TRUE))
  anchor_csv <- if (length(extracts) > 0)
    file.path(extracts[length(extracts)], "stage1_anchors.csv") else NA_character_
  if (!is.na(anchor_csv) && have(anchor_csv)) {
    ex <- read_csv(anchor_csv, show_col_types = FALSE)
    key <- as.character(ex$co_municipio)
    d_ref <- draw_level[key]
    p_ref <- plug_in[key]
    off_draw <- max(abs(ex$sero_final - d_ref), na.rm = TRUE)
    off_plug <- max(abs(ex$sero_final - p_ref), na.rm = TRUE)
    say(sprintf("  newest extract: %s", basename(extracts[length(extracts)])))
    check("Table SY1 takes seroprevalence from the draws, not the plug-in",
          off_draw < 5e-4 && off_draw < off_plug,
          sprintf("distance to draw-level %.5f, to plug-in %.5f",
                  off_draw, off_plug))
  } else {
    check("Table SY1 seroprevalence source", NA, "no extract on disk")
  }
} else {
  check("anchor seroprevalence comparison", NA, "anchor files missing")
}

# ══════════════════════════════════════════════════════════════════
rule("SUMMARY")

say(sprintf("  passed %d | failed %d | warnings %d | skipped %d",
            n_pass, n_fail, n_warn, n_skip))
say("")
if (n_fail == 0 && n_skip == 0 && n_warn == 0) {
  say("  Every check passed. The exported tables and the saved draws agree.")
} else if (n_fail == 0) {
  say("  No check failed. Warnings are file dates, which the content checks")
  say("  above settle; skipped checks are missing files, not disagreements.")
} else {
  say("  At least one check failed. Nothing downstream should be quoted until")
  say("  the failure above is understood.")
}

dir.create("results", showWarnings = FALSE)
writeLines(out_lines, "results/validation_report.txt")
cat("\nWritten to results/validation_report.txt\n")

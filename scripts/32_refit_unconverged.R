# Refit the municipalities whose chains did not mix, at a higher target
# acceptance rate and with a longer warmup.
#
# Sampler settings do not change the target distribution — the posterior is the
# same, these draws simply explore it better — so refitted municipalities can be
# merged back beside the rest without inconsistency. Priors, likelihoods and
# data are untouched.
#
# Poor mixing concentrates in municipalities with many cases, not few. The
# force of infection and the underreporting factor are identified only through
# their product, which the case counts pin down ever more tightly as counts
# grow, while the prior alone separates them. The posterior is therefore a
# ridge that gets thinner with more data, and a thin curved ridge is what the
# default step size struggles with.

library(tidyverse)
library(lubridate)
library(cmdstanr)
library(parallel)

source("R/constants.R")
source("R/draws.R")
source("R/data_sinan.R")
source("R/data_gal.R")
source("R/data_population.R")
source("R/age_multipliers.R")
source("R/stan_data.R")
source("R/fit_national.R")

# Most municipalities above 1.01 sit between 1.01 and 1.05, where the cost is
# a modest loss of effective sample size rather than an unreliable estimate.
# The default targets those genuinely above that. Override from the console
# with Sys.setenv(RHAT_THRESHOLD = 1.01) before run_stage().
RHAT_THRESHOLD  <- as.numeric(Sys.getenv("RHAT_THRESHOLD", "1.05"))

# Selection scans every monitored parameter, not the force of infection alone:
# a municipality can mix well in lambda and badly in an underreporting factor,
# and the convergence the supplement reports covers all four.
worst_rhat <- function(x)
  suppressWarnings(max(c(x$lambda$rhat, x$rho$rhat,
                         x$rho_hosp$rhat, x$rho_death$rhat), na.rm = TRUE))
# Overridable the same way, for a municipality that does not come down at the
# first setting: Sys.setenv(ITER_WARMUP = 3000, ADAPT_DELTA = 0.995).
ADAPT_DELTA     <- as.numeric(Sys.getenv("ADAPT_DELTA", "0.99"))
ITER_WARMUP     <- as.integer(Sys.getenv("ITER_WARMUP", "1000"))
N_CORES_PER_FIT <- 4
N_MUNI_PARALLEL <- 32

ANALYSES <- list(
  list(label  = "main",
       prior  = "results/prior_rho_idw.rds",
       sigma  = "results/idw_sigma.rds",
       full   = "results/chikv_national_full.rds",
       draws  = "results/chikv_national_draws.rds"),
  list(label  = "sens1 (surveillance capacity)",
       prior  = "results/prior_rho_surveil.rds",
       sigma  = "results/surveil_sigma.rds",
       full   = "results/chikv_national_full_surveil.rds",
       draws  = "results/chikv_national_draws_surveil.rds"),
  list(label  = "sens2 (eight capitals)",
       prior  = "results/prior_rho_idw_cohort8.rds",
       sigma  = "results/idw_sigma_cohort8.rds",
       full   = "results/chikv_national_full_cohort8.rds",
       draws  = "results/chikv_national_draws_cohort8.rds")
)

# ── Shared inputs, identical to the original fits ───────────────────

df_national <- load_df_gal()
df_severe   <- load_df_national()
pop_raw     <- readRDS(pop_path)

pop_national_age <- build_pop_national_age(pop_raw)
pop_2015         <- build_pop_muni_age(pop_raw)

age_mult <- build_age_multipliers(df_national, df_severe, pop_national_age)
q_vec <- age_mult$q; h_vec <- age_mult$h; d_vec <- age_mult$d

national_total_cases <- nrow(df_national)
national_total_hosp  <- df_severe %>% filter(hosp, year >= 2017) %>% nrow()
national_total_death <- df_severe %>% filter(death) %>% nrow()
w_hosp_national  <- national_total_cases / national_total_hosp
w_death_national <- national_total_cases / national_total_death

mod_national <- cmdstan_model("stan/national.stan", force_recompile = TRUE)

cat("Refitting municipalities with R-hat above", RHAT_THRESHOLD, "\n")
cat("adapt_delta =", ADAPT_DELTA, "| iter_warmup =", ITER_WARMUP, "\n\n")

cl <- makeCluster(N_MUNI_PARALLEL)
clusterEvalQ(cl, { library(tidyverse); library(cmdstanr) })

refit_one <- function(spec) {

  cat("\n", strrep("=", 66), "\n", spec$label, "\n", strrep("=", 66), "\n", sep = "")

  full  <- readRDS(spec$full)
  draws <- readRDS(spec$draws)

  rhat_before <- map_dbl(full, worst_rhat)
  target <- names(full)[rhat_before > RHAT_THRESHOLD]
  cat("Municipalities to refit:", length(target), "/", length(full),
      "| worst R-hat:", round(max(rhat_before), 3), "\n")
  if (length(target) == 0) return(invisible(NULL))

  prior_tbl     <- readRDS(spec$prior)
  sigma_tbl     <- readRDS(spec$sigma)
  stopifnot(all(c("case", "hosp", "death") %in% sigma_tbl$outcome))
  sigma_case  <- sigma_tbl$sigma[sigma_tbl$outcome == "case"]
  sigma_hosp  <- sigma_tbl$sigma[sigma_tbl$outcome == "hosp"]
  sigma_death <- sigma_tbl$sigma[sigma_tbl$outcome == "death"]

  clusterExport(cl, varlist = c(
    "fit_single_parallel", "build_stan_data",
    "mod_national", "df_national", "df_severe", "pop_2015", "prior_tbl",
    "years", "year_start", "T", "A_age",
    "age_breaks", "age_labels", "hosp_valid", "death_valid",
    "q_vec", "h_vec", "d_vec",
    "sigma_case", "sigma_hosp", "sigma_death",
    "w_hosp_national", "w_death_national",
    "N_CORES_PER_FIT",
    "summarise_fit", "agg_pred_summary",
    "extract_param_draws", "DRAW_PARAMS",
    "ADAPT_DELTA", "ITER_WARMUP"
  ), envir = environment())

  refits <- parLapply(cl, as.integer(target), function(mc) tryCatch(
    fit_single_parallel(mc, n_cores = N_CORES_PER_FIT,
                        adapt_delta = ADAPT_DELTA, iter_warmup = ITER_WARMUP),
    error = function(e) { cat("  Error for", mc, ":", e$message, "\n"); NULL }
  ))
  names(refits) <- target
  refits <- refits[!vapply(refits, is.null, logical(1))]
  cat("Refits returned:", length(refits), "/", length(target), "\n")

  split <- split_draws(refits)

  # Keep a refit only if it actually mixed better; a worse one is not an
  # improvement and the original stays.
  improved <- names(split$summaries)[
    map_dbl(split$summaries, worst_rhat) <
      rhat_before[names(split$summaries)]
  ]
  cat("Improved:", length(improved), "| kept original:",
      length(refits) - length(improved), "\n")

  full[improved]  <- split$summaries[improved]
  draws[improved] <- split$draws[improved]

  rhat_after <- map_dbl(full, worst_rhat)
  if (!isTRUE(all.equal(RHAT_THRESHOLD, 1.05)))
    cat(sprintf("R-hat above %.3f: %d -> %d\n", RHAT_THRESHOLD,
                sum(rhat_before > RHAT_THRESHOLD), sum(rhat_after > RHAT_THRESHOLD)))
  cat(sprintf("R-hat above 1.05 : %d -> %d\n",
              sum(rhat_before > 1.05), sum(rhat_after > 1.05)))
  cat(sprintf("R-hat above 1.10 : %d -> %d\n",
              sum(rhat_before > 1.10), sum(rhat_after > 1.10)))
  cat(sprintf("worst R-hat      : %.3f -> %.3f\n",
              max(rhat_before), max(rhat_after)))

  saveRDS(full,  spec$full)
  saveRDS(draws, spec$draws)
  cat("Updated", spec$full, "and", spec$draws, "\n")

  invisible(NULL)
}

walk(ANALYSES, refit_one)

stopCluster(cl)

# The merged file is a concatenation of the anchors and the main national fit,
# so it has to be rebuilt from the updated pieces.
results      <- readRDS("results/chikv_results.rds")
results_full <- readRDS("results/chikv_national_full.rds")
stopifnot(length(intersect(names(results), names(results_full))) == 0)
saveRDS(c(results, results_full), "results/chikv_merged_results.rds")

cat("\nRebuilt results/chikv_merged_results.rds\n")
cat("Re-run 31, 40, 41, 53, 54, 62, the comparisons and 90 to pick this up.\n")

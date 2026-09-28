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

results <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))
cat("Gold-standard municipalities (excluded from this fit):",
    length(fitted_muni_codes), "\n\n")

prior_tbl <- readRDS("results/prior_rho_idw.rds")
stopifnot(all(c("prior_rho_median", "prior_rho_hosp_median",
                "prior_rho_death_median") %in% names(prior_tbl)))
idw_sigma_tbl <- readRDS("results/idw_sigma.rds")
stopifnot(all(c("case", "hosp", "death") %in% idw_sigma_tbl$outcome))

sigma_case  <- idw_sigma_tbl$sigma[idw_sigma_tbl$outcome == "case"]
sigma_hosp  <- idw_sigma_tbl$sigma[idw_sigma_tbl$outcome == "hosp"]
sigma_death <- idw_sigma_tbl$sigma[idw_sigma_tbl$outcome == "death"]

cat("Prior table loaded:", nrow(prior_tbl), "municipalities\n")
cat("Sigma (case/hosp/death):", round(sigma_case, 3), "/",
    round(sigma_hosp, 3), "/", round(sigma_death, 3), "\n\n")

df_national <- load_df_gal()
df_severe   <- load_df_national()
pop_raw     <- readRDS(pop_path)

pop_national_age <- build_pop_national_age(pop_raw)
pop_2015         <- build_pop_muni_age(pop_raw)

age_mult <- build_age_multipliers(df_national, df_severe, pop_national_age)
q_vec <- age_mult$q
h_vec <- age_mult$h
d_vec <- age_mult$d

cat("q[a] reference age group (q=1):", age_labels[which.max(q_vec)], "\n")
cat("h[a] reference age group (h=1):", age_labels[which.max(h_vec)], "\n")
cat("d[a] reference age group (d=1):", age_labels[which.max(d_vec)], "\n\n")

muni_case_totals <- df_national %>%
  group_by(co_municipio) %>%
  summarise(total_cases = n(), total_hosp = sum(hosp),
            total_death = sum(death), .groups = "drop")

cat("Total municipalities with cases:", nrow(muni_case_totals), "\n\n")

national_total_cases <- nrow(df_national)
national_total_hosp  <- df_severe %>% filter(hosp, year >= 2017) %>% nrow()
national_total_death <- df_severe %>% filter(death) %>% nrow()

w_hosp_national  <- national_total_cases / national_total_hosp
w_death_national <- national_total_cases / national_total_death

cat("National totals — cases:", national_total_cases,
    "| hosp:", national_total_hosp,
    "| death:", national_total_death, "\n")
cat("w_hosp:", round(w_hosp_national, 2),
    "| w_death:", round(w_death_national, 2), "\n\n")

mod_national <- cmdstan_model("stan/national.stan",
                              force_recompile = TRUE)

eligible_munis_full <- muni_case_totals %>%
  filter(
    co_municipio %in% prior_tbl$co_municipio,
    co_municipio %in% pop_2015$co_municipio,
    !(co_municipio %in% fitted_muni_codes),
    total_cases >= 1
  ) %>%
  arrange(desc(total_cases))

cat("Eligible municipalities (excluding", length(fitted_muni_codes),
    "already fitted):", nrow(eligible_munis_full), "\n\n")

target_munis_full <- eligible_munis_full$co_municipio

N_CORES_PER_FIT <- 4
N_MUNI_PARALLEL <- 32

chunk_size <- N_MUNI_PARALLEL
n_chunks   <- ceiling(length(target_munis_full) / chunk_size)
dir.create("results", showWarnings = FALSE)
dir.create("results/chunks", showWarnings = FALSE)

cl <- makeCluster(N_MUNI_PARALLEL)

clusterEvalQ(cl, {
  library(tidyverse)
  library(cmdstanr)
})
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
  "extract_param_draws", "DRAW_PARAMS"
))

results_full <- list()
draws_full   <- list()

for (chunk_idx in seq_len(n_chunks)) {
  
  chunk_start <- (chunk_idx - 1) * chunk_size + 1
  chunk_end   <- min(chunk_idx * chunk_size, length(target_munis_full))
  chunk_munis <- target_munis_full[chunk_start:chunk_end]
  
  cat(sprintf("\n── Chunk %d / %d  (municipalities %d–%d) ──\n",
              chunk_idx, n_chunks, chunk_start, chunk_end))
  
  chunk_results <- parLapply(
    cl,
    chunk_munis,
    function(mc) tryCatch(
      fit_single_parallel(mc, n_cores = N_CORES_PER_FIT),
      error = function(e) {
        cat("  Unexpected error for", mc, ":", e$message, "\n")
        NULL
      }
    )
  )
  names(chunk_results) <- as.character(chunk_munis)
  chunk_results <- chunk_results[!sapply(chunk_results, is.null)]
  
  saveRDS(chunk_results,
          sprintf("results/chunks/chunk_%03d.rds", chunk_idx))
  cat(sprintf("  Saved chunk %d (%d fits)\n",
              chunk_idx, length(chunk_results)))
  
  chunk_split <- split_draws(chunk_results)
  results_full <- c(results_full, chunk_split$summaries)
  draws_full   <- c(draws_full, chunk_split$draws)
}

stopCluster(cl)

cat("\nSuccessful fits:", length(results_full), "/",
    length(target_munis_full), "\n")

# A fit that errors returns NULL and drops out silently. The count above shows
# that something is missing but not what, so the municipalities are named here.
failed <- setdiff(as.character(target_munis_full), names(results_full))
if (length(failed)) {
  cat("Fits that did not complete:", length(failed), "\n")
  print(muni_case_totals %>% filter(as.character(co_municipio) %in% failed))
} else {
  cat("No fit failures.\n")
}
cat("\n")

saveRDS(results_full, "results/chikv_national_full.rds")

cat("Full results saved to results/chikv_national_full.rds\n")

saveRDS(draws_full, "results/chikv_national_draws.rds")
cat("Parameter draws saved to results/chikv_national_draws.rds\n")
cat("  ", length(draws_full), "municipalities,",
    round(file.size("results/chikv_national_draws.rds") / 1024^2), "MB\n")
cat("   draws per municipality:", draws_count_summary(draws_full), "\n")
short <- draws_counts(draws_full)
if (length(unique(short)) > 1)
  cat("   ", sum(short < max(short)), "municipalities lost at least one chain;",
      "41_aggregate_susceptible.R resamples them to a common count\n")

results_merged <- c(results, results_full)

overlap <- intersect(names(results), names(results_full))
cat("Overlap check (should be 0):", length(overlap), "\n")

cat("results_merged total municipalities:", length(results_merged), "\n")
cat("  - gold-standard:", length(results), "\n")
cat("  - national:", length(results_full), "\n\n")

saveRDS(results_merged, "results/chikv_merged_results.rds")
cat("Merged results saved to results/chikv_merged_results.rds\n")

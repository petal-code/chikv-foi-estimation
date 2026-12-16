# Execution order for the whole analysis.
#
# Each script is launched in its own R process so that the "runs from a clean
# session" property of scripts/ is preserved. Nothing is sourced into this one.
#
# From the R console:
#
#   source("run_all.R")               # print the plan, run nothing
#   run_stage("descriptive")          # the five descriptive scripts
#   run_stage("main")                 # 10 -> 11 -> 12 -> 20 -> 30 -> 31 -> 40 -> 41
#   run_stage("sens1"); run_stage("sens2"); run_stage("compare")
#   run_stage("numbers")              # extract every number the draft quotes
#   run_stage("fast")                 # every figure and export, no sampling
#   run_stage("all")                  # everything
#   run_stage("20_prior_idw")         # one script, matched by name
#   show_plan()                       # print the plan again
#
# The same names work from a shell, e.g. Rscript run_all.R descriptive
#
# Cost levels:
#   fast   re-derives figures and CSVs from saved results; safe to repeat
#   prior  rewrites results/prior_rho_*.rds and results/*_sigma.rds, which the
#          completed national fits were run against — re-running one desynchronises
#          the fit from its prior unless the new output is verified identical
#   fit    re-runs sampling; hours

PIPELINE <- tibble::tribble(
  ~stage,        ~script,                           ~cost,
  "descriptive", "01_describe_cases.R",             "fast",
  "descriptive", "02_describe_severity.R",          "fast",
  "descriptive", "03_describe_population.R",        "fast",
  "descriptive", "04_describe_serology.R",          "fast",
  "descriptive", "05_describe_data_availability.R", "fast",

  "main",        "10_fit_anchor.R",                 "fit",
  "main",        "11_vis_anchor.R",                 "fast",
  "main",        "12_vis_anchor_ratios.R",          "fast",
  "main",        "20_prior_idw.R",                  "prior",
  "main",        "30_fit_national.R",               "fit",
  "main",        "32_refit_unconverged.R",          "fit",
  "main",        "31_vis_national.R",               "fast",
  "main",        "40_export_susceptible.R",         "fast",
  "main",        "41_aggregate_susceptible.R",      "fast",
  "main",        "42_figure_main.R",                "fast",
  "main",        "43_figure_schematic_maps.R",      "fast",

  "sens1",       "50_sens1_prior.R",                "prior",
  "sens1",       "51_sens1_sigma.R",                "prior",
  "sens1",       "52_sens1_fit.R",                  "fit",
  "sens1",       "53_sens1_vis.R",                  "fast",
  "sens1",       "54_sens1_export.R",               "fast",

  "sens2",       "60_sens2_prior.R",                "prior",
  "sens2",       "61_sens2_fit.R",                  "fit",
  "sens2",       "63_sens2_vis.R",                  "fast",
  "sens2",       "62_sens2_export.R",               "fast",

  "compare",     "70_compare_sens1.R",              "fast",
  "compare",     "71_compare_sens2.R",              "fast",
  "compare",     "72_compare_sens2_anchors.R",      "fast",

  "diagnostic",  "80_diag_hospitalisation.R",       "fast",

  "numbers",     "90_manuscript_numbers.R",         "fast",
  "numbers",     "91_validate_results.R",           "fast"
)

# 10_fit_anchor.R must precede 20_prior_idw.R, which must precede 30_fit_national.R
# and both sensitivity fits: every stage reads the previous stage's saved output.

select_steps <- function(what) {
  if (what == "all")  return(PIPELINE)
  if (what %in% c("fast", "prior", "fit")) return(PIPELINE[PIPELINE$cost == what, ])
  if (what %in% PIPELINE$stage) return(PIPELINE[PIPELINE$stage == what, ])
  hit <- PIPELINE[grepl(what, PIPELINE$script, fixed = TRUE), ]
  if (nrow(hit) == 0) stop("No stage or script matching: ", what)
  hit
}

run_stage <- function(what) {
  steps   <- select_steps(what)
  rscript <- file.path(R.home("bin"),
                       if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  if (!file.exists(rscript)) stop("Rscript not found at ", rscript)
  cat("Running", nrow(steps), "script(s) for", shQuote(what), "\n")
  for (i in seq_len(nrow(steps))) {
    f <- file.path("scripts", steps$script[i])
    cat("\n", strrep("=", 66), "\n", f, "  [", steps$cost[i], "]\n",
        strrep("=", 66), "\n", sep = "")
    t0 <- Sys.time()
    status <- system2(rscript, c("--vanilla", shQuote(f)))
    elapsed <- round(difftime(Sys.time(), t0, units = "mins"), 1)
    if (status != 0) stop(f, " exited with status ", status)
    cat("-- done in ", elapsed, " min\n", sep = "")
  }
  invisible(steps)
}

show_plan <- function() {
  cat("Execution order (nothing run — call run_stage(\"<name>\") to execute):\n\n")
  for (s in unique(PIPELINE$stage)) {
    cat(" ", s, "\n")
    sub <- PIPELINE[PIPELINE$stage == s, ]
    for (i in seq_len(nrow(sub)))
      cat(sprintf("      %-34s %s\n", sub$script[i],
                  switch(sub$cost[i], fit = "hours", prior = "rewrites a fit input", "")))
  }
  cat("\n  fast = figures/exports only | prior = rewrites a fit input | fit = re-runs sampling\n")
  cat("  e.g. run_stage(\"descriptive\")\n")
  invisible(PIPELINE)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) run_stage(args[1]) else show_plan()

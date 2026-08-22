# Execution order for the whole analysis.
#
# Each script is launched in its own R process so that the "runs from a clean
# session" property of scripts/ is preserved. Nothing is sourced into this one.
#
#   Rscript run_all.R                 # print the plan, run nothing
#   Rscript run_all.R fast            # figures and exports only — reads results/, writes nothing a fit depends on
#   Rscript run_all.R prior           # regenerate the prior tables (see the warning below)
#   Rscript run_all.R main            # descriptive + main pipeline, refits included
#   Rscript run_all.R all             # everything
#   Rscript run_all.R 20_prior_idw    # one script by name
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
  "main",        "31_vis_national.R",               "fast",
  "main",        "40_export_susceptible.R",         "fast",

  "sens1",       "50_sens1_prior.R",                "prior",
  "sens1",       "51_sens1_sigma.R",                "prior",
  "sens1",       "52_sens1_fit.R",                  "fit",
  "sens1",       "53_sens1_vis.R",                  "fast",
  "sens1",       "54_sens1_export.R",               "fast",

  "sens2",       "60_sens2_prior.R",                "prior",
  "sens2",       "61_sens2_fit.R",                  "fit",
  "sens2",       "62_sens2_export.R",               "fast",

  "compare",     "70_compare_sens1.R",              "fast",
  "compare",     "71_compare_sens2.R",              "fast",
  "compare",     "72_compare_sens2_anchors.R",      "fast",

  "diagnostic",  "80_diag_hospitalisation.R",       "fast"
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

run_steps <- function(steps) {
  rscript <- file.path(R.home("bin"), "Rscript")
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
}

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  cat("Execution order (nothing run — pass a stage name to execute):\n\n")
  for (s in unique(PIPELINE$stage)) {
    cat(" ", s, "\n")
    sub <- PIPELINE[PIPELINE$stage == s, ]
    for (i in seq_len(nrow(sub)))
      cat(sprintf("      %-34s %s\n", sub$script[i],
                  switch(sub$cost[i], fit = "hours", prior = "rewrites a fit input", "")))
  }
  cat("\n  fast = figures/exports only | prior = rewrites a fit input | fit = re-runs sampling\n")
} else {
  run_steps(select_steps(args[1]))
}

#!/usr/bin/env Rscript
# Build the supplementary tables from a dated extract in manuscript/numbers/.
#
# Usage: Rscript manuscript/build_tables.R <extract_dir> <out.html>
#    or: source this file and call build_tables(<extract_dir>, <out.html>)
#
# Tables are rendered from the extract rather than typed, so re-running
# 90_manuscript_numbers.R and this script keeps them in step with the fits.

# Transcribed from the four-parameter R-hat check run on 2026-09-29 against the
# same results/ as the 2026-09-28 extract. 90_manuscript_numbers.R records the
# force of infection only, so these cannot yet be read from the extract.
LABEL <- c(
  "main (distance IDW, 16 anchors)"        = "Distance weighting (main analysis)",
  "sens1 (surveillance index, 16 anchors)" = "Surveillance capacity",
  "sens2 (distance IDW, 8 anchors)"        = "Distance weighting, eight capitals",
  "main"                                   = "Distance weighting (main analysis)",
  "sens1 (surveillance capacity)"          = "Surveillance capacity",
  "sens2 (eight capitals)"                 = "Distance weighting, eight capitals",
  "main vs sens1 (final seroprevalence)"   = "Main analysis vs surveillance capacity",
  "main vs sens2 (final seroprevalence)"   = "Main analysis vs eight capitals",
  "sens1 vs sens2 (final seroprevalence)"  = "Surveillance capacity vs eight capitals"
)

relabel <- function(x) ifelse(x %in% names(LABEL), LABEL[x], x)

read_extract <- function(d, name)
  utils::read.csv(file.path(d, name), check.names = FALSE,
                  colClasses = "character", fileEncoding = "UTF-8")

# Significant digits, printed with the decimals that implies.
sig <- function(x, n = 3) {
  vapply(as.numeric(x), function(v) {
    if (is.na(v) || v == 0) return(if (is.na(v)) "" else "0")
    formatC(v, format = "f", digits = max(0, n - 1 - floor(log10(abs(v)))))
  }, character(1))
}
num <- function(x, dec = 0) formatC(as.numeric(x), format = "f", digits = dec, big.mark = ",")
pct <- function(x, dec = 1) formatC(as.numeric(x) * 100, format = "f", digits = dec)
mil <- function(x, dec = 1) formatC(as.numeric(x) / 1e6, format = "f", digits = dec)
dp  <- function(x, dec = 3) formatC(as.numeric(x), format = "f", digits = dec)

html_table <- function(caption, headers, rows) {
  cells <- function(tag, v) paste0("<", tag, ">", v, "</", tag, ">", collapse = "")
  paste(c(
    paste0("<p><b>", caption, "</b></p>"),
    '<table border="1" cellspacing="0" cellpadding="4">',
    paste0("<tr>", cells("th", headers), "</tr>"),
    vapply(rows, function(r) paste0("<tr>", cells("td", r), "</tr>"), character(1)),
    "</table>"
  ), collapse = "\n")
}

# A data frame to the list-of-character-vectors html_table expects.
as_rows <- function(df) lapply(seq_len(nrow(df)), function(i) unlist(df[i, ], use.names = FALSE))

build <- function(d) {
  S <- character(0)

  # Anchors are listed by IBGE code, which groups them by state
  a <- read_extract(d, "stage1_anchors.csv")
  a <- a[order(as.numeric(a$co_municipio)), ]
  S <- c(S, html_table(
    paste("Table S1. Estimated parameters for the 16 municipalities with measured",
          "seroprevalence, 2015 to 2025. Underreporting factors are defined at the",
          "age group where the national age-specific relative risk profile equals",
          "one, and are constant over the period for hospitalization and death.",
          "R-hat is the largest potential scale reduction factor across the",
          "monitored parameters."),
    c("Municipality", "IBGE code",
      "Case underreporting factor", "Hospitalization underreporting factor",
      "Death underreporting factor", "Mean force of infection",
      "Seroprevalence at end of 2025 (%)", "R-hat"),
    as_rows(data.frame(
      a$Municipality, a$co_municipio,
      sig(a$rho_case), sig(a$rho_hosp), sig(a$rho_death),
      sig(a$foi_mean), pct(a$sero_final), dp(a$max_rhat)))))

  t <- read_extract(d, "stage1_reporting_ratios.csv")
  t <- t[order(as.numeric(t$co_municipio)), ]
  ci <- function(k) paste0(sig(t[[paste0(k, "_mean")]]), " (",
                           sig(t[[paste0(k, "_q2.5")]]), "\u2013",
                           sig(t[[paste0(k, "_q97.5")]]), ")")
  S <- c(S, html_table(
    paste("Table S2. Estimated ratios of underreporting factor between outcomes",
          "in the 16 municipalities with measured seroprevalence. Numerator and",
          "denominator are paired within the same posterior draw. Values are",
          "posterior means with 95% credible intervals."),
    c("Municipality", "Case / hospitalization", "Case / death",
      "Hospitalization / death"),
    as_rows(data.frame(t$Municipality, ci("ratio_case_hosp"),
                       ci("ratio_case_death"), ci("ratio_hosp_death")))))

  l <- read_extract(d, "stage2_loo_and_sigma.csv")
  S <- c(S, html_table(
    paste("Table S3. Prior scale for the underreporting factors, by",
          "extrapolation method. Each value is the standard deviation on the log",
          "scale, estimated by leave-one-out cross-validation across the",
          "municipalities with measured seroprevalence rather than assumed."),
    c("Extrapolation", "Prior SD, case", "Prior SD, hospitalization",
      "Prior SD, death"),
    as_rows(data.frame(relabel(l$analysis), dp(l$sigma_case),
                       dp(l$sigma_hosp), dp(l$sigma_death)))))

  p <- read_extract(d, "stage2_prior_ranges.csv")
  S <- c(S, html_table(
    paste("Table S4. Range of interpolated prior medians across municipalities,",
          "by extrapolation method."),
    c("Extrapolation", "Municipalities", "Case underreporting factor",
      "Hospitalization underreporting factor", "Death underreporting factor"),
    as_rows(data.frame(
      relabel(p$analysis), num(p$n_muni),
      paste0(sig(p$case_lo),  "\u2013", sig(p$case_hi)),
      paste0(sig(p$hosp_lo),  "\u2013", sig(p$hosp_hi)),
      paste0(sig(p$death_lo), "\u2013", sig(p$death_hi))))))

  # Convergence comes from the extract, not from constants held here: a
  # hardcoded figure survives a refit and goes stale without saying so.
  cv <- read_extract(d, "convergence.csv")
  rownames(cv) <- cv$model
  order_rows <- list(
    c("anchors", "Municipalities with measured seroprevalence"),
    c("main",    "National fit, main analysis"),
    c("sens1",   "National fit, surveillance capacity"),
    c("sens2",   "National fit, eight capitals"))
  wanted <- vapply(order_rows, function(o) o[1], character(1))
  missing_models <- setdiff(wanted, cv$model)
  if (length(missing_models) > 0)
    stop("convergence.csv is missing ", paste(missing_models, collapse = ", "),
         " - re-run scripts/90_manuscript_numbers.R for this extract")
  S <- c(S, html_table(
    paste("Table S5. Convergence of the fitted models. R-hat is the largest",
          "potential scale reduction factor across the four monitored parameters,",
          "the annual force of infection and the three underreporting factors.",
          "Nine municipalities have no surveillance capacity index and are not",
          "fitted under that extrapolation."),
    c("Model", "Municipalities", "Maximum R-hat", "R-hat above 1.01",
      "R-hat above 1.05", "Municipalities with any divergent transition"),
    lapply(order_rows, function(o) {
      r <- cv[o[1], ]
      c(o[2], num(r$n), dp(r$all_max), num(r$all_01), num(r$all_05), num(r$div))
    })))

  # S6 and S7 are built only when 41_aggregate_susceptible.R's state and
  # region exports have been copied into the extract directory. Column names
  # are matched by candidate so a rename upstream does not silently drop them.
  pick <- function(row, cands) {
    for (c in cands) if (!is.null(row[[c]]) && !row[[c]] %in% c("", "NA")) return(row[[c]])
    NULL
  }
  specs <- list(
    list(tag = "state", key = "state", cap = paste(
      "Table S6. Estimated CHIKV susceptible population at the end of 2025",
      "by state, under the main analysis and the two sensitivity analyses.",
      "Credible intervals are obtained by summing the municipality-level bounds.")),
    list(tag = "region", key = "region", cap = paste(
      "Table S7. Estimated CHIKV susceptible population at the end of 2025",
      "by geographic region, under the main analysis and the two sensitivity",
      "analyses. Credible intervals are obtained by summing the",
      "municipality-level bounds.")))
  variants <- list(c("", "Main analysis"),
                   c("_surveil", "Surveillance capacity"),
                   c("_cohort8", "Eight capitals"))

  for (sp in specs) {
    rows <- list()
    for (v in variants) {
      f <- sprintf("susceptible_population_%s%s.csv", sp$tag, v[1])
      if (!file.exists(file.path(d, f))) next
      tb <- read_extract(d, f)
      for (i in seq_len(nrow(tb))) {
        r    <- as.list(tb[i, ])
        mean <- pick(r, c("mean", "susceptible_total"))
        lo   <- pick(r, c("q2.5_summed", "q2.5", "susceptible_lo"))
        hi   <- pick(r, c("q97.5_summed", "q97.5", "susceptible_hi"))
        pop  <- pick(r, c("population_2015"))
        if (is.null(mean) || is.null(pop)) next
        n_mun <- pick(r, c("n_municipalities")); if (is.null(n_mun)) n_mun <- 0
        row <- c(v[2],
                 if (is.null(r[[sp$key]])) "" else r[[sp$key]],
                 if (is.null(r[["region"]])) "" else r[["region"]],
                 num(n_mun), mil(pop),
                 if (!is.null(lo) && !is.null(hi))
                   paste0(mil(mean), " (", mil(lo), "\u2013", mil(hi), ")")
                 else mil(mean),
                 formatC(as.numeric(mean) / as.numeric(pop) * 100, format = "f", digits = 1))
        rows[[length(rows) + 1]] <- row
      }
    }
    if (!length(rows)) next
    hdr <- c("Analysis", if (sp$tag == "state") "State" else "Region")
    if (sp$tag == "state") hdr <- c(hdr, "Region")
    hdr <- c(hdr, "Municipalities", "2015 population (millions)",
             "Susceptible population, millions (95% CrI)", "Susceptible (%)")
    if (sp$tag == "region") rows <- lapply(rows, function(r) r[-3])
    S <- c(S, html_table(sp$cap, hdr, rows))
  }

  n <- read_extract(d, "national_susceptible.csv")
  S <- c(S, html_table(
    paste("Table S8. Estimated national CHIKV susceptible population at the end",
          "of 2025 under the main analysis and the two sensitivity analyses.",
          "Credible intervals are obtained by summing the municipality-level",
          "bounds."),
    c("Analysis", "Municipalities", "Municipalities fitted",
      "2015 population (millions)", "Susceptible population, millions (95% CrI)",
      "Susceptible (%)", "Seroprevalence (%)"),
    as_rows(data.frame(
      relabel(n$analysis), num(n$n_municipalities), num(n$n_fitted),
      mil(n$population_2015),
      paste0(mil(n$mean), " (", mil(n[["q2.5_summed"]]), "\u2013",
             mil(n[["q97.5_summed"]]), ")"),
      formatC(as.numeric(n$susceptible_pct), format = "f", digits = 1),
      formatC(100 - as.numeric(n$susceptible_pct), format = "f", digits = 1)))))

  m <- read_extract(d, "method_agreement.csv")
  S <- c(S, html_table(
    paste("Table S9. Agreement between the main analysis and the sensitivity",
          "analyses at the municipal level, for seroprevalence at the end of 2025."),
    c("Comparison", "Municipalities", "Spearman's rank correlation",
      "Pearson correlation", "Median difference (percentage points)"),
    as_rows(data.frame(
      relabel(m$comparison), num(m$n), dp(m$spearman_rho), dp(m$pearson_r),
      formatC(as.numeric(m$median_diff) * 100, format = "f", digits = 2)))))

  S
}

build_tables <- function(d, out) {
  head <- paste0(
    '<html><head><meta charset="utf-8"><style>\n',
    'body { font-family: "Times New Roman", serif; font-size: 10pt; }\n',
    'table { border-collapse: collapse; }\n',
    'th, td { font-size: 9pt; }\n',
    '.note { color: #7f0000; }\n',
    '</style></head><body>\n\n',
    '<h1>Supplementary tables</h1>\n\n',
    '<p><i>Built from the extract in ', d, ' by ',
    'manuscript/build_tables.R. Point estimates are posterior means.',
    '</i></p>\n\n<hr>\n\n')
  body <- paste(build(d), collapse = "\n\n<hr>\n\n")
  tail <- paste0(
    '\n\n<hr>\n\n<h1 class="note">NOTES FOR THE AUTHOR ',
    '(not for submission)</h1>\n\n',
    '<p class="note"><b>Municipality-level results are supplied as data ',
    'files, not as numbered tables.</b> results/susceptible_population_municipality*.csv and ',
    'results/municipality_threshold_probabilities*.csv are 5,570 rows each and ship alongside the supplement.</p>\n\n',
    '</body></html>\n')
  con <- file(out, open = "wt", encoding = "UTF-8")
  writeLines(paste0(head, body, tail), con, useBytes = FALSE)
  close(con)
  cat("wrote", out, "\n")
}

# Runs on source() as well as under Rscript, like every other script here.
# With no arguments it takes the newest extract, which is the one a rebuild
# almost always means.
newest_extract <- function() {
  dirs <- sort(list.dirs("manuscript/numbers", recursive = FALSE,
                         full.names = TRUE))
  if (length(dirs) == 0)
    stop("no extract under manuscript/numbers; run scripts/90_manuscript_numbers.R")
  dirs[length(dirs)]
}

args <- commandArgs(trailingOnly = TRUE)
build_tables(
  if (length(args) >= 1) args[1] else newest_extract(),
  if (length(args) >= 2) args[2] else "manuscript/supplementary_tables.html"
)

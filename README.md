# CHIKV Brazil — municipal susceptibility reconstruction

Bayesian serocatalytic modelling of chikungunya virus transmission across all 5,570
Brazilian municipalities, 2015–2025. Estimates annual force of infection, outcome-specific
reporting probabilities, population seroprevalence, and the remaining susceptible
population.

Read `CLAUDE.md` before changing anything. It records the data contracts, model
specification, and settled conventions that must not drift.

## Repository layout

```
R/           shared modules, sourced by the scripts
stan/        the two Stan models
scripts/     numbered analysis scripts, executed in order (see below)
data/        inputs — gitignored, not reproducible except the SINAN download
results/     fitted objects and exported tables — gitignored
figures/     PNG/GIF output — gitignored
numbers/     date-stamped extracts of the quantities the results report
```

`numbers/` is committed — it is small and it is what makes a reported figure
traceable to one run. `data/`, `results/` and `figures/` are ignored, along with
everything cmdstanr builds beside `stan/*.stan`. `data/cohort/` holds
individual-level blood-donor serology and must never be committed.

## Shared modules

Each script is still runnable from a clean session; it sources what it needs
after its `library()` calls.

| File | Contents |
|---|---|
| `R/constants.R` | years, age bands, the SINAN age decoder, the state/region tables, colours, municipality tables |
| `R/plotting.R` | map themes, `make_uf_strip`, `make_prior_dist_plot`, the seroprevalence and susceptible-population bins |
| `R/data_gal.R` | GAL laboratory extract → the case channel |
| `R/data_sinan.R` | SINAN load and parse → hospitalisations and deaths |
| `R/data_population.R` | DataSUS population by municipality, nationally, and in total |
| `R/age_multipliers.R` | the national age profiles `q[a]`, `h[a]`, `d[a]` |
| `R/stan_data.R` | `build_stan_data` for the national fit |
| `R/fit_national.R` | `fit_single_parallel`, one municipality on a cluster worker |
| `R/draws.R` | posterior parameter draws and draw-level aggregation |
| `R/supplementary.R` | the supplementary-figure registry and `save_supp()` |

## Inputs versus derived artefacts

| Artefact | Origin |
|---|---|
| `data/bd_CHIKV_cases_2014-2025 assigned week.RData` | input, GAL laboratory extract from the collaborators |
| `data/case/df_raw_SINAN_CHIKV_2013_2025.rds` | input, `microdatasus::fetch_datasus()` |
| `data/pop/pop_all_raw_datasus.rds` | input, DataSUS |
| `data/geo/muni_geo_2020.rds` | input, pre-downloaded municipal geometry |
| `data/cohort/*.RData` | input, blood-donor serosurveys |
| `data/ref_serodata.csv` | input, published serosurveys |
| `data/Median index of relative surveillance capacity by municipality.xlsx` | input, published source |
| `stan/anchor.stan`, `stan/national.stan` | source — compiled by the fit scripts |
| `results/*.rds`, `results/*.csv` | derived |
| `figures/**` | derived |

Every script runs from a clean R session and assumes nothing about session state.

## Running it

`run_all.R` documents the order and launches each script in its own R process,
so the "runs from a clean session" property is preserved.

From the R console:

```r
source("run_all.R")          # print the plan, run nothing
run_stage("descriptive")     # the five descriptive scripts
run_stage("main")            # main pipeline including refits
run_stage("fast")            # every figure and export, no sampling
run_stage("numbers")         # extract every reported quantity
run_stage("all")             # everything
run_stage("20_prior_idw")    # one script, matched by name
```

The same names work from a shell: `Rscript run_all.R descriptive`.

Steps are graded `fast` (re-derives figures and CSVs from saved results),
`prior` (rewrites the prior tables the completed fits were run against) and
`fit` (re-runs sampling, hours).

## Execution order

### Descriptive

| Script | Reads | Writes |
|---|---|---|
| `01_describe_cases.R` | GAL, population, geometry | `figures/case_*.png` |
| `02_describe_severity.R` | SINAN | `figures/severe_*.png` |
| `03_describe_population.R` | population, geometry | `figures/pop_*.png` |
| `04_describe_serology.R` | blood-donor serology | `figures/sero_7cohorts.png` |
| `05_describe_data_availability.R` | GAL, geometry | `figures/data_availble_map.png` |

Independent of the model; runnable at any time.

### Stage 1 — anchor municipality fit

| Script | Reads | Writes |
|---|---|---|
| `10_fit_anchor.R` | GAL, SINAN, population, all serology, `stan/anchor.stan` | `results/chikv_results.rds` |
| `11_vis_anchor.R` | `chikv_results.rds`, serology | `figures/C2/*` |
| `12_vis_anchor_ratios.R` | `chikv_results.rds` | `figures/C2/ratio_*.png` |

Age-structured serocatalytic model fitted jointly to cases, hospitalisations, deaths and
serology, one municipality at a time, for municipalities with measured seroprevalence.
4 chains x (500 warmup + 500 sampling), municipalities fitted sequentially. Hours.

`12_vis_anchor_ratios.R` requires the `uf_ratio` element, which only
`10_fit_anchor.R` produces — an older Stage 1 script did not.

### Stage 2 — extrapolation of reporting probabilities (main)

| Script | Reads | Writes |
|---|---|---|
| `20_prior_idw.R` | `chikv_results.rds`, geometry | `results/prior_rho_idw.rds`, `results/idw_sigma.rds`, `figures/C2ext/*` |

Inverse distance weighting on projected centroids (EPSG:5880), `w = d^-2`, distance
floored at 100 m, interpolated value used directly as `mu = log(median)`. Sigma is
estimated by leave-one-out across anchors plus a within-municipality component for the
case channel, and is read from the RDS by Stage 3 — it is not hard-coded anywhere.

### Stage 3 — national fit (main)

| Script | Reads | Writes |
|---|---|---|
| `30_fit_national.R` | GAL, SINAN, population, `prior_rho_idw.rds`, `idw_sigma.rds`, `stan/national.stan` | `results/chunks/`, `results/chikv_national_full.rds`, `results/chikv_merged_results.rds` |
| `31_vis_national.R` | `chikv_national_full.rds`, `chikv_results.rds`, `prior_rho_idw.rds`, geometry | `figures/C3/*` |
| `40_export_susceptible.R` | `chikv_results.rds`, `chikv_national_full.rds`, population, geometry | `results/susceptible_population_municipality.csv` |
| `41_aggregate_susceptible.R` | `chikv_anchor_draws.rds`, the three national draw files, population | `results/susceptible_population_{state,region,national}*.csv`, `results/municipality_threshold_probabilities*.csv` |
| `42_figure_main.R` | the municipality, state and threshold CSVs, geometry | `figures/main/figure_main_susceptible.{png,pdf}` and its four panels |
| `43_figure_schematic_maps.R` | GAL, SINAN, population, the municipality CSV, geometry | `figures/schematic/map_*.png` |

Every municipality with at least one confirmed case, excluding the anchors, fitted
independently. `makeCluster(32)`, chunked saving to `results/chunks/` so an interrupted
run resumes. Long — plan for many hours.

The fits also save the posterior draws of `lambda`, `rho`, `rho_hosp` and `rho_death`
to `results/chikv_*_draws*.rds`, separately from the summary files so that the
summaries keep the shape the figure scripts expect. `41_aggregate_susceptible.R`
reads them to produce every total that is summed over municipalities — state,
region and national susceptible population — with intervals taken from the summed
draws rather than by adding per-municipality quantiles. It also writes the
posterior probability that each municipality exceeds each seroprevalence bin and
the 50% susceptibility threshold.

### Sensitivity 1 — surveillance capacity prior

| Script | Reads | Writes |
|---|---|---|
| `50_sens1_prior.R` | `chikv_results.rds`, surveillance index, geometry | `results/prior_rho_surveil.rds`, `figures/C2ext_surveil/*` |
| `51_sens1_sigma.R` | `chikv_results.rds`, surveillance index | `results/surveil_sigma.rds` |
| `52_sens1_fit.R` | GAL, SINAN, population, `prior_rho_surveil.rds`, `surveil_sigma.rds`, `stan/national.stan` | `results/chunks_surveil/`, `results/chikv_national_full_surveil.rds` |
| `53_sens1_vis.R` | `chikv_national_full_surveil.rds`, geometry | `figures/C3_surveil/*` |
| `54_sens1_export.R` | `chikv_results.rds`, `chikv_national_full_surveil.rds`, population, geometry | `results/susceptible_population_municipality_surveil.csv` |

Prior median is the anchor mean scaled by the municipality's surveillance index relative
to the anchor mean index.

### Sensitivity 2 — eight blood-donor capitals only

| Script | Reads | Writes |
|---|---|---|
| `60_sens2_prior.R` | `chikv_results.rds`, geometry | `results/prior_rho_idw_cohort8.rds`, `results/idw_sigma_cohort8.rds`, `figures/C2ext_cohort8/*` |
| `61_sens2_fit.R` | GAL, SINAN, population, `prior_rho_idw_cohort8.rds`, `idw_sigma_cohort8.rds`, `stan/national.stan` | `results/chunks_cohort8/`, `results/chikv_national_full_cohort8.rds` |
| `63_sens2_vis.R` | `chikv_national_full_cohort8.rds`, `prior_rho_idw_cohort8.rds`, geometry | `figures/C3_cohort8/*` |
| `62_sens2_export.R` | `chikv_results.rds`, `chikv_national_full_cohort8.rds`, population, geometry | `results/susceptible_population_municipality_cohort8.csv` |

Anchor set restricted to `310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340`.
Yields systematically lower seroprevalence and higher susceptible population than the main
analysis; not an equally valid alternative.

### Comparison

| Script | Reads | Writes |
|---|---|---|
| `70_compare_sens1.R` | `chikv_national_full.rds`, `chikv_national_full_surveil.rds` | `figures/C3_compare/*` |
| `71_compare_sens2.R` | `chikv_national_full.rds`, `chikv_national_full_cohort8.rds` | `figures/C3_compare_cohort8/*` |
| `72_compare_sens2_anchors.R` | `chikv_results.rds`, `chikv_national_full_cohort8.rds` | `figures/C3_compare_cohort8/*_direct_vs_extrap.png` |

### Diagnostics

| Script | Reads | Writes |
|---|---|---|
| `80_diag_hospitalisation.R` | SINAN, population | `figures/hosp_*.png` |

### Reported numbers

| Script | Reads | Writes |
|---|---|---|
| `90_manuscript_numbers.R` | every `results/*.rds` and the three CSVs | `numbers/<date>/` |
| `91_validate_results.R` | every `results/*.rds`, the CSVs, the newest extract | `results/validation_report.txt`, `results/rhat_all_parameters.csv` |

`90` reads saved results only — nothing is refitted. It prints a structured log
and writes the same tables as CSV under a date-stamped directory, so a reported
quantity can be traced back to one run. Every number reported anywhere should
come from here rather than from a one-off console command. `91` re-derives the
exported tables from the saved draws and fails if the two disagree.

## Environment

Windows, 64 physical cores. R with `cmdstanr` (not `rstan`). Parallelism uses
`parallel::makeCluster()` + `parLapply()`; `mclapply()` does not fork on Windows.
Everything a worker needs must be listed in `clusterExport()`.

Packages actually loaded by `scripts/`: `tidyverse`, `scales`, `sf`, `viridis`,
`cmdstanr`, `lubridate`, `parallel`, `readxl`, `fields`, `ggpubr`, `gganimate`,
`gifski`, `patchwork`, `broom`. `microdatasus` is needed only for the SINAN
download, which is not yet scripted here.

Every script reads municipal geometry from `data/geo/muni_geo_2020.rds`; none calls
`geobr::read_municipality()`, which fails on this machine.

## Conventions enforced in the figure code

Point estimates are posterior means in the calibration scatters, the strip plots and
the maps, consistently across the main analysis and both sensitivity variants.
`prior_rho_median` and the local `prior_median` column are the log-normal prior median
and are unrelated to that choice.

Seroprevalence maps — annual panels, final year and the animation — use the six
bins in `sero_breaks` / `sero_labels`: 0%, >0–15%, 15–30%, 30–45%, 45–60%, ≥60%,
with zero drawn white as its own category. The susceptible-population map uses
the five bins in `susc_breaks` / `susc_labels`: <5K, 5K–10K, 10K–20K, 20K–50K,
≥50K. FOI maps stay continuous on a log10 scale. Annual panels are a single
`facet_wrap(~ year)` object, never separate plots combined with
`patchwork::wrap_plots()`.

All figures are saved at 500 dpi and visualisation scripts do not `print()` ggplot
objects.

`90_manuscript_numbers.R` follows the same split and says so in its output:
force of infection and seroprevalence are posterior means, matching the CSVs;
reporting probabilities are posterior medians, because the median is what the
extrapolation prior interpolates.

## Not yet in the repository

- `00_download_sinan.R` — the SINAN download step.
- `exploratory/` — the temperature, spatial-lag and wave-front analyses.

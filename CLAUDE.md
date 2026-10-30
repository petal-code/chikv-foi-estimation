# CHIKV Brazil — municipal susceptibility reconstruction

Bayesian serocatalytic modelling of chikungunya virus (CHIKV) transmission across all
5,570 Brazilian municipalities, 2015–2025. Estimates force of infection, outcome-specific
reporting probabilities, population seroprevalence, and the remaining susceptible
population. Output feeds a manuscript currently in preparation with external collaborators.

Read this whole file before touching anything. The analysis is already producing results
that collaborators have consumed downstream — **correctness and reproducibility matter more
than elegance.**

---

## 1. Current state

The project works but lives as a set of loose, mutually duplicated R scripts in the working
directory. Every script is written to be runnable from a clean R session, which was a
deliberate choice, but the cost is that municipality lookup tables, SINAN parsing, serology
parsing, plotting themes and colour schemes are copy-pasted across roughly a dozen files.
When one of them changes, the others silently drift.

The immediate job is to bring this under version control and remove the duplication
**without changing a single number**.

### Environment

- Windows, 64 physical cores
- R with `cmdstanr` (not `rstan`)
- Parallelism must use `parallel::makeCluster()` + `parLapply()`. `mclapply()` does not fork
  on Windows and will silently run serially.
- Anything exported to workers must be listed explicitly in `clusterExport()`. Compiled
  `CmdStanModel` R6 objects do not serialise cleanly across workers; the current national-fit
  scripts work around this and that workaround must be preserved.

### Key packages

`cmdstanr`, `tidyverse`, `sf`, `microdatasus`, `fields`, `scales`, `ggpubr`, `patchwork`,
`gganimate`, `gifski`, `readxl`, `viridis`, `glmmTMB` (exploratory only)

---

## 2. Data inputs

All under `data/`. **None of these are reproducible by re-running code except the SINAN
download**, so they must never be deleted or overwritten casually.

| Path | Contents |
|---|---|
| `data/bd_CHIKV_cases_2014-2025 assigned week.RData` | GAL laboratory test results 2014–2025, object `df_CHIKV_full`, 597,572 rows. Supplied by the collaborators. **The case channel.** |
| `data/case/df_raw_SINAN_CHIKV_2013_2025.rds` | Raw SINAN chikungunya notifications 2013–2025, full column set. Downloaded via `microdatasus::fetch_datasus()`. **Hospitalisations and deaths only** — the case channel moved to GAL. |
| `data/pop/pop_all_raw_datasus.rds` | DataSUS municipal population by age group and year. |
| `data/geo/muni_geo_2020.rds` | Municipal geometry, `sf` object, 2020 boundaries. Pre-downloaded because `geobr::read_municipality()` fails on this machine. |
| `data/cohort/Brazil_CHIKV serology survey_Nov 2023.RData` | Blood-donor serosurvey, 7 capitals |
| `data/cohort/Brazil_CHIKV serology survey_Jun 2024.RData` | Blood-donor serosurvey, 7 capitals |
| `data/cohort/Brazil_CHIKV serology survey_Jun 2025.RData` | Blood-donor serosurvey, 7 capitals |
| `data/cohort/Brazil_CHIKV serology survey_Cuiabá.RData` | Cuiabá, 2024 and 2025 — **different schema, see below** |
| `data/ref_serodata.csv` | Seroprevalence estimates extracted from published Brazilian serosurveys |
| `data/Median index of relative surveillance capacity by municipality.xlsx` | Municipal surveillance capacity index, 0–1, from a published source. Used only in sensitivity analysis 1. |
| `data/climate/*.nc` | BR-DWGD temperature rasters. **Out of scope for the current manuscript.** |

### Data contracts you must not break

**Case definition — GAL.** Cases come from the laboratory extract: `aux_virus ==
"Chikungunya"`, ELISA IgG dropped because it marks past rather than recent infection, and
de-duplicated on `co_requisicao` because one patient can appear as several samples. Year is
`ano_coleta`, age is `age`, municipality is `co_municipio` and is already 6-digit. 509,891
rows across 4,405 municipalities. See `R/data_gal.R`.

**Case definition — SINAN.** Still `CLASSI_FIN == "13"` with `CRITERIO %in% c("1","2")`
(laboratory *or* clinical-epidemiological), but it now supplies only hospitalisations and
deaths. Narrowing it to `CRITERIO == "1"` would harmonise the definitions across all three
channels; that is an open question with the collaborators, not a licence to change it.

**Age decoding.** `NU_IDADE_N` is unit-prefixed. Thousands digit 4 means the remainder is
years; 1, 2, 3 mean hours/days/months and are collapsed to age 0. Any other value is `NA`.

**Municipality codes.** SINAN `ID_MUNICIP` is already 6-digit. Geometry and the surveillance
index use 7-digit IBGE codes, converted with `as.integer(code) %/% 10L`. State (UF) code is
`as.integer(co_municipio %/% 10000L)`.

**Severe outcomes.** `HOSPITALIZ == 1` is hospitalisation, `EVOLUCAO == 2` is death, both
from SINAN, which is the only source that records them. Hospitalisation counts enter the
likelihood only from 2017 (`hosp_valid`); deaths from 2015 (`death_valid`).

The fit scripts hold two frames: `df_national` is the case source and `df_severe` the
severe-outcome source. `q[a]` follows the first, `h[a]` and `d[a]` the second.

**Blood-donor serology, main files.** Column names carry an inconsistent separator, so they
are normalised with `gsub("CHKG[-.]1_", "CHKG1_", .)` before use. Age is computed from
`DONATION_DATE` minus `BIRTH_DATE`. Positivity is `CHKG1_INTERPRETATION == "Positivo"`.

**Blood-donor serology, Cuiabá.** Completely different schema. Objects are
`df_Cuiabá_2024` and `df_Cuiabá_2025` (accent in the object name is real). Columns are
`idade` (age in years, already numeric) and `interpretacao` coded `1` = positive,
`0` = negative, `3` = indeterminate. **Indeterminate must be dropped before computing
positivity**, not treated as negative.

**Population denominator.** The model uses year 2015 population as the fixed initial
susceptible population `N_init` and never updates it — no births, deaths, or migration.
There is a note in the project memory suggesting population should come from
`brpop::mun_pop_age()` rather than an RDS; the current scripts read the RDS. **Do not
"fix" this on your own** — flag it and ask, because changing the denominator changes every
published number.

---

## 3. Analysis pipeline

Three stages plus two sensitivity variants. Each stage consumes the previous stage's saved
output, so ordering is strict.

```
                    data/  (SINAN, population, geometry, serology, surveillance index)
                      │
        ┌─────────────┴──────────────┐
        │                            │
   [descriptive]              STAGE 1: anchor fit
   maps, age dists            ~16 municipalities with
   severe-outcome rates       serological data
        │                            │  results/chikv_results.rds
        │                            │
        │              ┌─────────────┼─────────────────┬──────────────────┐
        │              │             │                 │                  │
        │        STAGE 2 (main)  STAGE 2 (sens 1)  STAGE 2 (sens 2)  [diagnostics]
        │        distance IDW    surveillance      8 blood-donor      age structure,
        │                        capacity          capitals only      index correlation
        │              │             │                 │
        │        prior_rho_idw   prior_rho_surveil  prior_rho_idw_cohort8
        │        idw_sigma       surveil_sigma      idw_sigma_cohort8
        │              │             │                 │
        │        STAGE 3        STAGE 3           STAGE 3
        │        national fit   national fit      national fit
        │              │             │                 │
        │   chikv_national_full  ..._surveil      ..._cohort8
        │              │             │                 │
        └──────────────┴─────────────┴─────────────────┘
                       │
              CSV exports (3) + comparison figures + manuscript numbers
```

### Stage 1 — anchor municipality fit

Fits an age-structured serocatalytic model jointly to GAL cases, SINAN hospitalisations and
deaths, and serology, one municipality at a time, for municipalities where seroprevalence has
been measured.

Model, per municipality, 17 five-year age groups `a`, 11 years `t` (2015–2025):

```
S[a,1] = N_init[a]
S[a,t] = max(S[a,t-1] * exp(-lambda[t-1]), 1)
pi[a,t] = 1 - S[a,t]/N_init[a]

mu_cases[a,t] = rho[t]     * q[a] * lambda[t] * S[a,t]
mu_hosp[a,t]  = rho_hosp   * h[a] * lambda[t] * S[a,t]
mu_death[a,t] = rho_death  * d[a] * lambda[t] * S[a,t]
```

Likelihoods: `neg_binomial_2` for cases and hospitalisations (shared `phi` per outcome),
`poisson` for deaths (`phi_death` is not identifiable from sparse counts — do not add it).
Serology enters as binomial on `pi`, with published age-band data averaged over single years
of age within the band.

`q[a]`, `h[a]`, `d[a]` are national age-specific relative risk profiles, each max-normalised
to 1. Computed inside the script from national aggregates.

Anchor selection: blood-donor capitals unconditionally; published-serosurvey municipalities
require `n_hosp >= 1` AND `n_death >= 1` AND at least one year of case data before the survey
year. No case-count threshold.

Sampling: 4 chains, 500 warmup + 500 sampling, `parallel_chains = 4`, municipalities fitted
sequentially with `map()`.

Output: `results/chikv_results.rds` — named list keyed by `co_municipio` as character.

### Stage 2 — extrapolation of reporting probabilities

Reporting probability and force of infection are not separately identifiable from case data
alone, so municipalities without serology need an external constraint.

**Prior median**, inverse distance weighting on projected centroids (EPSG:5880),
`w = d^-2` normalised, distance floored at 100 m. Because the median of a log-normal is
`exp(mu)`, the interpolated value is used directly as `mu = log(median)` with **no**
`sigma^2/2` bias correction. Do not reintroduce one.

**Prior sigma**, estimated rather than assumed:

- *between-municipality*: leave-one-out across anchors. Hold one out, re-interpolate from the
  rest, record `log(observed/predicted)`, take the SD.
- *within-municipality* (case only): `log(rho[i,t] / mean_t rho[i,t])` pooled over anchors and
  years, take the variance.
- combine: `sigma_case = sqrt(sigma_between^2 + sigma_within^2)`; hospitalisation and death
  have no within component because those parameters are time-invariant.

Saved to `results/idw_sigma.rds` as a tibble with columns `outcome`, `sigma`. Stage 3 reads
it — **the sigma values are not hard-coded anywhere and must stay that way.**

### Stage 3 — national fit

Every municipality with at least one confirmed case, **excluding the anchors**, fitted
independently under the extrapolated priors. Municipalities with zero cases are not fitted
and are assigned FOI 0.

One deliberate difference from Stage 1, for tractability at national scale: all three
outcomes use Poisson likelihoods.

`mu_cases` used to sum all three reporting pathways, on the assumption that hospitalised and
fatal infections are also notified as cases. That held while every channel came from SINAN.
With cases from GAL it would assert that each SINAN hospitalisation is also a laboratory
positive, so the case mean is now `rho[t]*q[a]*lambda[t]*S[a,t]`, the same form as Stage 1.

Severe-outcome log-likelihood contributions are weighted by national ratios
`w_hosp = total_cases / total_hosp`, `w_death = total_cases / total_death`, computed **once
from national totals** and applied identically to every municipality. They are not
municipality-specific — that was tried and rejected.

Parallelism: `makeCluster(32)`, 2 chains-worth of cores per municipality, chunked saving to
`results/chunks/` so an interrupted run can resume.

Output: `results/chikv_national_full.rds`, merged with Stage 1 into
`results/chikv_merged_results.rds`.

### Sensitivity 1 — surveillance capacity prior

Same Stage 3 machinery, different prior median. Instead of distance weighting:

```
prior_median[j] = mean(anchor reporting probabilities)
                  * ( surveil_index[j] / mean(surveil_index at anchors) )
```

Normalising by the **anchor mean**, not the national maximum. Normalising by the maximum was
tried and rejected because the index never exceeds 1, which pushed every municipality below
the anchor average.

Sigma derived by the same leave-one-out procedure applied to this predictor →
`results/surveil_sigma.rds`.

### Sensitivity 2 — eight blood-donor capitals only

Same as the main analysis but the anchor set is restricted to the eight blood-donor
serosurvey capitals. The other ~8 published-serosurvey municipalities therefore move from
"anchor" to "predicted", which allows a direct check of extrapolation accuracy at those sites.

Municipality codes for the eight: `310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340`
(Belo Horizonte, Curitiba, Fortaleza, Manaus, Recife, Rio de Janeiro, São Paulo, Cuiabá).

Established result: this yields systematically **lower** seroprevalence and **higher**
susceptible population than the main analysis, because the eight capitals sit at the top of
the surveillance-capacity distribution. Do not present it as an equally valid alternative.

---

## 4. Target repository layout

```
.
├─ CLAUDE.md
├─ README.md
├─ .gitignore
├─ R/
│  ├─ constants.R        # years, age breaks/labels, municipality tables,
│  │                     # region/state maps, colour schemes, ggplot themes
│  ├─ data_gal.R         # GAL load + parse -> df_national, the case channel
│  ├─ data_sinan.R       # SINAN load + parse -> df_severe, hospitalisations
│  │                     # and deaths
│  ├─ data_population.R  # population load + age grouping
│  ├─ age_multipliers.R  # q[a], h[a], d[a]
│  ├─ stan_data.R        # build_stan_data for anchor and national variants
│  ├─ fit_national.R     # one municipality, fitted on a cluster worker
│  ├─ draws.R            # posterior draws: extract, harmonise, aggregate
│  ├─ plotting.R         # map themes, make_uf_strip, shared colour bins
│  └─ supplementary.R    # SX registry and save_supp(); the only writer
│                        # into figures/supplementary/
├─ stan/
│  ├─ anchor.stan
│  └─ national.stan
├─ scripts/
│  ├─ 01_describe_cases.R … 05_describe_data_availability.R
│  ├─ 10_fit_anchor.R  11_vis_anchor.R  12_vis_anchor_ratios.R
│  ├─ 20_prior_idw.R
│  ├─ 30_fit_national.R  31_vis_national.R  32_refit_unconverged.R
│  ├─ 40_export_susceptible.R  41_aggregate_susceptible.R  42_figure_main.R
│  ├─ 50_sens1_prior.R  51_sens1_sigma.R  52_sens1_fit.R
│  │  53_sens1_vis.R    54_sens1_export.R
│  ├─ 60_sens2_prior.R  61_sens2_fit.R  62_sens2_export.R  63_sens2_vis.R
│  ├─ 70_compare_sens1.R  71_compare_sens2.R  72_compare_sens2_anchors.R
│  ├─ 80_diag_hospitalisation.R
│  └─ 90_manuscript_numbers.R
├─ run_all.R        # execution order; run_stage("<name>")
├─ data/            # gitignored
├─ results/         # gitignored except small summary tables
├─ figures/         # gitignored
├─ manuscript/
└─ exploratory/     # temperature, spatial lag, wave-front — parked, not part of the paper
```

### On "standalone scripts"

The existing convention is that every script runs from a clean session with all `library()`
and `readRDS()` calls at the top, assuming nothing about session state. **Preserve that
property.** Sourcing `R/*.R` at the top of a script satisfies it — the script is still fully
reproducible from a cold start, it just stops carrying 200 lines of copy-pasted lookup tables.

If in doubt, keep the script self-sufficient rather than clever.

### .gitignore

Ignore `data/`, `results/`, `figures/`, `*.rds`, `*.RData`, `*.nc`, Stan build artefacts
(`*.exe`, `*.hpp`, compiled model binaries), and `.Rhistory` / `.RData` / `.Rproj.user`.

`data/cohort/` contains individual-level blood-donor serology and **must never be committed**,
even accidentally. Verify with `git check-ignore -v` after writing `.gitignore` and before the
first commit.

Small derived summary tables (the three susceptible-population CSVs, sigma tables) are worth
committing if they stay under a few MB — check sizes first, and decide with the maintainer.

---

## 5. Code conventions

These are settled preferences. Follow them; do not relitigate them.

- **No version labels.** No `v2`, `v3`, `_new`, `_final`, `_old` in file names, object names,
  figure names, or comments. If something is superseded, delete it — git has the history.
- **Comments are minimal and functional, English only.** No narrative history, no "previously
  we tried X", no commented-out dead code.
- **Visualisation scripts do not call `print()` on ggplot objects.** Build the object, `ggsave()`
  it, move on. Printing is slow and nobody looks at it.
- **Figures are 500 dpi, except the supplement at 1000** (`supp_dpi` in `R/supplementary.R`).
- **Point estimates are posterior medians**, with two established exceptions that must be left
  alone: the calibration scatter and the three method-comparison scatters use posterior means.
- **Every reported interval is 95%**, from the 2.5th and 97.5th percentiles. `FIG_PROBS` in
  `R/draws.R` holds the pair and the figure helpers there use it. The municipality export
  keeps a 90% pair as well, in `_lo`/`_hi`, because collaborators already build on it; the
  figures read `_lo95`/`_hi95`.
- **Aggregation over draws:** sum-of-quantiles is not quantile-of-sums, and neither is a mean
  of quantiles a quantile of the mean. Anything summed or averaged — over age groups, years,
  municipalities — is summed or averaged inside each draw first, then summarised. `R/draws.R`
  has a helper for every such quantity the figures need; use it rather than reaching into a
  fitted summary's `q5` column. This has been the source of more than one silent error.
- **Themes:** `theme_bw()` or `theme_minimal()`, `panel.grid.major.x = element_blank()`,
  no plot titles unless explicitly requested.

### Colours

Outcome channels:

| | hex |
|---|---|
| case | `#4575B4` |
| hospitalisation | `#6A3D9A` |
| death | `#000000` |
| seroprevalence | `#1B9E77` |
| force of infection | `#D73027` |

Geographic regions, always in this order — North, Northeast, Central-West, Southeast, South:

```r
region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)
```

Region names are always translated to English in plot labels. The `geobr` Portuguese values
are `Norte`, `Nordeste`, `Centro Oeste` (no hyphen), `Sudeste`, `Sul`.

### Seroprevalence map categories

Six bins: 0%, >0–15%, 15–30%, 30–45%, 45–60%, ≥60%. Main figure and all supplementary
annual maps must use the same bins, which live in `sero_breaks` / `sero_labels` in
`R/plotting.R`. Zero is its own category, drawn white, because the 1,169 municipalities
with FOI 0 are an absence of estimated transmission rather than a low estimate; do not
fold them back into the lowest coloured band. FOI maps stay continuous with a log10
colour scale.

The susceptible-population map uses five left-closed bins, <5K, 5K–10K, 10K–20K,
20K–50K, ≥50K, in `susc_breaks` / `susc_labels` / `susc_colors` in `R/plotting.R`.
Half the municipalities hold fewer than 8,300 susceptible people, so the 1-2-5
cut-offs keep each bin between a twelfth and a third of them (1,809 / 1,345 / 1,170 /
785 / 461). There is no zero bin: a municipality with no cases keeps its whole
population.

### A ggplot trap already hit once

Do not build multi-panel year maps by making N separate ggplot objects and combining them with
`patchwork::wrap_plots()` + `guides = "collect"`. Each object carries its own scale, and the
legend intermittently fails to merge, producing two overlapping legends. Use
`facet_wrap(~ year)` on a single ggplot object instead.

---

## 6. Known issues, in priority order

### A. `uf_ratio` may be missing from `results/chikv_results.rds`

Stage 1 was extended to compute draw-level ratios of reporting probabilities — `case/hosp`,
`case/death`, `hosp/death` — paired **within the same posterior draw**, because the ratio of
two independently summarised posteriors is not the posterior of the ratio.

```r
draws_rho_mat      <- fit_j$draws("rho", format = "matrix")
draws_rho_avg      <- rowMeans(draws_rho_mat)
draws_rho_hosp_vec <- as.vector(fit_j$draws("rho_hosp",  format = "matrix"))
```

Check whether `results[[1]]$uf_ratio` exists. If it does not, Stage 1 needs re-running with
that block in place. Nothing else depends on it, so this is not blocking.

### B. Mean vs median is inconsistent across scripts

Most outputs use posterior medians; the calibration scatter and comparison scatters use means.
This is intentional but currently implicit. Make it explicit — a single documented helper, or
at minimum a comment at each exception — so nobody "fixes" it later.

### C. Stage 1 and Stage 3 use different observation models

Negative binomial vs Poisson. Stage 1 estimates are used as Stage 3 priors, so a reviewer may
ask why the two stages differ. This is documented in the manuscript supplementary as a
computational simplification. **Do not harmonise them without being asked** — it would
require refitting everything.

The `mu_cases` composition used to differ too; it no longer does, because the case channel
moved to GAL. See Stage 3 in section 3.

### D. Population denominator provenance

See section 2. The RDS-vs-`brpop` question is unresolved. Flag, do not act.

### E. Denominator mismatch with collaborators

The model computes susceptible population from 2015 population. A collaborator's downstream
table expresses it as a percentage of the 2022 census total. Numerically close (~0.5
percentage points) but the numerator and denominator are from different years. Surface this
when it comes up; it is a manuscript decision, not a code decision.

### F. Historical bug worth a regression test

`lit_sero` once lost its `survey_yr_idx` column, which caused `as.array(NULL)` and the error
`attempt to set an attribute on NULL` — but only for municipalities that actually had
published serosurvey data, so 4 of 16 municipalities fitted fine and the failure looked random.
Add an assertion after `lit_sero` is built that the expected columns exist.

---

## 7. Tasks

### Phase 1 — repository

1. `git init`, write `.gitignore` first, verify no data or serology file is trackable, then
   make the initial commit.
2. Create the directory layout in section 4 and move existing scripts into it. Do not rewrite
   them yet — just move and rename, one commit.
3. Extract shared code into `R/`. **This must be output-preserving.** Before refactoring,
   run the pipeline and record checksums or summary statistics of every `results/*.rds` and
   every CSV. After refactoring, re-run and confirm they are unchanged. If a number moves,
   the refactor is wrong.
4. Write `README.md`: what the project estimates, how to run it end to end, expected runtimes,
   which artefacts are inputs versus derived.

### Phase 2 — correctness

5. Resolve issue A: check for `uf_ratio`, re-run Stage 1 if needed.
6. Resolve issue B: make the mean/median choice explicit.
7. Add the assertion from issue F, plus similar guards where a silently-dropped column would
   produce a confusing downstream error.
8. Add a top-level `run_all.R` or a make-like driver documenting the execution order from
   section 3.

### Phase 3 — manuscript

The manuscript is a collaboration; this project owns one Results section, its Methods
subsections, a Supplementary Methods block, and a set of supplementary figures and tables.

Relevant files live in `manuscript/`. Supplementary figures and tables from this analysis are
labelled **SX1, SX2, …** for figures and **S1, S2, …** for tables deliberately — the collaborators' numbering shifts between drafts, so
this analysis numbers its own items independently and they are renumbered only at assembly.

9. `scripts/90_manuscript_numbers.R` extracts every quantity the draft text needs and prints a
   structured log. Keep it current: when a number in the draft changes, it should come from
   this script, never from a one-off console command.
10. Write extracted numbers to `manuscript/numbers/` with a date stamp so a given draft can be
    traced back to a specific run.
11. When generating final figures, confirm the seroprevalence bins match section 5 and that the
    `n` shown in each panel is correct. All four panels of the main figure cover every
    municipality — the two maps directly, the two state panels through the aggregated table —
    so the figure carries one count, 5,570. The supplementary municipality strips cover only
    the ~4,401 that were actually fitted. These two `n` values must not be conflated.

---

## 8. Things not to do

- Do not change the case definition, the age decoding, the population denominator, the anchor
  selection criteria, the IDW power, or the likelihood families without being asked. Every one
  of these has been deliberated and settled.
- Do not add priors or modify prior specifications. Prior management is handled by the
  maintainer directly.
- Do not reintroduce likelihood weights in Stage 1. They were tried and removed.
- Do not add a `phi_death`. It is not identifiable.
- Do not refactor the exploratory temperature, spatial-lag, or wave-front analyses into the
  main pipeline. They are parked and out of scope for this manuscript.
- Do not delete `results/chunks*/` without checking whether a run is in progress.
- Do not act unilaterally on anything ambiguous. Present findings and reasoning, then wait.

---

## 9. Working style

Present findings and the reasoning behind them before drawing conclusions or modifying code.
Incremental, evidence-based changes. When something looks wrong, say what you observed and
what you think it means, and let the maintainer decide.

If you are asked to modify a specific file, modify that file. Do not also volunteer changes to
adjacent files, and do not add improvements that were not requested.

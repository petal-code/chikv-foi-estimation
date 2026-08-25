# Figures and tables owned by this analysis

Supplementary items are numbered SX / STX independently of the collaborators'
numbering and renumbered only at assembly.

Status: `have` = the script already writes it; `assemble` = the components exist
but no script combines them; `write` = no script produces it yet.

---

## Main text

| Item | Contents | Source | Status |
|---|---|---|---|
| **F1** | National susceptibility. **A** final seroprevalence map, all municipalities, four bins. **B** remaining susceptible population map. **C** state-level seroprevalence strip. | `figures/C3/seroprevalence_map_final_year.png`, `figures/C3/uf_sero_strip.png`, + a susceptible-population map that does not exist yet | assemble + write |
| **F2** | Anchor municipality fits. **A** notified cases, observed and predicted. **B** seroprevalence, observed and predicted. **C** annual force of infection. **D** case reporting probability. | `figures/C2/case_ppc.png`, `sero_pop.png`, `foi.png`, `rho.png` | assemble |

Panel counts differ and must be labelled separately: F1A covers every
municipality including those with a force of infection of zero, F1C covers only
those fitted.

**F1B does not exist.** The exported CSV carries `susceptible_population`, but
no script maps it. Either add it to `31_vis_national.R` or drop the panel.

## Supplementary figures

| Item | Contents | Source | Status |
|---|---|---|---|
| SX1 | Data availability by municipality | `05` → `figures/data_availble_map.png` | have |
| SX2 | Notified cases: maps of count and incidence | `01` → `case_map_count.png`, `case_map_inc.png` | have |
| SX3 | Notified cases by age: count, incidence, relative | `01` → `case_age_*.png` | have |
| SX4 | Notified cases by year and region | `01` → `case_annual_region.png` | have |
| SX5 | Hospitalisation and death by age, absolute and relative | `02` → `severe_*.png` | have |
| SX6 | Population: total, mean age, age structure by region | `03` → `pop_*.png` | have |
| SX7 | Blood-donor seroprevalence by age, capitals | `04` → `sero_7cohorts.png` | have — Cuiabá missing, see below |
| SX8 | Anchor posterior predictive checks: cases, hospitalisations, deaths | `11` → `C2/*_ppc.png` | have |
| SX9 | Anchor cumulative counts by age | `11` → `C2/*_age_cum.png` | have |
| SX10 | Anchor seroprevalence fit, population and by age | `11` → `C2/sero_pop.png`, `sero_a_age.png` | have |
| SX11 | Anchor force of infection by year | `11` → `C2/foi.png` | have |
| SX12 | Anchor reporting probabilities: case, hospitalisation, death | `11` → `C2/rho*.png` | have |
| SX13 | Cumulative reporting fraction at anchors | `11` → `C2/reporting_frac_cum.png` | have |
| SX14 | Draw-level ratios of reporting probabilities | `12` → `C2/ratio_*.png` | have |
| SX15 | Interpolated prior medians, main analysis | `20` → `C2ext/prior_rho_*_mean.png` | have |
| SX16 | Prior distributions against anchor values, main analysis | `20` → `C2ext/prior_rho_*_dist.png` | have |
| SX17 | National calibration: observed vs predicted, three outcomes | `31` → `C3/calibration_case_hosp_death.png` | have |
| SX18 | State-level strips: case, hospitalisation, death, reporting, inverse, FOI | `31` → `C3/uf_*_strip.png` | have |
| SX19 | Seroprevalence maps by year | `31` → `C3/seroprevalence_map_annual.png` | have |
| SX20 | Force of infection maps by year | `31` → `C3/foi_map_annual.png` | have |
| SX21 | Sensitivity 1 priors: medians and distributions | `50` → `C2ext_surveil/*` | have |
| SX22 | Sensitivity 1 national results: maps and strips | `53` → `C3_surveil/*` | have |
| SX23 | Sensitivity 1 against main: five scatters | `70` → `C3_compare/*` | have |
| SX24 | Sensitivity 2 priors: medians and distributions | `60` → `C2ext_cohort8/*` | have |
| SX25 | Sensitivity 2 against main: five scatters | `71` → `C3_compare_cohort8/*_16_vs_8.png` | have |
| SX26 | Sensitivity 2: directly fitted against extrapolated at the eight non-capital anchors | `72` → `C3_compare_cohort8/*_direct_vs_extrap.png` | have |

Animations `C3/seroprevalence_annual.gif` and `C3/foi_annual.gif` are for
presentation, not for the paper.

`80_diag_hospitalisation.R` is an internal diagnostic and is not proposed for
the manuscript.

## Supplementary tables

| Item | Contents | Source |
|---|---|---|
| STX1 | Anchor municipalities: counts, reporting probabilities, force of infection, convergence | `90` → `stage1_anchors.csv` |
| STX2 | Draw-level ratios of reporting probabilities by anchor | `90` → `stage1_reporting_ratios.csv` |
| STX3 | Leave-one-out prediction error and prior scale by extrapolation method | `90` → `stage2_loo_and_sigma.csv` |
| STX4 | Headline estimates under each analysis | `90` → `headline_estimates.csv` |
| STX5 | Susceptible population by region | `90` → `headline_by_region.csv` |
| STX6 | Agreement between extrapolation methods | `90` → `method_agreement.csv` |
| STX7 | Municipality-level susceptible population (data file, not typeset) | `results/susceptible_population_municipality.csv` |

## Gaps to close before assembly

1. **No main-figure assembly script.** F1 and F2 are compositions of existing
   panels and nothing builds them. A `41_figure_main.R` would be the natural
   home.
2. **F1B has no source.** The susceptible-population map is not produced by any
   script.
3. **SX7 omits Cuiabá.** `04_describe_serology.R` plots seven capitals; Cuiabá is
   parsed for the model but not for this figure, so the descriptive figure and
   the anchor set disagree on the number of blood-donor capitals.
4. **Sensitivity 2 has no visualisation script** equivalent to `53_sens1_vis.R`,
   so there are no `C3_cohort8` maps or strips. Decide whether SX24/SX25 suffice.

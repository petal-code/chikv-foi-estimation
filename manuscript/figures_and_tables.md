# Figures produced by this analysis

Target paper: **"Seroprevalence of chikungunya virus infection in Brazil between
2023 and 2025"**. Panel labels in that paper are uppercase, `A)` `B)` `C)`.

114 files: 108 PNG and 6 GIF. Every figure is 500 dpi and no visualisation
script calls `print()` on a ggplot object.

Point estimates are posterior means for force of infection, seroprevalence and
susceptible population, and posterior medians for reporting probabilities
wherever they feed the extrapolation.

---

## Our two slots in the text

| Slot | Location in the paper |
|---|---|
| Results paragraph | between the Index P paragraph and the population-at-risk paragraph, currently `[Youngsuk]` |
| Methods subsection | between the serosurvey systematic review and "Bivariate spatial overlays", currently `[Youngsuk]` |

The main text runs Figure 1, 2, 3, **5**. There is no Figure 4 caption anywhere
in the document and the `[Youngsuk]` stub sits where its paragraph would be, so
**Figure 4 is ours**.

---

## Main text — `figures/main/` (4 files)

| Path | Contents |
|---|---|
| `figure_main_susceptible.png` | The assembled three-panel figure. |
| `panel_a_seroprevalence_map.png` | Estimated seroprevalence at the end of 2025 by municipality, four bins 0–25 / 25–50 / 50–75 / 75–100%. Covers all 5,570 municipalities; those with no confirmed case sit in the lowest bin. Legend below the map. |
| `panel_b_state_susceptible.png` | Susceptible population by state, 27 bars coloured by region with 95% credible intervals. Regions labelled directly above their groups with dashed separators, no legend. **The only figure in the project built from the draw-level state table.** |
| `panel_c_municipality_strip.png` | Seroprevalence for each of the 3,822 fitted municipalities, ordered within region, with 90% intervals. Dotted lines at 25 / 50 / 75% mark panel A's bin boundaries so the two panels can be read against each other. |

Panels A and C cover different sets and both counts must appear in the caption.
`42_figure_main.R` prints them at the end of its run.

---

## Supplementary

### Anchor municipality fits — `figures/C2/` (13 files)

All faceted by municipality, 4 x 4, so the 16 anchors fit on one page.

| Path | Contents |
|---|---|
| `case_ppc.png` | Reported cases per 100,000 by year. Points observed, line and band posterior predictive. Fit of the case channel. |
| `hosp_ppc.png` | The same for hospitalisations, 2017 onward. |
| `death_ppc.png` | The same for deaths. |
| `case_age_cum.png` | Cumulative cases 2015–2025 by age group. Bars observed, line and band predicted. Tests the national age profile `q[a]`. |
| `hosp_age_cum.png` | The same for hospitalisations 2017–2025, testing `h[a]`. |
| `death_age_cum.png` | The same for deaths, testing `d[a]`. |
| `sero_pop.png` | Population seroprevalence by year against the measured serosurveys, blood-donor and published shown in different colours. **The panel that shows whether the model reproduces the serology it was fitted to.** |
| `sero_a_age.png` | Seroprevalence by age group against the blood-donor surveys. |
| `foi.png` | Annual force of infection. Epidemic years are visible as spikes. |
| `rho.png` | Annual case reporting probability. |
| `rho_hosp.png` | Hospitalisation reporting probability, one point-range per municipality. |
| `rho_death.png` | Death reporting probability, same layout. |
| `reporting_frac_cum.png` | Total reported cases divided by total estimated infections, over the whole period. |

### Reporting probability ratios — `figures/C2/` (3 files)

Numerator and denominator paired within the same posterior draw. Log10 axis
because the ratios span two orders of magnitude across the anchors; dashed line
at equal reporting. Direction is case over severe outcome, matching
`90_manuscript_numbers.R`.

| Path | Contents | Median across anchors |
|---|---|---|
| `ratio_case_hosp.png` | Case over hospitalisation reporting probability. | 12.63 |
| `ratio_case_death.png` | Case over death reporting probability. | 183.4 |
| `ratio_hosp_death.png` | Hospitalisation over death reporting probability. | 7.704 |

### Extrapolation priors — three directories, 6 files each (18)

`C2ext/` distance IDW, main analysis · `C2ext_surveil/` surveillance capacity ·
`C2ext_cohort8/` distance IDW from eight capitals.

| Path | Contents |
|---|---|
| `prior_rho_mean.png` | National map of the interpolated prior median for case reporting. Shows the shape of the extrapolation surface. |
| `prior_rho_hosp_mean.png` | The same for hospitalisation. |
| `prior_rho_death_mean.png` | The same for death. |
| `prior_rho_dist.png` | Every municipality ordered by prior median, grey for the interpolated ones with their 95% prior interval, coloured rings for the anchors. Shows where the anchors sit in the national distribution. |
| `prior_rho_hosp_dist.png` | The same for hospitalisation. |
| `prior_rho_death_dist.png` | The same for death. |

### National fits — three directories, 12 PNG + 2 GIF each (36 + 6)

`C3/` main · `C3_surveil/` sensitivity 1 · `C3_cohort8/` sensitivity 2.

The `uf_` prefix is a legacy name for the strip family, not a claim about
content: `uf_sero_strip` and `uf_foi_strip` carry it too.

| Path | Contents |
|---|---|
| `calibration_case_hosp_death.png` | Observed against posterior predicted incidence per 100,000, three panels for cases, hospitalisations and deaths, one point per municipality. Departure from the diagonal is poor fit. |
| `uf_case_strip.png` | Case reporting probability by municipality, ascending within region, with the interpolated prior median overplotted in grey. **Shows how far the data moved each municipality off its prior.** |
| `uf_hosp_strip.png` | The same for hospitalisation. |
| `uf_death_strip.png` | The same for death. |
| `uf_reporting_strip.png` | Total reported cases over total estimated infections, whole period. |
| `uf_inverse_strip.png` | Its reciprocal — the actual under-reporting factor. |
| `uf_sero_strip.png` | Final seroprevalence. Source of main figure panel C. |
| `uf_foi_strip.png` | Time-averaged force of infection. |
| `seroprevalence_map_annual.png` | Seroprevalence by year, one `facet_wrap(~ year)` object of 11 panels, same four bins as the main figure. |
| `seroprevalence_map_final_year.png` | 2025 alone. Source of main figure panel A. |
| `foi_map_annual.png` | Force of infection by year, 11 panels, continuous log10 scale. |
| `foi_map_final_year.png` | 2025 alone. |
| `seroprevalence_annual.gif`, `foi_annual.gif` | Animations. Presentation only, not for the paper. |

### Method comparison (12 files)

Scatter plots with a `y = x` line and the Spearman coefficient annotated.

`C3_compare/` — main against sensitivity 1:

| Path | Contents | rho |
|---|---|---|
| `case_uf_idw_vs_surveil.png` | Case reporting probability. | 0.730 |
| `hosp_uf_idw_vs_surveil.png` | Hospitalisation reporting probability. | 0.922 |
| `death_uf_idw_vs_surveil.png` | Death reporting probability. | 0.861 |
| `sero_final_idw_vs_surveil.png` | Final seroprevalence. | 0.925 |
| `foi_mean_idw_vs_surveil.png` | Time-averaged force of infection. | 0.925 |

`C3_compare_cohort8/` — main against sensitivity 2, the same five quantities,
`*_16_vs_8.png`, with rho 0.729 / 0.782 / 0.868 / 0.947 / 0.947.

`C3_compare_cohort8/` — direct validation, the most informative pair here:

| Path | Contents |
|---|---|
| `sero_other8_direct_vs_extrap.png` | For the eight anchor municipalities that sensitivity 2 does **not** use as anchors, seroprevalence estimated directly from their own serology against the value the extrapolation predicts for them. The only figure that measures extrapolation accuracy where the answer is known. |
| `uf_other8_direct_vs_extrap.png` | The same for the reporting probabilities. |

---

## Not for the paper (22 files)

| Path | Why not |
|---|---|
| `figures/case_map_*.png`, `case_age_*.png`, `case_annual_region.png` | Duplicates the collaborators' Figure 1. |
| `figures/severe_*.png` | Duplicates Supplementary Figure S1. |
| `figures/pop_*.png` | Population description, not used. |
| `figures/data_availble_map.png` | Data availability, superseded. |
| `figures/sero_7cohorts.png` | Duplicates Figure 2C, and plots seven capitals — **Cuiabá is missing**. |
| `figures/hosp_*.png` (7) | Internal hospitalisation diagnostics. |

---

## Supplementary items the collaborators have already numbered

| Item | Built from |
|---|---|
| Figure S5B | the anchor municipality locations |
| Figure S6 | sensitivity 1, the surveillance-capacity extrapolation |
| Figure S7 | sensitivity 2, the eight capitals |
| Tables S7, S8 | main analysis, population at risk by state |
| Tables S9, S10 | sensitivity 1 |
| Tables S11, S12 | sensitivity 2 |
| Table S13 | all three side by side |

All of Tables S7–S13 and Figures 5B, 5D are sums over municipalities and take
their intervals from `41_aggregate_susceptible.R`.

Hand over with the CSVs: `susceptible_population_municipality*.csv` and
`municipality_threshold_probabilities*.csv`. The latter carries the posterior
probability that each municipality exceeds 50% susceptibility, so the Figure 5
classification can be made on a probability rather than on a thresholded point
estimate.

---

## Open items

1. **Case definition.** The paper's Methods state that no case defined by
   clinical-epidemiological criteria alone was included. This analysis includes
   them deliberately. The paragraph marked in red in the manuscript text says
   so; cutting it makes the Methods contradict itself.
2. **Denominator year.** The paper computes incidence against the 2022 census;
   this analysis uses the 2015 population. Proceeding on the 2015 basis.
3. **Strip filenames.** The `uf_` prefix predates the relabelling. Harmless but
   inconsistent with the axis labels.

# Where this analysis lands in the manuscript

Target paper: **"Seroprevalence of chikungunya virus infection in Brazil between
2023 and 2025"** — the blood-donor serosurvey across eight capitals, the MVSE
transmission suitability index, and this analysis's susceptible population.

Panel labels in this paper are **uppercase** (`A)`, `B)`, `C)`), matching its
existing Figure 1, 2, 3 and 5 captions.

---

## Our two slots in the text

| Slot | Location | Current content |
|---|---|---|
| Results paragraph | main text, between the Index P paragraph and the population-at-risk paragraph | `"...we estimated the number of susceptible individuals using the [Youngsuk]."` — one sentence to be replaced |
| Methods subsection | main text, between the serosurvey systematic review and "Bivariate spatial overlays" | `[Youngsuk]` — empty |

## Figure 4 is ours

The main text runs Figure 1, 2, 3, **5**. There is no Figure 4 caption anywhere
in the document, and the `[Youngsuk]` Results stub sits exactly where its
paragraph would be.

**Figure 4** — three panels, all built from the merged anchor and national fits:

| Panel | Content | n |
|---|---|---|
| A | Final seroprevalence by municipality, four bins 0–25 / 25–50 / 50–75 / 75–100% | every municipality, including those with force of infection 0 |
| B | Susceptible population by state, coloured by region, with credible intervals | 27 states |
| C | Municipality-level seroprevalence ordered within region, with credible intervals | fitted municipalities only |

The two `n` values differ and must both be stated. Panel A covers every
municipality; panel C covers only those fitted.

**Panel B is not produced by any script in this repository.** Nothing groups
susceptible population by state. `41_aggregate_susceptible.R` now writes the
underlying table with draw-level intervals; the plot itself still has no home.

## Supplementary items already built on our output

The collaborators have numbered these already. Our supplementary material slots
into their numbering rather than carrying its own.

| Item | Content | Our analysis |
|---|---|---|
| Figure S5B | locations used for susceptibility estimation | the anchor municipalities |
| Figure S6 | population at risk, "alternative extrapolation informed by public health surveillance capacity" | **sensitivity 1** |
| Figure S7 | population at risk, "serosurveys conducted in eight municipalities as part of this study" | **sensitivity 2** |
| Table S7, S8 | population at risk by state, max Index P and suitable months | main analysis |
| Table S9, S10 | same, surveillance-capacity prior | sensitivity 1 |
| Table S11, S12 | same, eight capitals | sensitivity 2 |
| Table S13 | population at risk by state, main and both sensitivity analyses | all three |

Every one of Tables S7–S13 is a **sum over municipalities**, as are Figure 5B
and 5D and the population-at-risk totals quoted in the text. All of them need
draw-level intervals; `41_aggregate_susceptible.R` produces them.

## Supplementary material we still owe

Not yet numbered by the collaborators, to be inserted where they choose:

| Content | Source |
|---|---|
| Anchor municipality characteristics and convergence | `90` → `stage1_anchors.csv` |
| Leave-one-out prediction error and prior scale by extrapolation method | `90` → `stage2_loo_and_sigma.csv` |
| Model fit at the anchors: cases, hospitalisations, deaths, serology | `11` → `figures/C2/*` |
| Interpolated priors and their distributions | `20` → `figures/C2ext/*` |
| National calibration, observed against predicted | `31` → `figures/C3/calibration_case_hosp_death.png` |
| Annual seroprevalence and force of infection maps | `31` → `figures/C3/*_map_annual.png` |
| Agreement between extrapolation methods | `70`, `71`, `72` |

## Conflicts with the surrounding text

1. **Case definition.** The paper's Methods state that no cases defined by
   clinical-epidemiological criteria alone were included. This analysis fits to
   laboratory *or* clinical-epidemiological confirmations, deliberately. Our
   Methods subsection must say so explicitly, or the section contradicts itself.
2. **Denominator year.** The paper computes incidence against the 2022 census.
   This analysis uses 2015 population as the fixed initial susceptible
   population, so the susceptible *proportions* that Figure 5 and Tables S7–S13
   classify on have a 2015 numerator. Proceeding on the 2015 basis for now;
   revisit if collaborators object.
3. **Municipality count.** The paper uses 5,570 throughout. Our exports are
   driven by the population file's municipality list. These must be reconciled
   before Figure 5 consumes our table.

# Methods

Subsections owned by this analysis. Numbers marked `[FROM 90]` are filled from the
current `manuscript/numbers/<date>/` extract.

---

## Study population and period

We reconstructed chikungunya transmission in every Brazilian municipality over
2015–2025. Municipalities are identified by their six-digit IBGE code; the
seven-digit codes carried by the geometry and by the surveillance-capacity index
were converted by integer division by ten. Age was grouped into seventeen
five-year bands, 0–4 through 80+, giving a model of seventeen age groups and
eleven annual time steps per municipality.

## Notified cases, hospitalisations and deaths

Chikungunya notifications for 2013–2025 were obtained from the Brazilian
Notifiable Diseases Information System (SINAN) through the `microdatasus`
interface. A notification was treated as a confirmed case when the final
classification field indicated chikungunya (`CLASSI_FIN = 13`) and the
confirmation criterion was either laboratory or clinical-epidemiological
(`CRITERIO ∈ {1, 2}`). This is deliberately broader than the laboratory-only
definition used in the descriptive sections of the manuscript, because the
model requires the full notified burden that the reporting probability is
defined against.

Age was decoded from the unit-prefixed `NU_IDADE_N` field: a leading digit of 4
indicates that the remainder is a count of years, while leading digits of 1, 2
and 3 indicate hours, days and months and were collapsed to age zero. Any other
value was treated as missing.

Hospitalisation was taken from `HOSPITALIZ = 1` and death from `EVOLUCAO = 2`.
Hospitalisation counts enter the likelihood from 2017 onward and deaths from
2015 onward; earlier years of the corresponding field were excluded from the
likelihood rather than treated as zeros. <!-- TODO: one sentence from the
maintainer on why 2017 for hospitalisation. The code encodes the choice
(hosp_valid, death_valid) but not its justification. -->

## Population denominators

Municipal population by age group and year was taken from DataSUS. The 2015
population of each age group was used as the initial susceptible population
`N_init` and held fixed for the whole period: the model contains no births,
deaths, ageing or migration. Estimates of the remaining susceptible population
are therefore expressed against the 2015 denominator throughout.
<!-- TODO: this is the denominator question flagged in CLAUDE.md sections 2 and
6D/6E. If the manuscript reports susceptibility as a share of the 2022 census
total anywhere, the numerator and denominator are from different years and that
must be stated. -->

## Serological data

Two sources of seroprevalence were used.

Blood-donor serosurveys were conducted in eight capitals. Seven capitals share a
common file schema across three collection rounds (November 2023, June 2024 and
June 2025); age was computed as the interval between donation and birth dates,
and a donor was classified positive when the chikungunya IgG interpretation
field read positive. Cuiabá was collected separately under a different schema
with age already recorded in years and interpretation coded as positive,
negative or indeterminate; indeterminate results were **dropped** before
computing positivity rather than counted as negative.

Published Brazilian serosurveys contributed age-banded seroprevalence estimates.
For these, the model predicts the band-level positive fraction by averaging
predicted seroprevalence over single years of age within the band, accounting
for the fact that individuals born after the start of the study period have been
exposed to fewer years of force of infection.

## Age-specific relative risk profiles

Three national age profiles were computed once from national aggregates and
applied identically to every municipality:

- `q[a]`, the age-specific incidence of non-hospitalised notified cases per head
  of 2015 population;
- `h[a]`, the hospitalised fraction among notified cases by age;
- `d[a]`, the fatal fraction among notified cases by age.

Each profile was normalised to a maximum of one, so that the outcome-specific
reporting probabilities carry the overall level and the profiles carry only the
age shape.

## Stage 1 — serocatalytic model at anchor municipalities

The model was first fitted, one municipality at a time, to municipalities where
seroprevalence has been measured directly. Writing `a` for age group and `t` for
year, the susceptible population evolves as

    S[a,1] = N_init[a]
    S[a,t] = max( S[a,t-1] · exp(-λ[t-1]), 1 )

and seroprevalence is the depleted fraction, `π[a,t] = 1 - S[a,t] / N_init[a]`.
Expected notified counts are

    μ_cases[a,t] = ρ[t]     · q[a] · λ[t] · S[a,t]
    μ_hosp[a,t]  = ρ_hosp   · h[a] · λ[t] · S[a,t]
    μ_death[a,t] = ρ_death  · d[a] · λ[t] · S[a,t]

so that the annual force of infection λ[t] and a time-varying case reporting
probability ρ[t] are estimated jointly with time-invariant hospitalisation and
death reporting probabilities.

Cases and hospitalisations were given negative binomial likelihoods with an
outcome-specific overdispersion parameter shared across ages and years; deaths
were given a Poisson likelihood, because an overdispersion parameter is not
identifiable from counts this sparse. Serological observations enter as binomial
draws on the predicted seroprevalence. No likelihood weights were applied at
this stage.

All four rate parameters are bounded to the unit interval and given no further
prior, so the prior is uniform on that interval; the two overdispersion
parameters were given half-normal(0, 10) priors.

A municipality was selected as an anchor if it hosted a blood-donor serosurvey,
unconditionally; or if it had a published serosurvey and additionally recorded at
least one hospitalisation, at least one death, and at least one year of case data
before the survey year. No case-count threshold was applied. This yielded
[FROM 90] anchor municipalities.

Each municipality was fitted with four chains of 500 warmup and 500 sampling
iterations in Stan via `cmdstanr`.

## Stage 2 — extrapolation of reporting probabilities

Force of infection and reporting probability are not separately identifiable
from notified case counts alone: any rescaling of one can be absorbed by the
other. Municipalities without serological data therefore require an external
constraint on the reporting probability, which we supplied as an informative
prior interpolated from the anchors.

The prior median for each municipality was obtained by inverse distance
weighting of the anchor posterior medians on municipal centroids projected to
EPSG:5880, with weights proportional to the inverse squared distance, normalised
to sum to one, and distances floored at 100 m. Because the median of a
log-normal distribution is `exp(μ)`, the interpolated value was used directly as
the log-normal location parameter without a variance correction.

The prior standard deviation was estimated rather than assumed. A
between-municipality component was obtained by leave-one-out cross-validation
across the anchors: each anchor in turn was held out, its reporting probability
re-interpolated from the remainder, and the standard deviation of
`log(observed / predicted)` taken across anchors. For the case channel only, a
within-municipality component was added, being the pooled variance of
`log(ρ[i,t] / mean_t ρ[i,t])` over anchors and years, which captures the
year-to-year variation the interpolation cannot see. The two were combined as
`σ_case = sqrt(σ_between² + σ_within²)`. Hospitalisation and death reporting
probabilities are time-invariant and so have no within component.

## Stage 3 — national fit

Every municipality with at least one confirmed case, excluding the anchors, was
fitted independently under the extrapolated priors. Municipalities with no
confirmed cases were not fitted and were assigned a force of infection of zero,
that is, full susceptibility. [FROM 90] municipalities were fitted in total,
including the anchors.

Two simplifications distinguish this stage from Stage 1, both adopted for
tractability at national scale and both reported here rather than concealed.
First, all three outcomes use Poisson likelihoods. Second, the case channel is
the sum of all three reporting pathways,

    μ_cases[a,t] = ( ρ[t]·q[a] + ρ_hosp·h[a] + ρ_death·d[a] ) · λ[t] · S[a,t]

on the assumption that hospitalised and fatal infections are also notified as
cases.

The force of infection was given an exponential(10) prior truncated to the unit
interval, and each reporting probability a log-normal prior with the
municipality's interpolated location and the estimated scale, likewise truncated
to the unit interval. Because deaths and hospitalisations are far rarer than
cases and would otherwise contribute negligibly to the posterior, their
log-likelihood contributions were weighted by the national ratios
`w_hosp = total cases / total hospitalisations` and
`w_death = total cases / total deaths`. These weights were computed once from
national totals and applied identically to every municipality; municipality-
specific weights were considered and rejected.

Sampling settings matched Stage 1. Fits were distributed across a 32-worker
cluster with results written in chunks so that an interrupted run could resume.

## Susceptible population

For each municipality, cumulative force of infection over 2015–2025 gives final
seroprevalence `1 - exp(-Σ_t λ[t])` and remaining susceptible population
`N_2015 · exp(-Σ_t λ[t])`. Point estimates are posterior means. Where a quantity
is summed over age groups or municipalities, the sum was taken within each
posterior draw before quantiles were computed, since a sum of quantiles is not
the quantile of a sum.

## Sensitivity analyses

Two sensitivity analyses probe the extrapolation, which is the least
data-constrained step in the pipeline.

**Sensitivity 1 — surveillance capacity.** The prior median was constructed from
a published municipal index of relative surveillance capacity instead of from
distance, as

    prior median[j] = (mean anchor reporting probability)
                      × ( index[j] / mean index at the anchors )

Normalisation is by the mean index at the anchors, not by the national maximum:
the index does not exceed one, so normalising by the maximum places every
municipality below the anchor average by construction. The prior scale was
derived by the same leave-one-out procedure applied to this predictor. The index
is unavailable for [FROM 90] municipalities, of which [FROM 90] have confirmed
cases and are consequently left unfitted under this variant.

**Sensitivity 2 — eight blood-donor capitals only.** The anchor set was
restricted to the eight capitals with blood-donor serosurveys, so that the
remaining published-serosurvey municipalities move from anchor to predicted and
extrapolation accuracy can be checked directly at sites where seroprevalence is
known. Because these eight capitals sit at the top of the surveillance-capacity
distribution, this variant overstates reporting and understates seroprevalence
by construction; it is presented as a diagnostic of the extrapolation, not as an
equally plausible alternative estimate.

## Software and availability

Analyses were performed in R with Stan through `cmdstanr`. Code to reproduce
every stage is available at <REPOSITORY URL>. Individual-level blood-donor
serology cannot be redistributed.

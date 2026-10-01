# Supplementary Methods

Detail supporting the Methods subsections owned by this analysis.

---

## S1. Case definition and its breadth

The model is fitted to notifications classified as confirmed chikungunya by
either laboratory or clinical-epidemiological criteria. This is broader than the
laboratory-confirmed definition used for the descriptive characterisation of the
epidemic. The two are not interchangeable and the distinction is deliberate: the
reporting probability estimated by the model is defined relative to the full
notified burden, so narrowing the numerator would shift every reporting
probability upward without changing the underlying transmission being estimated.

## S2. Age decoding in SINAN

The SINAN age field is unit-prefixed rather than expressed in years. The leading
digit encodes the unit — 1 hours, 2 days, 3 months, 4 years — and the remaining
digits the magnitude. Records with a leading digit of 4 were read as ages in
years; those with 1, 2 or 3 were assigned age zero, since all fall within the
first year of life; any other leading digit was treated as missing. Ages were
then grouped into seventeen five-year bands, the last of which is open-ended at
80 years.

## S3. Published serosurveys with age-banded results

Published serosurveys report seroprevalence over age bands rather than single
years, and the individuals within a band differ in how much of the study period
they have lived through. For a band spanning ages `a_lo` to `a_hi` surveyed in
year `s`, the model computes, for each single year of age in the band, the birth
year and hence the first study year in which that cohort was at risk, sums the
force of infection from that year to the survey year, converts to a
seroprevalence, and averages over the single years of age in the band. The
band-level prediction is compared with the reported positive count as a binomial
observation.

## S4. Two observation models across stages

Stage 1 uses negative binomial likelihoods for cases and hospitalisations, and
its case channel is `ρ[t]·q[a]·λ[t]·S[a,t]`. Stage 3 uses Poisson likelihoods
throughout, and its case channel additionally includes the hospitalisation and
death pathways on the assumption that hospitalised and fatal infections are also
notified as cases.

Both differences are computational simplifications adopted so that several
thousand municipalities could be fitted. The estimates the two stages share —
the anchor reporting probabilities that become Stage 3 priors — are produced
under the Stage 1 model, so the simplification affects the municipalities being
predicted rather than the information being propagated to them. Harmonising the
two would require refitting every municipality under the richer model, which is
not computationally feasible at this scale.

## S5. Why the reporting probability requires an external constraint

For a fixed notified count, multiplying the force of infection by a constant and
dividing the reporting probability by the same constant leaves the expected
notified count unchanged to first order. Case data alone therefore identify the
product, not the factors. Serology breaks the degeneracy by observing the
cumulative depletion of susceptibles directly, which is why the anchors are
precisely the municipalities where seroprevalence has been measured, and why
municipalities without serology must borrow a reporting probability from them.

## S6. Estimating the prior scale by leave-one-out

The prior scale was not assumed. Each anchor was held out in turn, its reporting
probability re-predicted from the remaining anchors by the extrapolation method
under test, and the prediction error recorded as `log(observed / predicted)`.
The standard deviation of these errors is the between-municipality component of
the prior scale, and is also a direct measure of how well each extrapolation
method generalises.

For the time-varying case reporting probability a second component was added,
being the pooled within-municipality variance of `log(ρ[i,t] / mean_t ρ[i,t])`
across anchors and years. This is the year-to-year variation that no
spatial interpolation can predict, and omitting it would make the prior
overconfident. The hospitalisation and death reporting probabilities are
time-invariant and have no such component.

**Table.** Leave-one-out prediction error on the log scale, lower being better,
and the resulting prior scale passed to Stage 3.

| Extrapolation | Anchors | LOO case | LOO hosp | LOO death | σ case | σ hosp | σ death |
|---|---|---|---|---|---|---|---|
| Distance (main)        | 16 | 1.321 | 1.729 | 1.478 | 2.007 | 1.729 | 1.478 |
| Surveillance capacity  | 16 | 0.976 | 1.355 | 1.098 | 1.799 | 1.355 | 1.098 |
| Distance, 8 capitals   |  8 | 0.653 | 0.662 | 1.117 | 1.446 | 0.662 | 1.117 |

Surveillance capacity predicts the anchor reporting probabilities better than
distance does, on all three outcomes and by roughly a quarter. The apparently
superior figure for the eight-capital variant is not evidence of better
generalisation: it is computed over eight large capitals that resemble one
another far more than the full anchor set does, so the restricted range of the
held-out set flatters it. Comparisons of leave-one-out error are meaningful only
within a fixed anchor set.

The prior scales are wide in absolute terms. This is intentional. They are
honest estimates of how poorly the reporting probability of an unobserved
municipality can be predicted, and narrowing them would transfer that
uncertainty from the stated interval into the point estimate.

## S7. Likelihood weighting in the national fit

Hospitalisations and deaths are orders of magnitude rarer than notified cases,
so an unweighted joint likelihood would let the case channel determine the
posterior almost entirely and leave the severe-outcome reporting probabilities
at their priors. Severe-outcome contributions were therefore weighted by the
national ratios of total cases to total hospitalisations and to total deaths.
The weights are national constants applied identically to every municipality;
municipality-specific weights were tested and rejected, because in small
municipalities they are dominated by sampling noise in counts of one or two.

No weighting is applied in Stage 1, where the joint fit to serology already
constrains the reporting probabilities.

## S8. Aggregation over posterior draws

Quantities summed over age groups or over years were summed within each
posterior draw before summarisation, since the sum of per-component quantiles is
not the quantile of the summed quantity. Summation across municipalities is
treated separately, for the reason given below.

The fits therefore retain the posterior draws of the model parameters
themselves, and every reported quantity — seroprevalence, susceptible
population, and any state, regional or national total — is recomputed from
those draws rather than from a summarised fit. Sums over age groups and over
years are taken within each draw. How municipalities are combined is set out
below, because for them the choice is not purely arithmetic.

Means are unaffected by how the aggregation is done: expectation is linear, so
the sum of per-municipality posterior means equals the posterior mean of the
sum exactly. Intervals are not, and the two natural calculations correspond to
the two extremes of dependence between municipalities. Taking quantiles of the
summed draws is exact when the municipalities are independent. Summing the
per-municipality quantiles is exact when they move together, since quantiles
are additive for perfectly dependent quantities.

Municipalities are fitted separately but are not independent in the relevant
sense. Those within a state draw their reporting-probability prior from
nearly the same anchor municipalities with nearly the same interpolation
weights, so an error in that interpolation displaces all of them in the same
direction rather than cancelling across them. **Reported intervals for states,
regions and the national total therefore sum the municipality-level bounds.**
Intervals computed under independence are retained in the exported tables for
comparison. For states they are between 1.0 and 9.8 times narrower depending on
how many municipalities the state contains, the ratio being 1.0 for the Federal
District, which contains one; for the national total, which pools 4,401 fitted
municipalities, they are 24 times narrower.

The difference between the three extrapolation methods is a further, empirical
measure of how well the national total is determined, since each method
replaces the interpolation that all municipalities share.

Municipalities that were never fitted contribute their whole population to any
aggregate with no uncertainty, and enter each total as a fixed offset rather
than as draws.

## S9. Point estimates

Force of infection, seroprevalence and susceptible population are reported as
posterior means, consistently across the main analysis and both sensitivity
analyses, in the exported tables and in every figure.

Reporting probabilities are reported as posterior medians wherever they feed the
extrapolation, because the interpolated quantity is the median of a log-normal
prior and `exp(μ)` is that median. The two conventions describe different
quantities and are not an inconsistency.

Where municipalities are classified against a seroprevalence or susceptibility
threshold, the posterior probability of exceeding that threshold is reported
alongside the classification, so that municipalities lying close to a boundary
are not presented as confidently assigned.

## S10. Municipalities not fitted

Municipalities with no confirmed cases over 2015–2025 were not fitted and were
assigned a force of infection of zero. They appear in the exported tables as
fully susceptible.

Under sensitivity analysis 1 a small number of additional municipalities are
unfitted because the surveillance-capacity index is unavailable for them. These
are likewise recorded with a force of infection of zero. Their contribution to
the national total is negligible, but the label is a consequence of missing
covariate data rather than of an absence of transmission, and the two should not
be read alike.

The counts differ between figure panels and must not be conflated: national maps
cover every municipality including those with a force of infection of zero,
whereas municipality-level strip plots cover only those actually fitted.

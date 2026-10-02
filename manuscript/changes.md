# Changes to the susceptibility section since the 15 September draft

The case channel moved from SINAN notifications to the GAL laboratory
extract. Hospitalisations and deaths still come from SINAN, which is the only
source that records them, and each channel carries its own reporting
probability, so the two sources do not have to be reconciled with one another.
All numbers below follow from that change and from three corrections found
while checking the output.

## Numbers in the Results paragraph

Old values are those in the 15 September draft.

| Quantity | Draft | Now |
| --- | --- | --- |
| Susceptibility, Northeast | 61.2% | 60.4% |
| Susceptibility, South | 91.9% | 91.1% |
| National seroprevalence | 25.2% | 25.7% |
| Susceptible population | 152 million | 151.2 million |
| As a share of the population | 74.8% of the 2022 census | 74.3% of the 2015 population |
| Credible interval | 123.7 to 173.7 million | 120.3 to 174.4 million |
| Municipalities fitted | 3,822 | 4,401 |
| Median municipal seroprevalence | 29.4% | 30.0% |
| More than half still susceptible | 5,003 of 5,570 | 5,093 of 5,570 |
| Sensitivity analysis 1 | 161.2 million (139.2 to 177.9) | 158.7 million (132.9 to 177.8) |
| Sensitivity analysis 2 | 174.5 million (160.8 to 184.6) | 173.4 million (157.3 to 184.7) |
| Rank correlation with the main analysis | 0.93 and 0.95 | 0.870 and 0.956 |

Regional susceptibility in full: North 72.7%, Northeast 60.4%, Central-West
72.1%, Southeast 78.3%, South 91.1%.

The share is of the 2015 population because that is the denominator the model
carries as the initial susceptible population. Expressing it against the 2022
census, as comments 301 and 546 propose, would put numerator and denominator
in different years; the two differ by about half a percentage point. This is
still open.

## Numbers in the Methods

| Where | Draft | Now |
| --- | --- | --- |
| National fitting, municipalities fitted | 3,806 | 4,385 |
| National fitting, municipalities with no confirmed case | 1,748 | 1,169 |
| Medians reported over | 3,806 municipalities | 4,401 municipalities |
| Convergence, highest potential scale reduction factor | 1.08 | 1.06 |
| Convergence, municipalities above 1.05 after refitting | two | three |
| Convergence, sensitivity analyses | maximum 1.06 | 1.053 and 1.054 |

One sentence has to go rather than change. The draft says the expected number
of reported cases was calculated as the sum of the three reporting pathways,
assuming hospitalised and fatal cases were also reported as cases. That held
while all three channels came from SINAN. With cases from the laboratory
extract it would assert that every SINAN hospitalisation is also a laboratory
positive, so the case mean is now the reporting probability times the
age profile, the force of infection and the susceptible population, the same
form used at the municipalities with measured seroprevalence.

The subsection on case, hospitalisation and death data also needs rewriting to
name the two sources separately. Comment 1323 suggests merging it into
"Laboratory-confirmed chikungunya cases"; that now fits better than it did,
since the case channel is the same laboratory dataset described there.

## Figures

Figure 4 is redrawn as a two-by-two panel, which answers comments 449 and 451.

- **A** susceptible population by municipality, on a log10 scale. This is new.
  Municipal totals span 439 to 11.8 million people, so a linear scale showed
  only Sao Paulo.
- **B** susceptible population by state. Unchanged.
- **C** seroprevalence by municipality, in six categories: 0%, >0-15%, 15-30%,
  30-45%, 45-60% and 60% or more. Zero is its own category and is drawn white,
  as comment 449 asks. It holds 1,169 municipalities, a fifth of the country,
  which previously sat inside the lowest coloured band.
- **D** seroprevalence by state, in the same form as B, which is what comment
  449 asks for in asking that the panels match.

The municipality strip that was panel C is now a supplementary figure, since
the maps show the same thing. The caption no longer explains the zero
category, because the legend now carries it.

Supplementary figures that change:

| Figure | Change |
| --- | --- |
| S21, S27, S33 (calibration) | Vertical bars were the average of the annual credible intervals, which is wider than the interval of the annual average. They are now taken on the across-year average. The captions also quoted the municipality count including the sixteen anchors, which these panels exclude: 4,385, 4,376 and 4,393. |
| S25, S31, S37 (annual seroprevalence maps) | Six categories, matching Figure 4C. The early years now read as mostly blank, which is what the estimates say about 2015. |
| S22, S28, S34 | n becomes 4,385, 4,376 and 4,393. |
| S23, S29, S35 | n becomes 4,401, 4,392 and 4,401. |
| S24, S30, S36 | n becomes 4,401, 4,392 and 4,401. |
| S39, S40 (agreement) | n becomes 4,376 and 4,385. These are the municipalities fitted under an interpolated prior in both analyses being compared, which is fewer than the municipalities entering the rank correlation quoted in the Results. |

All reported intervals are now 95%, which answers comment 502.

Still to make: a figure or schematic of the model, requested in comments 449
and 450. Not drafted yet.

## Supplementary tables

Table S1, the estimated parameters at the sixteen municipalities with
measured seroprevalence, had its seroprevalence column computed from the mean
force of infection rather than averaged over the posterior draws. Since
seroprevalence is a concave function of the cumulative force of infection,
this overstated it wherever the posterior was wide: by 8.3 points at Paulista,
3.2 at Quixada and 3.1 at Juazeiro do Norte, and by less than half a point at
the other thirteen. It is corrected.

The convergence table is gone. The refit selected municipalities on the force
of infection alone, so five fits across the three analyses sat above a
potential scale reduction factor of 1.05 in an underreporting factor without
ever being looked at. Selecting on all four parameters and refitting brings
every municipality below 1.05, in the main analysis and in both sensitivity
analyses, so one sentence in the Methods now carries what the table carried.
The tables that followed move up one: the state, region, national and
agreement tables are S5 to S8.

## Answers to comments addressed to us

**Comment 0, supplementary figures, on the 5,561 municipalities in S19.** You
are right that the file covers every municipality: all 5,570 have a row in it,
and nothing is missing. Two of its 5,572 rows are Lagoa Mirim and Lagoa dos
Patos, which are water bodies rather than municipalities and both carry the
code 4300002. Of the municipality rows, nine carry #NUM! in the index column
rather than a value, so the extrapolation covers 5,561. The nine are Raposa,
Fernando de Noronha, Ilha de Itamaraca, Itaparica, Madre de Deus, Armacao dos
Buzios, Niteroi, Ilha Comprida and Bombinhas: every one an island or a
peninsula, which suggests the index could not be computed for them rather than
that the record is absent. They have confirmed cases, so sensitivity analysis 1
leaves them unfitted and reports 4,392 municipalities against the main
analysis's 4,401. Niteroi is the only one of any size.

**Comment 882, 883 and 1362, on confirmation criteria.** The cases now come
from the laboratory extract and so are laboratory-confirmed. The
hospitalisations and deaths are still SINAN notifications confirmed either by
laboratory or by clinical and epidemiological criteria. Narrowing the SINAN
selection to laboratory confirmation alone would harmonise all three channels
at the cost of some severe outcomes. Not changed; we would like a decision.

**Comment 1378, on the hospitalisation and death windows being unclear.**
Hospitalisation is recorded in the notification form from 2017 and outcome
from 2015, so earlier counts are absences of a field rather than absences of
events. The model therefore includes hospitalisation counts in the likelihood
only from 2017 and deaths only from 2015; the expected counts are still
computed for every year.

**Comment 1565, on the four rate parameters.** They are the annual reporting
probability for cases, the time-invariant reporting probabilities for
hospitalisation and death, and the annual force of infection. All four are
bounded between zero and one.

**Comment 1712, on posterior means against medians.** Both appear, by
intention. The reporting probabilities interpolated into the extrapolation
prior are posterior medians, because the median of a lognormal is the
exponential of its location parameter and that is what the prior takes.
Everything else reported, including every seroprevalence, force of infection
and susceptible population, is a posterior mean.

**Comment 1, supplementary figures, on figure SX13.** We cannot tell which
figure is meant; the numbering has shifted since. Please say which panel looks
wrong.

#!/usr/bin/env python3
"""Build the supplementary tables from a dated extract in manuscript/numbers/.

Usage: python3 manuscript/build_tables.py <extract_dir> <out.html>

Tables are rendered from the extract rather than typed, so re-running
90_manuscript_numbers.R and this script keeps them in step with the fits.
"""
import csv, os, sys

# Transcribed from the four-parameter R-hat check run on 2026-08-28 against the
# same results/ as the 2026-08-26 extract. 90_manuscript_numbers.R records the
# force of infection only, so these cannot yet be read from the extract.
RHAT_ALL = {
    "main":    dict(n=3806, lam_max=1.0657, lam_01=326, lam_05=1,
                    all_max=1.0764, all_01=399, all_05=2, div=188),
    "sens1":   dict(n=3797, lam_max=1.0497, lam_01=364, lam_05=0,
                    all_max=1.0561, all_01=409, all_05=2, div=184),
    "sens2":   dict(n=3814, lam_max=1.0593, lam_01=308, lam_05=1,
                    all_max=1.0610, all_01=372, all_05=1, div=112),
    "anchors": dict(n=16,   lam_max=1.0588, lam_01=7,   lam_05=1,
                    all_max=1.0617, all_01=8,   all_05=1, div=2),
}

LABEL = {
    "main (distance IDW, 16 anchors)":            "Distance weighting (main analysis)",
    "sens1 (surveillance index, 16 anchors)":     "Surveillance capacity",
    "sens2 (distance IDW, 8 anchors)":            "Distance weighting, eight capitals",
    "main":                        "Distance weighting (main analysis)",
    "sens1 (surveillance capacity)":"Surveillance capacity",
    "sens2 (eight capitals)":      "Distance weighting, eight capitals",
    "main vs sens1 (final seroprevalence)": "Main analysis vs surveillance capacity",
    "main vs sens2 (final seroprevalence)": "Main analysis vs eight capitals",
    "sens1 vs sens2 (final seroprevalence)":"Surveillance capacity vs eight capitals",
}

def read(d, name):
    with open(os.path.join(d, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))

def sig(x, n=3):
    x = float(x)
    if x == 0: return "0"
    from math import floor, log10
    dec = max(0, n - 1 - int(floor(log10(abs(x)))))
    return f"{x:.{dec}f}"

def num(x, dec=0):  return f"{float(x):,.{dec}f}"
def pct(x, dec=1):  return f"{float(x) * 100:.{dec}f}"
def mil(x, dec=1):  return f"{float(x) / 1e6:.{dec}f}"

def table(caption, headers, rows):
    out = [f"<p><b>{caption}</b></p>",
           '<table border="1" cellspacing="0" cellpadding="4">',
           "<tr>" + "".join(f"<th>{h}</th>" for h in headers) + "</tr>"]
    for r in rows:
        out.append("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>")
    out.append("</table>")
    return "\n".join(out)

def build(d):
    S = []

    a = read(d, "stage1_anchors.csv")
    S.append(table(
        "Table SY1. Reported counts and estimated parameters for the 16 "
        "municipalities with measured seroprevalence, 2015 to 2025.",
        ["Municipality", "IBGE code", "Cases", "Hospitalizations", "Deaths",
         "Case reporting probability", "Hospitalization reporting probability",
         "Death reporting probability", "Mean force of infection",
         "Seroprevalence at end of 2025 (%)", "Maximum R-hat",
         "Divergent transitions"],
        [[r["Municipality"], r["co_municipio"], num(r["n_cases"]),
          num(r["n_hosp"]), num(r["n_death"]),
          sig(r["rho_case"]), sig(r["rho_hosp"]), sig(r["rho_death"]),
          sig(r["foi_mean"]), pct(r["sero_final"]),
          f'{float(r["max_rhat"]):.3f}', num(r["n_divergent"])] for r in a]))

    t = read(d, "stage1_reporting_ratios.csv")
    def ci(r, k): return (f'{sig(r[k+"_mean"])} '
                          f'({sig(r[k+"_q5"])} to {sig(r[k+"_q95"])})')
    S.append(table(
        "Table SY2. Estimated ratios of reporting probability between outcomes "
        "in the 16 municipalities with measured seroprevalence. Numerator and "
        "denominator are paired within the same posterior draw. Values are "
        "posterior means with 90% credible intervals.",
        ["Municipality", "Case / hospitalization", "Case / death",
         "Hospitalization / death"],
        [[r["Municipality"], ci(r, "ratio_case_hosp"),
          ci(r, "ratio_case_death"), ci(r, "ratio_hosp_death")] for r in t]))

    l = read(d, "stage2_loo_and_sigma.csv")
    S.append(table(
        "Table SY3. Leave-one-out prediction error on the log scale and the "
        "resulting prior scale, by extrapolation method.",
        ["Extrapolation", "Municipalities held out", "LOO error, case",
         "LOO error, hospitalization", "LOO error, death",
         "Within-municipality variance, case", "Prior SD, case",
         "Prior SD, hospitalization", "Prior SD, death"],
        [[LABEL.get(r["analysis"], r["analysis"]), r["n_anchors"],
          sig(r["loo_case"], 4), sig(r["loo_hosp"], 4), sig(r["loo_death"], 4),
          sig(r["within_case"], 4), sig(r["sigma_case"], 4),
          sig(r["sigma_hosp"], 4), sig(r["sigma_death"], 4)] for r in l]))

    p = read(d, "stage2_prior_ranges.csv")
    S.append(table(
        "Table SY4. Range of interpolated prior medians across municipalities, "
        "by extrapolation method.",
        ["Extrapolation", "Municipalities", "Case reporting probability",
         "Hospitalization reporting probability", "Death reporting probability"],
        [[LABEL.get(r["analysis"], r["analysis"]), num(r["n_muni"]),
          f'{sig(r["case_lo"])} to {sig(r["case_hi"])}',
          f'{sig(r["hosp_lo"])} to {sig(r["hosp_hi"])}',
          f'{sig(r["death_lo"])} to {sig(r["death_hi"])}'] for r in p]))

    order = [("anchors", "Municipalities with measured seroprevalence"),
             ("main",    "National fit, main analysis"),
             ("sens1",   "National fit, surveillance capacity"),
             ("sens2",   "National fit, eight capitals")]
    S.append(table(
        "Table SY5. Convergence of the fitted models. R-hat is the potential "
        "scale reduction factor, taken as the maximum over the annual force of "
        "infection alone and over all four monitored parameters, the force of "
        "infection and the three reporting probabilities.",
        ["Model", "Municipalities", "Maximum R-hat, force of infection",
         "Above 1.01", "Above 1.05", "Maximum R-hat, all parameters",
         "Above 1.01", "Above 1.05",
         "Municipalities with any divergent transition"],
        [[lab, num(RHAT_ALL[k]["n"]), f'{RHAT_ALL[k]["lam_max"]:.3f}',
          num(RHAT_ALL[k]["lam_01"]), num(RHAT_ALL[k]["lam_05"]),
          f'{RHAT_ALL[k]["all_max"]:.3f}', num(RHAT_ALL[k]["all_01"]),
          num(RHAT_ALL[k]["all_05"]), num(RHAT_ALL[k]["div"])]
         for k, lab in order]))

    n = read(d, "national_susceptible.csv")
    S.append(table(
        "Table SY8. Estimated national CHIKV susceptible population at the end "
        "of 2025 under the main analysis and the two sensitivity analyses. "
        "Credible intervals are obtained by summing the municipality-level "
        "bounds.",
        ["Analysis", "Municipalities", "Municipalities fitted",
         "2015 population (millions)",
         "Susceptible population (millions)", "95% credible interval",
         "Susceptible (%)", "Seroprevalence (%)"],
        [[LABEL.get(r["analysis"], r["analysis"]), num(r["n_municipalities"]),
          num(r["n_fitted"]), mil(r["population_2015"]), mil(r["mean"]),
          f'{mil(r["q2.5_summed"])} to {mil(r["q97.5_summed"])}',
          f'{float(r["susceptible_pct"]):.1f}',
          f'{100 - float(r["susceptible_pct"]):.1f}'] for r in n]))

    # SY6 and SY7 are built only when 41_aggregate_susceptible.R's state and
    # region exports have been copied into the extract directory. Column names
    # are matched by pattern so a rename upstream does not silently drop them.
    def pick(row, *cands):
        for c in cands:
            if c in row and row[c] not in ("", "NA"): return row[c]
        return None

    for tag, key, cap in (
        ("state",  "state",
         "Table SY6. Estimated CHIKV susceptible population at the end of 2025 "
         "by state, under the main analysis and the two sensitivity analyses. "
         "Credible intervals are obtained by summing the municipality-level "
         "bounds."),
        ("region", "region",
         "Table SY7. Estimated CHIKV susceptible population at the end of 2025 "
         "by geographic region, under the main analysis and the two sensitivity "
         "analyses. Credible intervals are obtained by summing the "
         "municipality-level bounds.")):
        rows = []
        for suffix, lab in (("", "Main analysis"),
                            ("_surveil", "Surveillance capacity"),
                            ("_cohort8", "Eight capitals")):
            f = f"susceptible_population_{tag}{suffix}.csv"
            if not os.path.exists(os.path.join(d, f)): continue
            for r in read(d, f):
                mean = pick(r, "mean", "susceptible_total")
                lo   = pick(r, "q2.5_summed", "q2.5", "susceptible_lo")
                hi   = pick(r, "q97.5_summed", "q97.5", "susceptible_hi")
                pop  = pick(r, "population_2015")
                if mean is None or pop is None: continue
                rows.append([lab, r.get(key, ""), r.get("region", ""),
                             num(pick(r, "n_municipalities") or 0),
                             mil(pop), mil(mean),
                             f"{mil(lo)} to {mil(hi)}" if lo and hi else "",
                             f"{float(mean) / float(pop) * 100:.1f}"])
        if rows:
            hdr = ["Analysis", "State" if tag == "state" else "Region"]
            if tag == "state": hdr.append("Region")
            hdr += ["Municipalities", "2015 population (millions)",
                    "Susceptible population (millions)", "95% credible interval",
                    "Susceptible (%)"]
            if tag == "region": rows = [r[:2] + r[3:] for r in rows]
            S.append(table(cap, hdr, rows))

    m = read(d, "method_agreement.csv")
    S.append(table(
        "Table SY11. Agreement between the main analysis and the sensitivity "
        "analyses at the municipal level, for seroprevalence at the end of 2025.",
        ["Comparison", "Municipalities", "Spearman's rank correlation",
         "Pearson correlation", "Median difference (percentage points)"],
        [[LABEL.get(r["comparison"], r["comparison"]), num(r["n"]),
          f'{float(r["spearman_rho"]):.3f}', f'{float(r["pearson_r"]):.3f}',
          f'{float(r["median_diff"]) * 100:.2f}'] for r in m]))
    return S

def main(d, out):
    head = ('<html><head><meta charset="utf-8"><style>\n'
            'body { font-family: "Times New Roman", serif; font-size: 10pt; }\n'
            'table { border-collapse: collapse; }\n'
            'th, td { font-size: 9pt; }\n'
            '.note { color: #7f0000; }\n'
            '</style></head><body>\n\n'
            '<h1>Supplementary tables</h1>\n\n'
            f'<p><i>Built from the extract in {d} by '
            'manuscript/build_tables.py. Point estimates are posterior means.'
            '</i></p>\n\n<hr>\n\n')
    body = "\n\n<hr>\n\n".join(build(d))
    tail = ('\n\n<hr>\n\n<h1 class="note">NOTES FOR THE AUTHOR '
            '(not for submission)</h1>\n\n'
            '<p class="note"><b>Tables SY6, SY7, SY9 and SY10 are not built '
            'here.</b> They need results/susceptible_population_state*.csv, '
            'results/susceptible_population_region*.csv, '
            'results/susceptible_population_municipality*.csv and '
            'results/municipality_threshold_probabilities*.csv, which '
            '41_aggregate_susceptible.R writes but 90_manuscript_numbers.R does '
            'not copy into the extract.</p>\n\n'
            '<p class="note"><b>Table SY5.</b> The four-parameter R-hat columns '
            'are transcribed into build_tables.py from a separate check, '
            'because 90_manuscript_numbers.R records the force of infection '
            'only. Extend that script and the constant can be removed.</p>\n\n'
            '</body></html>\n')
    open(out, "w", encoding="utf-8").write(head + body + tail)
    print("wrote", out)

main(sys.argv[1], sys.argv[2])

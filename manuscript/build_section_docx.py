"""Cut our section out of the collaborators' draft, keeping their formatting.

Takes the shared .docx, drops every paragraph that is not ours, removes the
Word comments, and applies the revisions that follow from the case channel
moving to the laboratory extract. Styles, numbering and fonts are the host
document's own, so the result pastes straight back in.

    python3 manuscript/build_section_docx.py <source.docx> <out.docx>
"""
import re, shutil, sys, zipfile
from xml.etree import ElementTree as ET

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
w = lambda t: f"{{{W}}}{t}"
ET.register_namespace("w", W)

# Paragraph indices in the source, by position among the body's children.
KEEP = [8, 26, 27, 29, 40, 63, 64, 66, 67, 69, 70, 72, 73,
        75, 76, 78, 79, 81, 82, 84, 85]

# Replacement text. A value is a list of (text, bold) segments.
RESULTS = (
    "To estimate municipal-level CHIKV susceptibility in Brazil, we developed "
    "an age-stratified serocatalytic model to estimate CHIKV seroprevalence "
    "using laboratory-confirmed cases, hospitalizations, deaths, and "
    "seroprevalence data from 2015 to 2025. We estimated that CHIKV "
    "seroprevalence was highest in the Northeast and lowest in the South, "
    "corresponding to the lowest susceptibility in the Northeast (60.4%) and "
    "the highest in the South (91.1%; Fig. 4B and 4D; Supplementary Tables "
    "S6–7). Our analysis indicates a national seroprevalence of 25.7% and "
    "estimates that 151.2 million people, representing 74.3% of the 2015 "
    "population (95% credible interval [CrI] 120.3–174.4 million), remained "
    "susceptible to CHIKV infection in Brazil as of 2025 (Supplementary Table "
    "S8). Among the 4,401 municipalities with at least one confirmed case, the "
    "median estimated seroprevalence was 30.0% (Supplementary Fig. S24). We "
    "estimated that 5,093 of 5,570 municipalities were more likely than not to "
    "have more than half of their population remaining susceptible to CHIKV "
    "infection, although for 458 of these the posterior probability lay "
    "between 0.5 and 0.75. Our sensitivity analyses using alternative "
    "approaches to interpolate underreporting factors produced higher national "
    "estimates of the susceptible population, ranging from 158.7 million (95% "
    "CrI 132.9–177.8 million) to 173.4 million (95% CrI 157.3–184.7 million; "
    "Supplementary Figs S27–38). Importantly, the municipal-level estimates "
    "remained highly rank-correlated with the main analysis (Spearman’s "
    "ρ = 0.87 and 0.96, respectively), indicating that the spatial pattern of "
    "susceptibility was robust to the interpolation method (Supplementary Figs "
    "S39–40). Collectively, our results showed nationwide susceptibility "
    "burden at the municipality level in Brazil."
)

CAPTION = [
    ("Figure 4. Estimated CHIKV remaining susceptible population and "
     "seroprevalence in Brazil at the end of 2025. A)", True),
    (" Estimated CHIKV susceptible population for each municipality "
     "(n=5,570), on a log", False),
    ("10", False),
    (" scale. ", False),
    ("B)", True),
    (" Estimated CHIKV susceptible population by state (n=27), colored by "
     "geographic region. Bars are posterior means and error bars are 95% "
     "credible intervals. ", False),
    ("C)", True),
    (" Estimated CHIKV seroprevalence at the municipal level (n=5,570), in "
     "six categories. ", False),
    ("D)", True),
    (" Estimated CHIKV seroprevalence by state (n=27), colored by geographic "
     "region. Bars are posterior means and error bars are 95% credible "
     "intervals. AC=Acre. AL=Alagoas. AM=Amazonas. AP=Amapá. BA=Bahia. "
     "CE=Ceará. ES=Espírito Santo. DF=Distrito Federal (Federal District). "
     "GO=Goiás. MA=Maranhão. MG=Minas Gerais. MS=Mato Grosso do Sul. MT=Mato "
     "Grosso. PA=Pará. PB=Paraíba. PE=Pernambuco. PI=Piauí. PR=Paraná. "
     "RJ=Rio de Janeiro. RN=Rio Grande do Norte. RO=Rondônia. RR=Roraima. "
     "RS=Rio Grande do Sul. SC=Santa Catarina. SE=Sergipe. SP=São Paulo. "
     "TO=Tocantins. CrI, credible interval.", False),
]

DATA = (
    "We obtained laboratory-confirmed chikungunya cases from the laboratory "
    "testing dataset described above, excluding ELISA IgG results because they "
    "indicate past rather than recent infection, and de-duplicating repeated "
    "samples from the same request. We retrieved chikungunya hospitalizations "
    "and deaths from the Sistema de Informação de Agravos de Notificação "
    "between 2013 and 2025, which is the only source that records them; "
    "notifications were defined as confirmed by laboratory testing or by "
    "clinical and epidemiological criteria. Cases were categorized into 5-year "
    "age intervals from 0 to 79 years and a single category for patients aged "
    "80 years and older. Hospitalization has been recorded in the notification "
    "form since 2017 and outcome since 2015, so earlier counts reflect the "
    "absence of a field rather than the absence of events; we therefore "
    "included hospitalization counts in the model likelihood from 2017 and "
    "death counts from 2015. We obtained municipal-level population data by "
    "age group from the Brazilian Ministry of Health data repository (DataSUS) "
    "and used the 2015 age-stratified population as the fixed initial "
    "susceptible population, assuming no births, deaths, aging, or migration."
)

NATIONAL = (
    "The model was fitted separately for 4,385 municipalities with at least "
    "one confirmed chikungunya case, excluding the 16 municipalities fitted in "
    "the previous step. Municipalities with no confirmed cases (n=1,169) were "
    "not fitted in the model and were assigned a force of infection of zero. "
    "At this step, we assigned Poisson likelihoods to reported cases, "
    "hospitalizations, and deaths as a computational simplification. For "
    "parameter estimations, we specified the priors as follows. The annual "
    "force of infection was assigned an exponential prior truncated between 0 "
    "and 1, and the underreporting factor of reported cases was assigned to a "
    "lognormal prior based on the municipal-specific interpolated prior "
    "location and estimated prior scale. Analogous lognormal priors were "
    "assigned to the hospitalization and death underreporting factors. Because "
    "the hospitalizations and deaths were substantially less frequent than "
    "reported cases, we weighted their log likelihood contributions using the "
    "national ratios of total reported cases to total hospitalizations and "
    "total deaths, respectively. These weights were calculated once from "
    "national totals and applied consistently across the municipalities. Full "
    "equations are provided in the Supplemental Materials."
)

SAMPLING = (
    "We fitted the models in Stan, a probabilistic programming platform for "
    "Bayesian statistical modelling, using cmdstanr interface in R. For each "
    "municipality, we ran four chains with 500 warmup and 500 sampling "
    "iterations per chain and assessed the convergence using the potential "
    "scale reduction factor and divergent transition counts. In the "
    "national-level model fitting step, municipalities with a potential scale "
    "reduction factor greater than 1.05 for the force of infection were "
    "refitted with a target acceptance rate of 0.99 and 1,000 warmup "
    "iterations. We retained the refitted model if convergence improved. After "
    "refitting, no monitored parameter exceeded 1.06 among the 4,385 "
    "municipalities, and three remained above 1.05. The two sensitivity "
    "analyses showed comparable convergence, with maximum values of 1.053 and "
    "1.054."
)

REPLACE = {27: RESULTS, 29: CAPTION, 64: DATA, 76: NATIONAL, 85: SAMPLING}

# Smaller edits that keep the paragraph and change one phrase. Accepting the
# revisions leaves a phrase split across runs, so these are applied to the
# paragraph's whole text rather than to one run at a time.
PATCH = {
    79: [("3,806 municipalities", "4,401 municipalities")],
}

COMMENT_TAGS = {w("commentRangeStart"), w("commentRangeEnd")}


def strip_comments(el):
    for parent in el.iter():
        for child in list(parent):
            if child.tag in COMMENT_TAGS:
                parent.remove(child)
            elif child.tag == w("r"):
                if child.find(w("commentReference")) is not None:
                    parent.remove(child)


def accept_revisions(el):
    """Accept every tracked change: keep what was inserted, drop what was
    deleted. The draft carries 474 of them from three authors, and a section
    handed back for pasting should read as settled text."""
    changed = True
    while changed:
        changed = False
        for parent in list(el.iter()):
            for child in list(parent):
                if child.tag == w("del"):
                    parent.remove(child)
                    changed = True
                elif child.tag == w("ins"):
                    at = list(parent).index(child)
                    for k, sub in enumerate(list(child)):
                        parent.insert(at + k, sub)
                    parent.remove(child)
                    changed = True


def set_text(p, segments):
    """Replace a paragraph's content, reusing the first run for its
    formatting. Runs can sit inside revision wrappers, so everything but the
    paragraph properties goes."""
    runs = list(p.iter(w("r")))
    rpr = None
    for r in runs:
        found = r.find(w("rPr"))
        if found is not None:
            rpr = ET.tostring(found)
            break
    for child in list(p):
        if child.tag != w("pPr"):
            p.remove(child)
    for text, bold in segments:
        r = ET.SubElement(p, w("r"))
        if rpr is not None:
            pr = ET.fromstring(rpr)
            for b in pr.findall(w("b")) + pr.findall(w("bCs")):
                pr.remove(b)
            if bold:
                pr.insert(0, ET.Element(w("b")))
            r.append(pr)
        elif bold:
            pr = ET.SubElement(r, w("rPr"))
            ET.SubElement(pr, w("b"))
        t = ET.SubElement(r, w("t"))
        t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        t.text = text


def main(src, out):
    zin = zipfile.ZipFile(src)
    root = ET.fromstring(zin.read("word/document.xml"))
    body = root.find(w("body"))
    paras = body.findall(w("p"))

    keep = {i: paras[i] for i in KEEP}
    for i, p in enumerate(paras):
        if i not in keep:
            body.remove(p)

    for i, p in keep.items():
        strip_comments(p)
        accept_revisions(p)
        if i in REPLACE:
            v = REPLACE[i]
            set_text(p, v if isinstance(v, list) else [(v, False)])
        elif i in PATCH:
            text = "".join(t.text or "" for t in p.iter(w("t")))
            for old, new in PATCH[i]:
                if old not in text:
                    raise SystemExit(f"paragraph {i}: {old!r} not found")
                text = text.replace(old, new)
            set_text(p, [(text, False)])

    doc = ET.tostring(root, encoding="UTF-8", xml_declaration=True)

    drop = {"word/comments.xml", "word/commentsExtended.xml",
            "word/commentsIds.xml", "word/commentsExtensible.xml"}
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            if item.filename in drop:
                continue
            data = zin.read(item.filename)
            if item.filename == "word/document.xml":
                data = doc
            elif item.filename in ("[Content_Types].xml",
                                   "word/_rels/document.xml.rels"):
                text = data.decode("utf-8")
                text = re.sub(r"<Override[^>]*comments[^>]*/>", "", text)
                text = re.sub(r"<Relationship[^>]*comments[^>]*/>", "", text)
                data = text.encode("utf-8")
            zout.writestr(item, data)
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

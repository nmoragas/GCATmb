"""Build paper-v8/Report_v8_three_gradients.html: question, data, audit of the 2D-spectrum revision,
methods (non-standard ones explained), results (from the manuscript), causal-direction plan. Figures embedded."""
import base64, html, os, re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MS = open(os.path.join(ROOT, "Manuscript_v8_three_gradients.md"), encoding="utf-8").read()


def inline(s):
    s = html.escape(s, quote=False).replace("\\*", "\x00")   # protect escaped asterisks (significance marks)
    s = re.sub(r"&lt;(/?)(sup|sub)&gt;", r"<\1\2>", s)          # keep sup/sub tags from the manuscript
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?!\w)", r"<i>\1</i>", s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = s.replace("\x00", "*")
    return s


def img(fn, cap):
    b = base64.b64encode(open(os.path.join(ROOT, "figures", fn), "rb").read()).decode()
    return '<figure><img src="data:image/png;base64,%s" alt="%s"><figcaption>%s</figcaption></figure>' % (b, html.escape(cap), inline(cap))


def md2html(md):
    out, lines, i = [], md.splitlines(), 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1; continue
        m = re.match(r"!\[(.*?)\]\(figures/([^)]+)\)", s)
        if m:
            out.append(img(m.group(2), m.group(1))); i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            hdr = [c.strip() for c in s.strip("|").split("|")]; i += 2; rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")]); i += 1
            t = "<table><thead><tr>" + "".join("<th>%s</th>" % inline(h) for h in hdr) + "</tr></thead><tbody>"
            t += "".join("<tr>" + "".join("<td>%s</td>" % inline(c) for c in r) + "</tr>" for r in rows) + "</tbody></table>"
            out.append(t); continue
        h = re.match(r"^(#{2,4}) (.*)$", s)
        if h:
            lv = len(h.group(1)) + 0
            out.append("<h%d>%s</h%d>" % (lv, inline(h.group(2)), lv)); i += 1; continue
        if s.startswith("- ") or re.match(r"^\d+\. ", s):
            tag = "ul" if s.startswith("- ") else "ol"; items = []
            while i < len(lines) and (lines[i].strip().startswith("- ") if tag == "ul" else re.match(r"^\d+\. ", lines[i].strip())):
                items.append(re.sub(r"^(- |\d+\. )", "", lines[i].strip())); i += 1
            out.append("<%s>%s</%s>" % (tag, "".join("<li>%s</li>" % inline(x) for x in items), tag)); continue
        out.append("<p>%s</p>" % inline(s)); i += 1
    return "\n".join(out)


def section(name):
    m = re.search(r"^## %s\s*$(.*?)(?=^## |\Z)" % re.escape(name), MS, re.S | re.M)
    return m.group(1) if m else ""


AUDIT = """
| Item in the 2D-spectrum revision | Verdict | Evidence |
|---|---|---|
| Variable coding, cohort descriptives, HC3 errors, exact Shapley implementation | **Correct** | Reproduced independently |
| "Diversity" axis is a zero-imputation artefact? (our concern) | **Not an artefact** | PC1–2 reproduced with 455 species present in ≥90% of samples (canonical r 0.996, 0.986) |
| All non-antibiotic medication was PPI/H2-blocker | **Essentially correct** | 198/230 PPI; 230/230 PPI or acid-suppressing drug (independent reviewer was wrong here) |
| Two dimensions are the right summary | **Incomplete** | Three varimax axes replicate in split halves (5th pct congruence ≥0.965); "Dim1" mixes two distinct gradients (r 0.67 with G1, −0.74 with G3); stool-form information lost (CV R² 0.030 vs 0.103) |
| Clusters "barely above" the Gaussian null | **Overstated** | Silhouette 0.062 > null maximum 0.051; bootstrap ARI 0.92 vs 0.67: reproducible but weakly separated |
| 408/488 species associated with Dim1 (LinDA) | **Circular** | 436 of the 488 tested species are among the 502 that built the axes |
| G-computation "population shifts", "largest lever" | **Not informative** | Linear model without interactions: each scenario is β × shift; "two-thirds below upper tertile" is true by construction |
| Bristol and BMI adjusted as confounders, then summed into lifestyle packages | **Invalid framing** | Both are plausible mediators/consequences; diet coefficient itself robust (0.153–0.164) |
| E-values | **Weak** | Computed from arbitrary 1-SD contrasts and residual SD |
| "Zero batch leakage" vs depth | **Nuanced** | Raw depth unrelated (absolute r ≤ 0.01); classified-read fraction correlates with G3 (0.35) because *Bacteroides* is well represented in UHGG — composition, not artefact |
| Text vs output tables | **24 mismatches** | e.g. abstract "ΔAIC +33.0/+32.7/+27.1/+26.2" are differences, not ΔAIC; diet SD 6.5 not 5.7; GMHI labelled "corrected" but original used |
| Causal and public-health language ("drivers", "levers", "stewardship") | **Overreach** | Cross-sectional associations; no temporal analysis |
"""

NONSTD = """
- **Pareto t-ratio (triangle test).** If individuals were mixtures of three end-member community types, the cloud would fill a triangle. The ratio of the convex-hull area to the area of the smallest enclosing triangle is close to 1 for triangular clouds; we compared it with clouds in which the second coordinate was shuffled (which destroys any triangle but keeps the marginal distributions).
- **Split-half replication (Tucker congruence).** The sample was split in two random halves 100 times; rotated axes computed separately in each half were matched, and the cosine similarity of their loadings (congruence) measured whether the same axis appears in independent data. Values above 0.85–0.90 indicate the same axis; we required the 5th percentile across splits to exceed 0.85.
- **Unique variance by block.** The drop in R² when a block of covariates is removed from the full model: the part of variance that only that block explains. It is conservative when blocks are correlated; total R² is compared with a permutation null (outcome shuffled) to show how much is chance.
- **Recovery curves.** For exposures with a known date before sampling (infection episodes in primary care, smoking cessation), we estimated the association by time since the exposure. A shift that is largest soon after exposure and fades with time, or increases with the number of exposures, is expected if the exposure changes the microbiome and is hard to produce by reverse causation.
- **Negative-control exposures.** Injuries and refraction/cataract diagnoses should not change the gut microbiome but share confounding by frailty and healthcare use. An association with them flags confounding; adjusting for healthcare-contact intensity removed it.
"""

PLAN = """
| Proposal | What it establishes | Data needed | Feasibility |
|---|---|---|---|
| EHR refresh to 2025–2026 | Pre-diagnostic microbiome → incident disease (exclude first year) | Same EHR extract, updated | High: linkage already in place |
| Pharmacy dispensing records (ATC, dates) | Dose/duration/recency of antibiotics, PPI, metformin, statins, corticosteroids; replaces infection proxy | Catalan dispensing data for 1,292 | High |
| One-sample Mendelian randomisation | Exposure → microbiome (BMI, smoking, alcohol, lactase persistence PRS) | GCAT genotypes (available) + external GWAS weights | Medium (power limited for small effects) |
| Reverse MR within full GCAT | Microbiome-trait PRS → disease in 19,267 | Microbiome GWAS weights (weak instruments) | Low–medium |
| Repeat stool sampling (n ≈ 300–500) | Within-person change, cross-lagged models; recovery after new exposures | New sampling wave | Medium (cost) |
| Natural experiments 2014–2023 | Before/after contrasts: quitting, metformin/PPI initiation, H. pylori eradication, bariatric surgery | Dated EHR + dispensing | Medium |
| Microbial load (flow cytometry/qPCR on stored stool) | Separates expansion of *Bacteroides* from loss of other taxa; transit vs disturbance | Stored aliquots | Medium |
"""

CSS = """
body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1.5rem;color:#191919;line-height:1.5}
h1{font-size:1.6rem;margin-bottom:.2rem} h2{border-bottom:2px solid #257de0;padding-bottom:.2rem;margin-top:2.2rem}
h3{margin-top:1.6rem} h4{margin-top:1.2rem;color:#333}
table{border-collapse:collapse;width:100%;margin:.8rem 0;font-size:.88rem} th,td{border:1px solid #ddd;padding:.35rem .5rem;vertical-align:top}
th{background:#f3f6fa;text-align:left} tr:nth-child(even) td{background:#fafafa}
figure{margin:1.2rem 0} img{max-width:100%;border:1px solid #eee} figcaption{font-size:.85rem;color:#555;margin-top:.3rem}
.box{background:#f3f6fa;border-left:4px solid #257de0;padding:.8rem 1rem;margin:1rem 0} code{background:#f2f2f2;padding:0 .2rem}
.meta{color:#666;font-size:.9rem}
"""

summary = """
<div class="box">
<p><b>Question.</b> Is the three-cluster description of the GCATmb gut microbiome justified, how is population-level variation organised, which epidemiological factors explain it, and can the cross-sectional data say anything about the direction of the associations?</p>
<p><b>Answer in four points.</b></p>
<ol>
<li><b>Not three types, but three gradients.</b> The microbiome is a single unimodal continuum. The v6 clusters are reproducible sectors of it, not types; there is no triangle of three archetypes. Exactly three rotated axes replicate across random halves of the cohort and are robust to taxonomic level, filtering and distance.</li>
<li><b>Each gradient has its own explanation.</b> G1 (Oscillospirales ↔ <i>Bifidobacterium</i>/<i>Streptococcus</i>) is a stool-form/transit gradient; G2 is the <i>Prevotella</i> gradient (weakly explained: sex, obesity, acid suppressants); G3 (<i>Bacteroides</i> dominance ↔ Christensenellales/methanogens) carries the lifestyle, medication and disease signal.</li>
<li><b>agy's 2D revision is partly right</b> (continuum; <i>Prevotella</i> axis; coding and core regressions correct) but its "diversity" axis merges G1 and G3, its taxon tests are circular, and its G-computation/"levers"/E-value layer adds causal language without information.</li>
<li><b>Direction.</b> Dated primary-care records show a recovery curve of G3 after infection episodes (largest at 0–3 months, gone after 2–5 years, dose–response with number of episodes), robust to adjustment for healthcare contacts, which supports antibiotics → microbiome. A failed negative control (injuries) showed that disease associations need adjustment for care use; after it, long-standing hypertension, diabetes and COPD/asthma remain associated with G3.</li>
<li><b>Applied and functional reading.</b>
<ul>
<li>G1 is a transit–diversity gradient, G2 a <i>Prevotella</i> colonisation state (bimodal, diet-independent) and G3 a disturbance gradient.</li>
<li>Their diagonal H = (G1 − G3)/√2 is a favourable–disturbed score: richness ρ 0.76, and diet, education, adiposity, smoking, antibiotics, acid suppression and disease all align on it. It is also the main host-related direction in redundancy analysis.</li>
<li>Bacterial genes show a complete fermentation chain with H₂ disposal (methanogens, sulfate reducers, acetogens) at the favourable end.</li>
<li>A facultative (Enterobacterales) fermentation axis outside the gradients tracks acid suppressants.</li>
</ul></li>
</ol>
</div>
"""

data = """
<table><thead><tr><th>Source</th><th>Content</th><th>n</th></tr></thead><tbody>
<tr><td>Shotgun metagenomes (UHGG v2.0.2, ConQuR)</td><td>502 species (CLR); 4,518 detected; 3,853 non-defining species ≥10% prevalence</td><td>1,292</td></tr>
<tr><td>HUMAnN 3.9 (unstratified)</td><td>450 MetaCyc pathways; KEGG-ortholog gene families (curated marker genes)</td><td>1,292</td></tr>
<tr><td>Stool questionnaire (REDCap), June 2022 – Dec 2023</td><td>Bristol type, antibiotics/PPI/acid suppressants by recency, laxatives, probiotics, diet-quality score</td><td>1,282</td></tr>
<tr><td>GCAT baseline 2014–2017; follow-up 2018</td><td>measured BMI; 2018 weight; smoking incl. years since quitting; alcohol; physical activity; education</td><td>1,292</td></tr>
<tr><td>EHR (primary care ICD-10 + hospital ICD-9/10), to 31 Dec 2023</td><td>~190,000 dated diagnoses; median first record 2003; 1.1 y median follow-up after sampling</td><td>1,270</td></tr>
</tbody></table>
"""

files = """
<ul>
<li><code>paper-v8/Manuscript_v8_three_gradients.md</code> / <code>.docx</code>; <code>Manuscript_v8_three_gradients_TRACKED_vs_2D.docx</code> (tracked changes against the 2D-spectrum version)</li>
<li><code>paper-v8/figures/</code> Fig1–Fig6 and FigS1–S7; <code>paper-v8/tables/</code> Tables 1–4 and S1–S17 (Table 5 in the manuscript)</li><li><code>paper-v8/explore/GCATmb_exploration_standalone.html</code>: single-file gallery of all exploration figures with the interactive views</li><li><code>paper-v8/interactive/GCATmb_3D_gradients.html</code>: interactive 3D/2D view of participants coloured by covariates, with octant profiles</li>
<li><code>paper-v8/audit_of_2D_revision_review.md</code>: full independent review of the 2D revision (24 text/CSV mismatches listed), with verification notes</li>
<li><code>reanalysis/01–16_*.R</code>: analysis code (data linkage, structure tests, axes, associations, timing, characterisation, diet, exploration figures, marker genes, functional axes, H score)</li>
</ul>
"""

body = ("<h1>GCATmb reanalysis: three continuous gradients, their explanation, and timing evidence on direction</h1>"
        "<p class='meta'>Audit of the 2D-spectrum revision and amended manuscript (v8) · 2026-12-10</p>"
        "<h2>Summary</h2>" + summary +
        "<h2>Data</h2>" + data +
        "<h2>Audit of the 2D-spectrum revision</h2>" + md2html(AUDIT) +
        "<h2>Methods</h2><h3>Overview</h3>" + md2html(section("METHODS")) +
        "<h3>Non-standard methods explained</h3>" + md2html(NONSTD) +
        "<h2>Results</h2>" + md2html(section("RESULTS")) +
        "<h2>Discussion</h2>" + md2html(section("DISCUSSION")) +
        "<h2>Supplementary figures</h2>" + md2html(section("SUPPLEMENTARY FIGURES")) +
        "<h2>Next steps to strengthen inference on direction</h2>" + md2html(PLAN) +
        "<h2>Deliverables</h2>" + files)
doc = "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>GCATmb v8 reanalysis report</title><style>%s</style></head><body>%s</body></html>" % (CSS, body)
open(os.path.join(ROOT, "Report_v8_three_gradients.html"), "w", encoding="utf-8").write(doc)
print("written", len(doc) // 1024, "KB")

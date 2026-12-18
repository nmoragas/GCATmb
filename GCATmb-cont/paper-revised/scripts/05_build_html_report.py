#!/usr/bin/env python3
"""Build a standalone, publication-styled HTML report combining the critique audit,
revised 2D-spectrum manuscript, key tables, and embedded base64 figures."""
import base64
import csv
import html
import os
import re

ROOT = "/home/h501uvma/prj/GCATmb/paper-revised"
FIG_DIR = os.path.join(ROOT, "figures")
TAB_DIR = os.path.join(ROOT, "tables")
MS_PATH = os.path.join(ROOT, "Manuscript_revised_2D_spectrum.md")
OUT_HTML = os.path.join(ROOT, "Revision_Summary_and_Report.html")

def img_b64(fname):
    with open(os.path.join(FIG_DIR, fname), "rb") as fh:
        return "data:image/png;base64," + base64.b64encode(fh.read()).decode("ascii")

def md_inline(s):
    s = html.escape(s)
    # Restore simple math/sup tags we wrote deliberately
    s = s.replace("&lt;sup&gt;", "<sup>").replace("&lt;/sup&gt;", "</sup>")
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*(.+?)\*", r"<em>\1</em>", s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    # Clean basic LaTeX inline symbols for readable HTML
    s = re.sub(r"\$([^$]+)\$", lambda m: clean_tex(m.group(1)), s)
    return s

def clean_tex(expr):
    repl = [
        (r"\Delta\text{AIC}", "&Delta;AIC"),
        (r"\text{ARI}", "ARI"),
        (r"\text{SD/SD}", "SD/SD"),
        (r"\text{SD}", "SD"),
        (r"\text{units/SD}", "units/SD"),
        (r"\text{pts/SD}", "pts/SD"),
        (r"\text{M}", "M"),
        (r"\text{Q67}", "Q67"),
        (r"\text{RR}", "RR"),
        (r"\text{Prevotella}", "<em>Prevotella</em>"),
        (r"\text{Bacteroides}", "<em>Bacteroides</em>"),
        (r"\text{Phocaeicola}", "<em>Phocaeicola</em>"),
        (r"\text{H}_2", "H<sub>2</sub>"),
        (r"\text{CO}_2", "CO<sub>2</sub>"),
        (r"\text{nonlin}", "nonlin"),
        (r"\text{resid}", "resid"),
        (r"\hat{\sigma}", "&sigma;&#770;"),
        (r"\log_{10}", "log<sub>10</sub>"),
        (r"\log_2", "log<sub>2</sub>"),
        (r"\beta", "&beta;"),
        (r"\times", "&times;"),
        (r"\le", "&le;"),
        (r"\ge", "&ge;"),
        (r"\pm", "&plusmn;"),
        (r"\approx", "&approx;"),
        (r"\to", "&rarr;"),
        (r"\text{–}", "&ndash;"),
        (r"\text{ to }", " to "),
        (r"\;", " "),
        (r"\,", " "),
        (r"^\circ", "&deg;"),
        (r"\text{C}", "C"),
        (r"\%", "%"),
    ]
    out = expr
    for a, b in repl:
        out = out.replace(a, b)
    out = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", out)
    out = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", out)
    out = re.sub(r"\^([0-9\-]+)", r"<sup>\1</sup>", out)
    out = re.sub(r"\\text\{([^}]+)\}", r"\1", out)
    return out

def render_md(md_text):
    lines = md_text.splitlines()
    out = []
    i = 0
    in_ul = False
    in_ol = False
    while i < len(lines):
        ln = lines[i]
        stripped = ln.strip()
        if not stripped:
            if in_ul:
                out.append("</ul>"); in_ul = False
            if in_ol:
                out.append("</ol>"); in_ol = False
            i += 1
            continue
        if stripped == "---":
            if in_ul: out.append("</ul>"); in_ul = False
            if in_ol: out.append("</ol>"); in_ol = False
            out.append("<hr/>")
            i += 1
            continue
        # Image
        m_img = re.match(r"!\[(.*?)\]\(figures/([^)]+)\)", stripped)
        if m_img:
            if in_ul: out.append("</ul>"); in_ul = False
            if in_ol: out.append("</ol>"); in_ol = False
            cap, fn = m_img.group(1), m_img.group(2)
            out.append(
                '<figure class="fig-box">'
                '<img src="%s" alt="%s"/>'
                '<figcaption>%s</figcaption>'
                '</figure>' % (img_b64(fn), html.escape(cap), md_inline(cap))
            )
            i += 1
            continue
        # Table
        if stripped.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            if in_ul: out.append("</ul>"); in_ul = False
            if in_ol: out.append("</ol>"); in_ol = False
            hdr = [c.strip() for c in stripped.strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            tbl = ['<div class="tbl-wrap"><table><thead><tr>']
            for h in hdr:
                tbl.append("<th>%s</th>" % md_inline(h))
            tbl.append("</tr></thead><tbody>")
            for r in rows:
                tbl.append("<tr>" + "".join("<td>%s</td>" % md_inline(c) for c in r) + "</tr>")
            tbl.append("</tbody></table></div>")
            out.append("\n".join(tbl))
            continue
        # Headings
        if stripped.startswith("# "):
            out.append("<h1>%s</h1>" % md_inline(stripped[2:]))
            i += 1; continue
        if stripped.startswith("## "):
            title = stripped[3:]
            slug = re.sub(r"[^a-z0-9]+", "-", title.lower()).strip("-")
            out.append('<h2 id="%s">%s</h2>' % (slug, md_inline(title)))
            i += 1; continue
        if stripped.startswith("### "):
            out.append("<h3>%s</h3>" % md_inline(stripped[4:]))
            i += 1; continue
        if stripped.startswith("#### "):
            out.append("<h4>%s</h4>" % md_inline(stripped[5:]))
            i += 1; continue
        # Lists
        if stripped.startswith("- "):
            if in_ol: out.append("</ol>"); in_ol = False
            if not in_ul: out.append("<ul>"); in_ul = True
            out.append("<li>%s</li>" % md_inline(stripped[2:]))
            i += 1; continue
        m_ol = re.match(r"^(\d+)\.\s+(.*)$", stripped)
        if m_ol:
            if in_ul: out.append("</ul>"); in_ul = False
            if not in_ol: out.append("<ol>"); in_ol = True
            out.append("<li>%s</li>" % md_inline(m_ol.group(2)))
            i += 1; continue
        # Paragraph
        if in_ul: out.append("</ul>"); in_ul = False
        if in_ol: out.append("</ol>"); in_ol = False
        out.append("<p>%s</p>" % md_inline(stripped))
        i += 1
    if in_ul: out.append("</ul>")
    if in_ol: out.append("</ol>")
    return "\n".join(out)

audit_rows = [
    ("3 K-means clusters (Sil = 0.062 vs null 0.051; circular PERMANOVA)", "Replaced with 2 orthogonal varimax-rotated species CLR axes (Dim 1 Diversity 9.5%, Dim 2 Prevotella 8.3%); beats 3 clusters at same 2 df on 8/11 outcomes (up to +33 AIC)."),
    ("HUMAnN 3.9 stratified + unstratified double counting (1.36x inflation) & unadjusted batch", "Recomputed on unstratified community totals only (450 pathways, UNMAPPED/UNINTEGRATED excluded) with continuous LinDA + explicit Batch adjustment."),
    ("SCFA/butyrate-producer direction paradox in v6 cluster heatmap", "Resolved via bias-corrected continuous LinDA on ConQuR integer counts (200 genera, 488 species): Dim 1+ = slow-growing Oscillospirales/Christensenellales + Akkermansia + 12/12 methanogenesis pathways; Dim 1- = Enterocloster/Bacteroides + fast-growing Lachnospiraceae."),
    ("Missing Bristol Stool Scale & mislabeled Non-antibiotic medication (100% PPI/H2)", "Integrated REDCap Bristol_mean and disaggregated Abx recency (1m vs 2-3m) + PPI_3m (n = 1,256); confirmed Diet/Obesity/Digestive/Smoking robustness."),
    ("No variance attribution or formal modifiable-factor public-health projection", "Added exact Shapley R2 domain decomposition (Modifiable lifestyle = #1 on Dim 1 at 38.8%-45.8% vs only 11.4% on GMHI) + 1,000-bootstrap cross-sectional G-computation + VanderWeele-Ding E-values."),
    ("Cohort/taxonomy typos (682 vs 679 women, 10.6% urban, 219/73/11 taxonomy, 6.47M reads, duplicated Methods)", "All harmonized against audited core objects (679 women, 86.4% urban, 183 genera/57 families/10 phyla, 24.1M raw read pairs / 19.0M Bracken reads, single Methods section, rarefied integer-count alpha diversity, age/sex-adjusted Aitchison PERMANOVA)."),
]

audit_html = ['<div class="tbl-wrap"><table><thead><tr><th>v6 Audit Critique</th><th>Resolution in Revised 2D-Spectrum Manuscript</th></tr></thead><tbody>']
for a, b in audit_rows:
    audit_html.append("<tr><td>%s</td><td>%s</td></tr>" % (html.escape(a), html.escape(b)))
audit_html.append("</tbody></table></div>")

with open(MS_PATH, "r", encoding="utf-8") as fh:
    ms_body = render_md(fh.read())

page = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>GCATmb Revised Epidemiological Manuscript (2D Spectrum) &amp; Audit Summary</title>
<style>
  :root { --ink:#1f2428; --muted:#57606a; --accent:#257de0; --teal:#00a388; --bg:#ffffff; --soft:#f6f8fa; --border:#e1e4e8; }
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; color: var(--ink); background: #f3f5f8; margin: 0; line-height: 1.6; }
  .wrap { max-width: 1080px; margin: 28px auto; background: var(--bg); padding: 38px 46px; border-radius: 10px; box-shadow: 0 2px 14px rgba(0,0,0,0.06); }
  .banner { background: linear-gradient(120deg, #1b4f8a, #0e7c6b); color: #fff; padding: 24px 28px; border-radius: 8px; margin-bottom: 24px; }
  .banner h1 { color: #fff; margin: 0 0 6px 0; font-size: 1.55rem; border: none; padding: 0; }
  .banner p { margin: 0; opacity: 0.92; font-size: 0.95rem; }
  .kpis { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; margin: 18px 0 24px 0; }
  .kpi { background: var(--soft); border: 1px solid var(--border); border-top: 3px solid var(--accent); border-radius: 6px; padding: 12px 14px; }
  .kpi .val { font-size: 1.35rem; font-weight: 700; color: var(--ink); }
  .kpi .lbl { font-size: 0.78rem; color: var(--muted); margin-top: 2px; }
  .nav { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 22px; padding-bottom: 12px; border-bottom: 1px solid var(--border); }
  .nav a { text-decoration: none; background: var(--soft); color: var(--accent); padding: 5px 11px; border-radius: 16px; font-size: 0.84rem; font-weight: 600; border: 1px solid var(--border); }
  .nav a:hover { background: var(--accent); color: #fff; }
  h1 { font-size: 1.65rem; line-height: 1.3; margin-top: 10px; color: #111; }
  h2 { font-size: 1.32rem; margin-top: 32px; padding-bottom: 6px; border-bottom: 2px solid var(--accent); color: #153e6c; }
  h3 { font-size: 1.08rem; margin-top: 22px; color: #1b4f8a; }
  h4 { font-size: 0.96rem; margin-top: 18px; color: #333; }
  p { margin: 10px 0; }
  ul, ol { margin: 8px 0 12px 22px; }
  li { margin: 5px 0; }
  code { background: #f0f3f7; padding: 1px 5px; border-radius: 4px; font-size: 0.88em; }
  .tbl-wrap { overflow-x: auto; margin: 14px 0 20px 0; }
  table { border-collapse: collapse; width: 100%; font-size: 0.86rem; }
  th { background: #eef3f9; color: #153e6c; text-align: left; padding: 8px 10px; border-bottom: 2px solid #c9d8eb; }
  td { padding: 7px 10px; border-bottom: 1px solid var(--border); vertical-align: top; }
  tr:nth-child(even) td { background: #fafbfd; }
  .fig-box { margin: 22px 0; padding: 14px; background: var(--soft); border: 1px solid var(--border); border-radius: 8px; text-align: center; }
  .fig-box img { max-width: 100%; height: auto; border-radius: 4px; }
  .fig-box figcaption { margin-top: 8px; font-size: 0.86rem; color: var(--muted); text-align: left; }
  .audit-card { background: #f8fbff; border: 1px solid #d0e2f7; border-left: 4px solid var(--accent); border-radius: 6px; padding: 16px 20px; margin-bottom: 26px; }
  hr { border: 0; border-top: 1px solid var(--border); margin: 24px 0; }
  @media (max-width: 780px) { .kpis { grid-template-columns: repeat(2, 1fr); } .wrap { padding: 20px; } }
</style>
</head>
<body>
<div class="wrap">
  <div class="banner">
    <h1>GCATmb Revised Epidemiological Manuscript (2D Continuous Spectrum)</h1>
    <p>Standalone Review &amp; Manuscript Package &middot; N = 1,292 Catalan Adults &middot; Minimal Restructuring of Moragas et al. v6 with Full Audit Fixes, Continuous Taxa/MetaCyc LinDA, Shapley Attribution, and Cross-Sectional G-Computation</p>
  </div>
  <div class="kpis">
    <div class="kpi"><div class="val">8 / 11</div><div class="lbl">Outcomes where 2D spectrum beats 3 clusters at identical 2 df (up to +33 &Delta;AIC)</div></div>
    <div class="kpi"><div class="val">38.8% – 45.8%</div><div class="lbl">Share of Dim 1 explained R&sup2; from Modifiable Lifestyle (#1 block vs 11.4% on GMHI)</div></div>
    <div class="kpi"><div class="val">12 / 12</div><div class="lbl">Archaeal &amp; methanogenesis pathways enriched unidirectionally on Dim 1+ (batch-adj.)</div></div>
    <div class="kpi"><div class="val">+0.173 SD</div><div class="lbl">Projected Dim 1 shift under combined realistic lifestyle package (95% CI 0.104–0.238)</div></div>
  </div>
  <div class="nav">
    <a href="#audit-summary">Audit Fixes</a>
    <a href="#abstract">Abstract</a>
    <a href="#background">Background</a>
    <a href="#methods">Methods</a>
    <a href="#results">Results</a>
    <a href="#discussion">Discussion</a>
    <a href="#conclusions">Conclusions</a>
  </div>
  <div class="audit-card" id="audit-summary">
    <h3 style="margin-top:0;">Critique-by-Critique Resolution (v6 &rarr; Revised 2D Spectrum)</h3>
    %AUDIT_TABLE%
  </div>
  %MS_BODY%
</div>
</body>
</html>
"""

final_html = page.replace("%AUDIT_TABLE%", "\n".join(audit_html)).replace("%MS_BODY%", ms_body)
with open(OUT_HTML, "w", encoding="utf-8") as fh:
    fh.write(final_html)
print("Wrote", OUT_HTML, "size: %.2f MB" % (os.path.getsize(OUT_HTML) / 1e6))

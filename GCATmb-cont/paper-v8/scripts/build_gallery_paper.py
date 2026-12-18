"""Put the current manuscript (Results, supplementary figures; Methods collapsed) into the exploration gallery
paper-v8/explore/index.html, between <!-- PAPER:START --> and <!-- PAPER:END -->, so one page holds what is in the paper (part A)
and the candidates (part B, the hand-written exploration sections). Rerun after every manuscript change; then build_gallery_standalone.py.
Figures are linked (../figures/...) so the standalone builder embeds them."""
import html, os, re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MS = open(os.path.join(ROOT, "Manuscript_v8_three_gradients.md"), encoding="utf-8").read()
IDX = os.path.join(ROOT, "explore", "index.html")

# exploration sections related to each Results subsection (by heading prefix), shown as links under the heading
RELATED = {
    "Study population": [],
    "Gut microbiome variation is a continuum": [("v5", "5 Linked brushing"), ("old", "3D view")],
    "What the three gradients are": [("v4", "4 Composition"), ("v12", "12 Bimodal genera"), ("v13", "13 Co-abundance"), ("v14", "14 G2 & Prevotella species"), ("v15", "15 Prevotella genomes")],
    "Each gradient has a distinct epidemiological profile": [("v2", "2 Effect vectors"), ("v3", "3 Exposure surfaces"), ("v6", "6 RDA")],
    "Habitual diet": [("v3", "3 Exposure surfaces")],
    "Diet in the week before sampling": [],
    "Discretising the gradients": [("v13", "13 Co-abundance")],
    "Timing of exposures": [("v1", "1 Trajectories")],
    "An applied reading of the gradients": [("interp", "Interpretation"), ("v10", "10 H score"), ("v11", "11 CAG-170 check")],
    "Microbial function": [("v7", "7 Function"), ("v8", "8 Fermentation & gas"), ("v9", "9 Functional axes")],
}


def inline(s):   # as in build_report.py
    s = html.escape(s, quote=False).replace("\\*", "\x00")
    s = re.sub(r"&lt;(/?)(sup|sub)&gt;", r"<\1\2>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?!\w)", r"<i>\1</i>", s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    return s.replace("\x00", "*")


def fig(fn, cap):
    tag = '<span class="tag inms">main text</span>' if re.match(r"Figure \d", cap) else '<span class="tag insupp">supplement</span>'
    return '<p class="cap">%s%s</p>\n<a href="../figures/%s"><img src="../figures/%s" alt="%s"></a>' % (tag, inline(cap), fn, fn, html.escape(cap[:40]))


def md2html(md, hshift=0):
    out, lines, i = [], md.splitlines(), 0
    while i < len(lines):
        s = lines[i].strip()
        if not s or s == "---":
            i += 1; continue
        m = re.match(r"!\[(.*?)\]\(figures/([^)]+)\)", s)
        if m:
            out.append(fig(m.group(2), m.group(1))); i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            hdr = [c.strip() for c in s.strip("|").split("|")]; i += 2; rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")]); i += 1
            t = '<table class="ms"><thead><tr>' + "".join("<th>%s</th>" % inline(h) for h in hdr) + "</tr></thead><tbody>"
            t += "".join("<tr>" + "".join("<td>%s</td>" % inline(c) for c in r) + "</tr>" for r in rows) + "</tbody></table>"
            out.append(t); continue
        h = re.match(r"^(#{2,4}) (.*)$", s)
        if h:
            lv = min(len(h.group(1)) + hshift, 6); txt = h.group(2)
            if txt.startswith("Table"):
                out.append('<p class="cap"><span class="tag inms">main text</span>%s</p>' % inline(txt)); i += 1; continue
            out.append("<h%d>%s</h%d>" % (lv, inline(txt), lv)); i += 1; continue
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


# Results split into subsections, each a numbered A-section with links to related exploration sections
res = section("RESULTS")
parts = re.split(r"^### (.*)$", res, flags=re.M)[1:]
body, toc = [], []
for k in range(0, len(parts), 2):
    title, txt = parts[k].strip(), parts[k + 1]
    sid = "a%d" % (k // 2 + 1); toc.append((sid, "A%d %s" % (k // 2 + 1, title)))
    rel = next((v for p, v in RELATED.items() if title.startswith(p)), [])
    link = ('<p class="rel">Related exploration: %s</p>' % ", ".join('<a href="#%s">%s</a>' % (a, html.escape(b)) for a, b in rel)) if rel else ""
    body.append('<h3 id="%s" class="ms">A%d %s</h3>\n%s\n%s' % (sid, k // 2 + 1, inline(title), link, md2html(txt, hshift=1)))
sid = "a%d" % (len(toc) + 1); toc.append((sid, "A%d Supplementary figures" % (len(toc) + 1)))
body.append('<h3 id="%s" class="ms">%s</h3>\n%s' % (sid, toc[-1][1], md2html(section("SUPPLEMENTARY FIGURES"))))

# overview of every item and where it currently sits
figs = re.findall(r"!\[((?:Figure|Figure S)\s?S?\d+)[.:]", MS)
tabs = re.findall(r"^#### (Table \d+)\.", MS, re.M)
# supplementary tables from the tables folder (the text cites some as ranges, e.g. "Table S1–S2")
stabs = sorted({re.match(r"Table(S\d+)", f).group(1) for f in os.listdir(os.path.join(ROOT, "tables")) if re.match(r"TableS\d+", f)}, key=lambda x: int(x[1:]))
expl = re.findall(r'<h2 id="(v\d+)">(.*?)(?:<span|</h2>)', open(IDX, encoding="utf-8").read())
ov = ['<table class="ov"><tr><th>Where now</th><th>Items</th></tr>',
      '<tr><td><span class="tag inms">main text</span></td><td>%s</td></tr>' % ", ".join(sorted([f for f in figs if not f.startswith("Figure S")], key=lambda x: int(x.split()[-1])) + tabs),
      '<tr><td><span class="tag insupp">supplement</span></td><td>%s; tables %s (CSV in paper-v8/tables)</td></tr>' % (", ".join(sorted([f for f in figs if f.startswith("Figure S")], key=lambda x: int(x[8:]))), ", ".join(stabs)),
      '<tr><td><span class="tag cand">candidates</span></td><td>%s</td></tr></table>' % ", ".join('<a href="#%s">%s</a>' % (a, html.escape(b.strip())) for a, b in expl)]

methods = md2html(section("METHODS"), hshift=1)
block = """<!-- PAPER:START -->
<h2 id="overview">Overview: what is in the manuscript and what is a candidate</h2>
<p>Part A reproduces the Results of the current manuscript (<code>paper-v8/Manuscript_v8_three_gradients.md</code>) with its figures and tables, unchanged (rebuilt by <code>paper-v8/scripts/build_gallery_paper.py</code>). Part B holds the exploration sections, which are not in the manuscript. Under each part-A heading, "Related exploration" links the part-B sections that could extend or replace it.</p>
%s
<h2 id="partA">Part A. Current manuscript: Results</h2>
<nav>%s</nav>
<details><summary><b>Methods of the manuscript</b> (click to expand)</summary>
%s
</details>
%s
<h2 id="partB">Part B. Exploration: candidates for the manuscript</h2>
<!-- PAPER:END -->""" % ("\n".join(ov), "".join('<a href="#%s">%s</a>' % (a, html.escape(b)) for a, b in toc), methods, "\n".join(body))

s = open(IDX, encoding="utf-8").read()
if "<!-- PAPER:START -->" in s:
    s = re.sub(r"<!-- PAPER:START -->.*?<!-- PAPER:END -->", lambda m: block, s, flags=re.S)
else:   # first run: insert before the interpretation section (start of the exploration part)
    s = s.replace('<h2 id="interp">', block + '\n<h2 id="interp">', 1)
open(IDX, "w", encoding="utf-8").write(s)
print("results subsections:", len(toc) - 1, " figures:", len(figs), " tables:", len(tabs), " exploration sections:", len(expl))

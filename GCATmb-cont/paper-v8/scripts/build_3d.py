# Build a self-contained interactive 3D/2D view of the three gradients (plotly.js embedded; works offline).
import csv, json, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
PLOTLY = "/share/apps/common/R/4.5.1/lib64/R/library/plotly/htmlwidgets/lib/plotlyjs/plotly-latest.min.js"
pts = json.load(open(os.path.join(ROOT, "reanalysis/out/10_points.json")))
prof = list(csv.DictReader(open(os.path.join(ROOT, "reanalysis/out/10_octant_profiles.csv"))))
out = os.path.join(ROOT, "paper-v8/interactive/GCATmb_3D_gradients.html")
# biplot arrows (11_biplots.R): genera with mean relative abundance >= 0.1% and host characteristics; [name, type, r_G1, r_G2, r_G3]
ARR = [[r["variable"], r["type"], float(r["G1"]), float(r["G2"]), float(r["G3"])] for r in csv.DictReader(open(os.path.join(ROOT, "reanalysis/out/11_biplot_correlations.csv")))
       if r["type"] == "covariate" or float(r["mean_rel"]) >= 1e-3]
NGEN = sum(a[1] == "genus" for a in ARR)

# variable catalogue: type and, for categorical, fixed level order (colour follows the level, never its rank)
VARS = [
  ("octant", "cat", ["G1- G2- G3-", "G1- G2- G3+", "G1- G2+ G3-", "G1- G2+ G3+", "G1+ G2- G3-", "G1+ G2- G3+", "G1+ G2+ G3-", "G1+ G2+ G3+"], "Octant (high/low on each gradient)"),
  ("kmeans_k3", "cat", ["group 1", "group 2", "group 3"], "k-means, k = 3"),
  ("kmeans_k4", "cat", ["group %d" % i for i in range(1, 5)], "k-means, k = 4"),
  ("kmeans_k5", "cat", ["group %d" % i for i in range(1, 6)], "k-means, k = 5"),
  ("kmeans_k6", "cat", ["group %d" % i for i in range(1, 7)], "k-means, k = 6"),
  ("cluster_v6", "cat", None, "Original v6 clusters (k-means, k = 3)"),
  ("bristol", "num", None, "Bristol stool form"),
  ("antibiotics", "cat", ["none", "1-3m", "<=1m"], "Antibiotics (self-report)"),
  ("infection_last_years", "num", None, "Years since last infection episode (EHR)"),
  ("acid_suppressant", "cat", ["no", "yes"], "PPI / acid suppressant"),
  ("laxative", "cat", ["no", "yes"], "Laxative"),
  ("bmi_cat", "cat", ["normal", "overweight", "obese"], "BMI category"),
  ("smoking", "cat", ["never", "former", "current"], "Smoking"),
  ("diet_score", "num", None, "Diet score (stool questionnaire, SD)"),
  ("prudent_diet", "num", None, "Prudent diet pattern (FFQ 2018, SD)"),
  ("hypertension", "cat", ["no", "yes"], "Hypertension"),
  ("diabetes", "cat", ["no", "yes"], "Diabetes"),
  ("digestive_disease", "cat", ["no", "yes"], "Digestive disease"),
  ("age", "num", None, "Age (years)"),
  ("sex", "cat", None, "Sex"),
  ("shannon", "num", None, "Shannon diversity"),
  ("log10_Prevotella_Bacteroides", "num", None, "log10 Prevotella/Bacteroides"),
  ("G4_Bifidobacterium", "num", None, "Exploratory 4th axis (Bifidobacterium +)"),
]
for i, (k, t, lv, lab) in enumerate(VARS):
    if t == "cat" and lv is None:
        VARS[i] = (k, t, sorted({v for v in pts[k] if v is not None}), lab)
cats = {k: lv for k, t, lv, _ in VARS if t == "cat"}
print({k: v for k, v in cats.items()})

cols = ["octant", "n", "age", "male", "bristol", "laxative", "abx_3m", "infection_1y", "ppi", "obese", "current_smoker",
        "diet_score", "prudent_diet", "hypertension", "diabetes", "digestive", "shannon", "G4_bifido"]
pct = {"male", "laxative", "abx_3m", "infection_1y", "ppi", "obese", "current_smoker", "hypertension", "diabetes", "digestive"}
def fmt(c, v):
    if c == "octant": return v
    x = float(v)
    return "%d" % x if c == "n" else ("%.0f%%" % (100 * x) if c in pct else "%.2f" % x)
table = "<table><thead><tr>" + "".join("<th>%s</th>" % c.replace("_", " ") for c in cols) + "</tr></thead><tbody>" + \
        "".join("<tr>" + "".join("<td>%s</td>" % fmt(c, r[c]) for c in cols) + "</tr>" for r in prof) + "</tbody></table>"

html = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GCATmb: three gradients in 3D</title>
<style>
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:#191919;margin:0;padding:1.2rem 2rem;max-width:1300px}
h1{font-size:1.3rem;margin:.2rem 0} p{line-height:1.45;font-size:.92rem;color:#333}
.ctl{display:flex;gap:1.2rem;align-items:center;flex-wrap:wrap;margin:.6rem 0;font-size:.9rem}
select{font-size:.9rem;padding:.2rem .4rem} #plot{width:100%;height:720px;border:1px solid #e6e6e6;border-radius:6px}
table{border-collapse:collapse;font-size:.8rem;margin:.6rem 0} th,td{border:1px solid #ddd;padding:.25rem .45rem;text-align:right} th{background:#f6f6f6} td:first-child{text-align:left;white-space:nowrap}
.note{font-size:.82rem;color:#555}
</style><script>@@PLOTLYJS@@</script></head><body>
<h1>GCATmb: 1,292 participants in the space of the three gradients</h1>
<p><b>G1</b> (transit): negative = <i>Bifidobacterium</i>, <i>Streptococcus</i>, <i>Blautia</i> (looser stools); positive = slow-growing Oscillospirales, higher richness (firmer stools).
<b>G2</b>: positive = <i>Prevotella</i>; negative = <i>Bacteroides</i>/<i>Alistipes</i>/<i>Akkermansia</i>.
<b>G3</b> (disturbance): positive = <i>Bacteroides</i>/<i>Phocaeicola</i> dominance; negative = Christensenellales and methanogens.
All scores are standardised (SD units). 3D: drag to rotate, scroll to zoom. 2D: drag a box to zoom, scroll to zoom, double-click to reset; click legend entries to hide or isolate groups.</p>
<div class="ctl"><label>Colour by <select id="var"></select></label>
<label>View <select id="view"><option value="3d">3D</option><option value="12">G1 × G2</option><option value="13">G1 × G3</option><option value="23">G2 × G3</option></select></label>
<label><input type="checkbox" id="cuts"> show octant cuts (medians)</label></div>
<div class="ctl"><label><input type="checkbox" id="agen"> genus arrows</label>
<label>number of genera <select id="ngen"><option>10</option><option selected>20</option><option>40</option><option value="9999">all (@@NGEN@@)</option></select></label>
<label><input type="checkbox" id="acov"> host-characteristic arrows</label></div>
<div id="plot"></div>
<p class="note">Numeric variables use a blue–grey–red scale centred on the median (blue = low, red = high; limits at the 2nd and 98th percentiles); missing values in light grey. Categorical exposures: the most frequent level is grey and drawn underneath; legend gives n and mean gradient scores per level, and the legend title the share of the variance of each gradient explained by the variable (eta squared, unadjusted). Numeric variables: colour-bar title gives Pearson r with each gradient.
Octants are a descriptive reading aid: 48% of participants lie within 0.25 SD of at least one cut.<br>Arrows (biplot): <span style="color:#1757ac">blue, italic</span> = genera (mean relative abundance ≥ 0.1%), length = correlation of genus CLR with the gradients × 3 (so r = 1 reaches 3 SD); <span style="color:#d45a1a">orange, bold</span> = host characteristics, correlation × 7.5 (2.5 times the genus scale, because host correlations are small, ≤ 0.29). Genera shown are those with the longest arrows in the current view. Hover an arrow tip for the correlations. Arrows pointing the same way are positively correlated.</p>
<h2 style="font-size:1.05rem">Octant profiles (mean or %)</h2>@@TABLE@@
<script>
const P = @@POINTS@@, VARS = @@VARSJSON@@, ARR = @@ARR@@;
const CAT = ["#257de0","#f47230","#00b894","#f2a600","#ee7fac","#008a17","#6a4ce2","#ec4647"];
const CLU = {"High diversity":"#f2a600","Intermediate diversity":"#6a4ce2","Low diversity":"#ec4647"};
const BIN = {"no":"#c9c9c9","yes":"#257de0"};
const DIV = [[0,"#1757ac"],[0.25,"#6aabf1"],[0.5,"#d4d4d4"],[0.75,"#f08a8b"],[1,"#c42a2b"]];
const q = (a, p) => { const s = a.slice().sort((x, y) => x - y); return s[Math.min(s.length - 1, Math.max(0, Math.round(p * (s.length - 1))))]; };
const sel = document.getElementById("var");
VARS.forEach(v => { const o = document.createElement("option"); o.value = v[0]; o.textContent = v[3]; sel.appendChild(o); });
const N = P.G1.length;
function hover(i, k) { return "octant " + P.octant[i] + "<br>cluster " + P.cluster_v6[i] + "<br>" + k + ": " + (P[k][i] === null ? "NA" : P[k][i]) +
  "<br>G1 " + P.G1[i] + " · G2 " + P.G2[i] + " · G3 " + P.G3[i]; }
function traces() {
  const k = sel.value, vd = VARS.find(v => v[0] === k), view = document.getElementById("view").value, is3 = view === "3d";
  const ax = is3 ? ["G1","G2","G3"] : ["G" + view[0], "G" + view[1]];
  const base = (idx, extra) => { const t = Object.assign({ x: idx.map(i => P[ax[0]][i]), y: idx.map(i => P[ax[1]][i]), text: idx.map(i => hover(i, k)),
      hoverinfo: "text", mode: "markers", type: is3 ? "scatter3d" : "scattergl" }, extra);
    if (is3) t.z = idx.map(i => P[ax[2]][i]); return t; };
  const all = [...Array(N).keys()], tr = [], fade = document.getElementById("agen").checked || document.getElementById("acov").checked;
  if (vd[1] === "num") {
    const ok = all.filter(i => P[k][i] !== null), na = all.filter(i => P[k][i] === null);
    if (na.length) tr.push(base(na, { name: "missing", marker: { size: is3 ? 2.5 : 4, color: "#d9d9d9" } }));
    const v = ok.map(i => P[k][i]), lo = q(v, .02), hi = q(v, .98), mid = q(v, .5);
    tr.push(base(ok, { name: vd[3], showlegend: false, marker: { size: is3 ? 3 : 5, color: v, colorscale: DIV, cmin: lo, cmax: hi, cmid: mid, opacity: fade ? .35 : .9,
      colorbar: { title: { text: vd[3] + "<br>r: " + assoc(k, vd).map((r, j) => G[j] + " " + f2(r)).join(" · "), side: "right" }, thickness: 12 } } }));
  } else {
    // most frequent level in grey (drawn first, underneath) for exposures; partitions keep all colours
    const cnt = vd[2].map(lv => all.filter(i => P[k][i] === lv).length), top = PART.has(k) ? -1 : cnt.indexOf(Math.max(...cnt));
    let slot = 0; const col = vd[2].map((lv, j) => k === "cluster_v6" ? (CLU[lv] || CAT[j]) : (j === top ? GREY : CAT[(slot++) % 8]));
    const order = vd[2].map((lv, j) => j).sort((a, b) => (b === top) - (a === top));
    order.forEach(j => { const lv = vd[2][j], idx = all.filter(i => P[k][i] === lv);
      const m = G.map(g => mean(idx.map(i => P[g][i])));
      tr.push(base(idx, { name: lv + " (n=" + idx.length + "; mean G1 " + f2(m[0]) + ", G2 " + f2(m[1]) + ", G3 " + f2(m[2]) + ")",
                          marker: { size: is3 ? 3 : 5, color: col[j], opacity: fade ? .35 : (j === top ? .6 : .9) } })); });
    const na = all.filter(i => P[k][i] === null); if (na.length) tr.push(base(na, { name: "missing", marker: { size: is3 ? 2.5 : 4, color: "#d9d9d9" } }));
  }
  return { tr, is3, ax, k, vd };
}
const CI = { G1: 2, G2: 3, G3: 4 };
const PART = new Set(["octant", "kmeans_k3", "kmeans_k4", "kmeans_k5", "kmeans_k6", "cluster_v6"]);   // partitions: no reference level, all coloured
const GREY = "#c9c9c9", G = ["G1", "G2", "G3"];
const mean = a => a.reduce((x, y) => x + y, 0) / a.length;
// marginal association of a variable with each gradient: eta^2 for categorical, Pearson r for numeric
function assoc(k, vd) { const ok = [...Array(N).keys()].filter(i => P[k][i] !== null);
  if (vd[1] === "num") return G.map(g => { const x = ok.map(i => P[k][i]), y = ok.map(i => P[g][i]), mx = mean(x), my = mean(y);
    let sxy = 0, sxx = 0, syy = 0; x.forEach((v, j) => { sxy += (v - mx) * (y[j] - my); sxx += (v - mx) ** 2; syy += (y[j] - my) ** 2; }); return sxy / Math.sqrt(sxx * syy); });
  return G.map(g => { const y = ok.map(i => P[g][i]), my = mean(y), sst = y.reduce((a, v) => a + (v - my) ** 2, 0);
    const ssb = vd[2].reduce((a, lv) => { const yy = ok.filter(i => P[k][i] === lv).map(i => P[g][i]); return yy.length ? a + yy.length * (mean(yy) - my) ** 2 : a; }, 0);
    return ssb / sst; }); }
const f2 = v => (v >= 0 ? "+" : "−") + Math.abs(v).toFixed(2);
function arrows(is3, ax, tr) {
  const add = (list, col, sc, fmt) => { if (!list.length) return;
    const X = [], Y = [], Z = [], tx = [], ty = [], tz = [], lab = [], hov = [];
    list.forEach(a => { const v = ax.map(g => a[CI[g]] * sc);
      X.push(0, v[0], null); Y.push(0, v[1], null); if (is3) Z.push(0, v[2], null);
      tx.push(v[0]); ty.push(v[1]); if (is3) tz.push(v[2]); lab.push(fmt(a[0]));
      hov.push((a[1] === "genus" ? "<i>" + a[0] + "</i>" : "<b>" + a[0] + "</b>") + "<br>r with G1 " + a[2].toFixed(2) + " · G2 " + a[3].toFixed(2) + " · G3 " + a[4].toFixed(2)); });
    const ln = { x: X, y: Y, mode: "lines", line: { color: col, width: is3 ? 4 : 2 }, hoverinfo: "skip", showlegend: false, type: is3 ? "scatter3d" : "scatter" };
    const lb = { x: tx, y: ty, mode: "text", text: lab, hovertext: hov, hoverinfo: "text", textfont: { size: 11, color: "#191919" }, textposition: "top center",
                 showlegend: false, type: is3 ? "scatter3d" : "scatter" };
    if (is3) { ln.z = Z; lb.z = tz;
      const n = list.map(a => Math.hypot(a[2], a[3], a[4]) || 1);
      tr.push({ type: "cone", x: tx, y: ty, z: tz, u: list.map((a, i) => a[2] / n[i]), v: list.map((a, i) => a[3] / n[i]), w: list.map((a, i) => a[4] / n[i]),
                anchor: "tip", sizemode: "absolute", sizeref: 0.22, colorscale: [[0, col], [1, col]], showscale: false, hoverinfo: "skip" }); }
    else { lb.mode = "markers+text"; lb.marker = { size: 5, color: col }; }
    tr.push(ln, lb); };
  const len = a => Math.hypot(...ax.map(g => a[CI[g]]));
  if (document.getElementById("agen").checked) {
    const g = ARR.filter(a => a[1] === "genus").sort((a, b) => len(b) - len(a)).slice(0, +document.getElementById("ngen").value);
    add(g, "#1757ac", 3, t => "<i>" + t + "</i>"); }
  if (document.getElementById("acov").checked) add(ARR.filter(a => a[1] === "covariate"), "#f47230", 7.5, t => "<b>" + t + "</b>");
}
function draw() {
  const { tr, is3, ax, k, vd } = traces(), cuts = document.getElementById("cuts").checked;
  arrows(is3, ax, tr);
  const axl = a => ({ title: { text: a }, zeroline: false, gridcolor: "#e6e6e6" });
  const layout = { margin: { l: 50, r: 10, t: 10, b: 40 }, legend: { orientation: "h", y: -0.05 }, paper_bgcolor: "#fff", plot_bgcolor: "#fff", uirevision: "keep", dragmode: is3 ? "turntable" : "zoom" };
  if (vd[1] === "cat") layout.legend.title = { text: "<b>" + vd[3] + "</b>  ·  variance of each gradient explained (η²): " + assoc(k, vd).map((e, j) => G[j] + " " + (100 * e).toFixed(1) + "%").join(", ") + "<br>" };
  if (is3) { layout.scene = { xaxis: axl("G1 (transit; + Oscillospirales)"), yaxis: axl("G2 (+ Prevotella)"), zaxis: axl("G3 (+ Bacteroides dominance)"), aspectmode: "cube" };
    if (cuts) { const r = [-3.5, 3.5];
      tr.push({ type: "mesh3d", x: [0,0,0,0], y: [r[0],r[1],r[1],r[0]], z: [r[0],r[0],r[1],r[1]], i: [0,0], j: [1,2], k: [2,3], color: "#888", opacity: .08, hoverinfo: "skip", showlegend: false });
      tr.push({ type: "mesh3d", x: [r[0],r[1],r[1],r[0]], y: [0,0,0,0], z: [r[0],r[0],r[1],r[1]], i: [0,0], j: [1,2], k: [2,3], color: "#888", opacity: .08, hoverinfo: "skip", showlegend: false });
      tr.push({ type: "mesh3d", x: [r[0],r[1],r[1],r[0]], y: [r[0],r[0],r[1],r[1]], z: [0,0,0,0], i: [0,0], j: [1,2], k: [2,3], color: "#888", opacity: .08, hoverinfo: "skip", showlegend: false }); } }
  else { layout.xaxis = axl(ax[0]); layout.yaxis = Object.assign(axl(ax[1]), { scaleanchor: "x" });
    if (cuts) layout.shapes = [{ type: "line", x0: 0, x1: 0, yref: "paper", y0: 0, y1: 1, line: { color: "#888", dash: "dot" } },
                               { type: "line", y0: 0, y1: 0, xref: "paper", x0: 0, x1: 1, line: { color: "#888", dash: "dot" } }]; }
  Plotly.react("plot", tr, layout, { displaylogo: false, responsive: true, scrollZoom: true });
}
["var", "view", "cuts", "agen", "ngen", "acov"].forEach(id => document.getElementById(id).addEventListener("change", draw)); draw();
</script></body></html>"""
# fill data placeholders first and insert plotly.js last: its code contains words such as POINTS
html = html.replace("@@POINTS@@", json.dumps(pts)).replace("@@ARR@@", json.dumps(ARR)).replace("@@NGEN@@", str(NGEN)).replace("@@VARSJSON@@", json.dumps(VARS)).replace("@@TABLE@@", table)
html = html.replace("@@PLOTLYJS@@", open(PLOTLY, encoding="utf-8").read())
os.makedirs(os.path.dirname(out), exist_ok=True)
open(out, "w", encoding="utf-8").write(html)
print("written", out, round(os.path.getsize(out) / 1e6, 1), "MB")

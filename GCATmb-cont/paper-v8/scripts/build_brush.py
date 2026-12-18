# Linked-brushing view: three gradient planes; a lasso/box selection in any plane highlights the same people in all three
# and fills a profile table (selection vs rest, standardised differences). plotly.js embedded last (works offline).
import json, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
PLOTLY = "/share/apps/common/R/4.5.1/lib64/R/library/plotly/htmlwidgets/lib/plotlyjs/plotly-latest.min.js"
pts = json.load(open(os.path.join(ROOT, "reanalysis/out/10_points.json")))
out = os.path.join(ROOT, "paper-v8/interactive/GCATmb_linked_brushing.html")

# profile rows: [label, key, kind, level]; categorical rows report the share of one level (reference levels omitted)
ROWS = [
  ["Age (years)", "age", "num", None], ["Male", "sex", "lvl", "Male"], ["Bristol stool form", "bristol", "num", None],
  ["Laxative", "laxative", "lvl", "yes"], ["Antibiotics ≤1 m", "antibiotics", "lvl", "<=1m"], ["Antibiotics 1-3 m", "antibiotics", "lvl", "1-3m"],
  ["Infection ≤1 y (EHR)", "infection_last_years", "le1", None], ["Acid suppressant", "acid_suppressant", "lvl", "yes"],
  ["Obese", "bmi_cat", "lvl", "obese"], ["Overweight", "bmi_cat", "lvl", "overweight"], ["Current smoker", "smoking", "lvl", "current"],
  ["Former smoker", "smoking", "lvl", "former"], ["Diet score (SD)", "diet_score", "num", None], ["Prudent diet, FFQ (SD)", "prudent_diet", "num", None],
  ["Hypertension", "hypertension", "lvl", "yes"], ["Diabetes", "diabetes", "lvl", "yes"], ["Digestive disease", "digestive_disease", "lvl", "yes"],
  ["Shannon diversity", "shannon", "num", None], ["log10 Prevotella/Bacteroides", "log10_Prevotella_Bacteroides", "num", None],
  ["4th axis (Bifidobacterium +)", "G4_Bifidobacterium", "num", None],
]
sex_levels = sorted({v for v in pts["sex"] if v})
if "Male" not in sex_levels:                          # use whatever the second sex level is called
    ROWS[1][3] = sex_levels[-1]
P = {k: pts[k] for k in ["G1", "G2", "G3"] + sorted({r[1] for r in ROWS})}

html = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GCATmb: linked brushing across gradient planes</title>
<style>
body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:#191919;margin:0;padding:1.2rem 2rem;max-width:1500px}
h1{font-size:1.3rem;margin:.2rem 0} p{line-height:1.45;font-size:.92rem;color:#333;max-width:1100px}
.row{display:grid;grid-template-columns:repeat(3,1fr);gap:.6rem} .pl{height:430px;border:1px solid #e6e6e6;border-radius:6px}
.ctl{display:flex;gap:1rem;align-items:center;margin:.6rem 0;font-size:.9rem} button{font-size:.85rem;padding:.25rem .7rem;cursor:pointer}
#sum{font-weight:600} table{border-collapse:collapse;font-size:.85rem;margin-top:.5rem;min-width:760px}
th,td{padding:.25rem .6rem;border-bottom:1px solid #eee;text-align:right} th{background:#fafafa;font-weight:600} td:first-child,th:first-child{text-align:left}
.bar{display:inline-block;height:9px;border-radius:2px;vertical-align:middle} .num{font-variant-numeric:tabular-nums}
</style><script>@@PLOTLYJS@@</script></head><body>
<h1>Linked brushing across the three gradient planes</h1>
<p>Each dot is one participant (n = @@N@@). Draw a lasso or box in any plane (lasso is the default drag tool; box is in the toolbar): the same people are highlighted
in the other two planes and the table compares them with everyone else. Standardised difference (SMD) = difference in means or proportions divided by the pooled SD;
|SMD| ≥ 0.2 is a small but visible difference. Rows are sorted by |SMD|. Double-click a plane or press <i>Clear</i> to reset.</p>
<div class="ctl"><button id="clr">Clear selection</button><span id="sum">No selection: draw a lasso in any plane.</span></div>
<div class="row"><div id="p0" class="pl"></div><div id="p1" class="pl"></div><div id="p2" class="pl"></div></div>
<div id="tab"></div>
<script>
const P = @@POINTS@@, ROWS = @@ROWS@@, N = P.G1.length;
const PL = [["G1","G3"],["G2","G3"],["G1","G2"]];
const LAB = {G1:"G1 transit (+ slow, Oscillospirales)", G2:"G2 (+ Prevotella)", G3:"G3 (+ Bacteroides dominance)"};
const idx = Array.from({length:N}, (_, i) => i);
let sel = null;
function trace(a, b){ return {type:"scattergl", mode:"markers", x:P[a], y:P[b], customdata:idx, hoverinfo:"skip",
  marker:{size:4, color:"#257de0", opacity:.45}, selected:{marker:{color:"#f47230", opacity:.9, size:5}}, unselected:{marker:{color:"#bdbdbd", opacity:.18}}}; }
function layout(a, b){ return {margin:{l:55,r:10,t:10,b:45}, dragmode:"lasso", hovermode:false, showlegend:false,
  xaxis:{title:{text:LAB[a], font:{size:12}}, zeroline:false, gridcolor:"#eee"}, yaxis:{title:{text:LAB[b], font:{size:12}}, zeroline:false, gridcolor:"#eee", scaleanchor:"x"},
  plot_bgcolor:"white"}; }
const divs = PL.map((p, i) => document.getElementById("p" + i));
PL.forEach((p, i) => { Plotly.newPlot(divs[i], [trace(p[0], p[1])], layout(p[0], p[1]), {responsive:true, displaylogo:false, scrollZoom:true});
  divs[i].on("plotly_selected", e => { if (!e || !e.points) return; apply(e.points.map(q => q.customdata), i); });
  divs[i].on("plotly_deselect", () => apply(null, -1)); });
document.getElementById("clr").onclick = () => apply(null, -1);
function apply(s, from){
  sel = (s && s.length) ? s : null;
  divs.forEach((d, i) => { if (i !== from) Plotly.restyle(d, {selectedpoints:[sel]}); });
  if (!sel && from >= 0) Plotly.restyle(divs[from], {selectedpoints:[null]});
  render(); }
function val(r, i){ const v = P[r[1]][i]; if (v === null || v === undefined) return null;
  if (r[2] === "num") return v; if (r[2] === "le1") return v <= 1 ? 1 : 0; return v === r[3] ? 1 : 0; }
function stats(r, ids){ let n = 0, s = 0, ss = 0; for (const i of ids){ const v = val(r, i); if (v === null) continue; n++; s += v; ss += v * v; }
  const m = n ? s / n : NaN; return {n:n, m:m, v:n > 1 ? (ss - n * m * m) / (n - 1) : NaN}; }
function fmt(r, x){ return isNaN(x) ? "–" : (r[2] === "num" ? x.toFixed(2) : (100 * x).toFixed(0) + "%"); }
function render(){
  const el = document.getElementById("tab"), sm = document.getElementById("sum");
  if (!sel){ el.innerHTML = ""; sm.textContent = "No selection: draw a lasso in any plane."; return; }
  const inS = new Uint8Array(N); sel.forEach(i => inS[i] = 1); const rest = idx.filter(i => !inS[i]);
  const mean = (k, ids) => ids.reduce((a, i) => a + P[k][i], 0) / ids.length;
  sm.textContent = "Selected " + sel.length + " (" + (100 * sel.length / N).toFixed(1) + "%); mean G1 " + mean("G1", sel).toFixed(2) + ", G2 " + mean("G2", sel).toFixed(2) + ", G3 " + mean("G3", sel).toFixed(2);
  const out = ROWS.map(r => { const a = stats(r, sel), b = stats(r, rest); const sd = Math.sqrt((a.v + b.v) / 2);
    return {r:r, a:a, b:b, smd:sd > 0 ? (a.m - b.m) / sd : NaN}; }).sort((x, y) => (Math.abs(y.smd) || 0) - (Math.abs(x.smd) || 0));
  let h = "<table><thead><tr><th>Characteristic</th><th>Selection</th><th>Rest</th><th>SMD</th><th style='text-align:left'>(−1 … +1)</th></tr></thead><tbody>";
  for (const o of out){ const w = Math.min(Math.abs(o.smd) || 0, 1) * 70, c = o.smd > 0 ? "#c42a2b" : "#1757ac";
    h += "<tr><td>" + o.r[0] + "</td><td class='num'>" + fmt(o.r, o.a.m) + "</td><td class='num'>" + fmt(o.r, o.b.m) + "</td><td class='num'>" + (isNaN(o.smd) ? "–" : o.smd.toFixed(2)) +
      "</td><td style='text-align:left'><span style='display:inline-block;width:70px;text-align:right'>" + (o.smd < 0 ? "<span class='bar' style='width:" + w + "px;background:" + c + "'></span>" : "") +
      "</span><span style='display:inline-block;width:1px;height:12px;background:#9c9c9c;vertical-align:middle'></span>" + (o.smd > 0 ? "<span class='bar' style='width:" + w + "px;background:" + c + "'></span>" : "") + "</td></tr>"; }
  el.innerHTML = h + "</tbody></table>"; }
</script></body></html>"""
html = html.replace("@@POINTS@@", json.dumps(P)).replace("@@ROWS@@", json.dumps(ROWS, ensure_ascii=False)).replace("@@N@@", str(len(pts["G1"])))
html = html.replace("@@PLOTLYJS@@", open(PLOTLY, encoding="utf-8").read())   # library last: its text must not be touched by the replacements above
open(out, "w", encoding="utf-8").write(html)
print("wrote", out, round(os.path.getsize(out) / 1e6, 2), "MB")

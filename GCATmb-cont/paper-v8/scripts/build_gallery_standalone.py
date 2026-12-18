# Single-file version of paper-v8/explore/index.html for distribution: PNGs embedded as base64 (click = full size overlay),
# interactive pages embedded and loaded into an iframe on demand (kept lazy so the page opens fast). PNGs stay on disk for the paper.
import base64, os, re
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
EXP = os.path.join(ROOT, "paper-v8/explore")
src = open(os.path.join(EXP, "index.html"), encoding="utf-8").read()
out = os.path.join(EXP, "GCATmb_exploration_standalone.html")
b64 = lambda p: base64.b64encode(open(os.path.join(EXP, p), "rb").read()).decode()

# <a href="x.png"><img src="x.png" ...></a> -> embedded image (the link wrapper becomes the overlay click)
def img(m):
    return '<img src="data:image/png;base64,%s"%s>' % (b64(m.group(2)), m.group(3))
s = re.sub(r'<a href="([^"]+\.png)"><img src="([^"]+\.png)"([^>]*)></a>', img, src)

# interactive pages: button + lazy iframe; content stored base64 (UTF-8) and decoded on click
APPS = {"../interactive/GCATmb_linked_brushing.html": ("brush", 1150, "linked brushing"), "../interactive/GCATmb_3D_gradients.html": ("view3d", 1350, "interactive 3D/2D view")}
store = []
def app(m):
    key, h, lab = APPS[m.group(1)]
    store.append('<script type="text/plain" id="src_%s">%s</script>' % (key, b64(m.group(1))))
    return '<button class="load" onclick="loadApp(\'%s\', %d, this)">Load the %s (embedded, opens here)</button><div id="box_%s"></div>' % (key, h, lab, key)
s = re.sub(r'<a href="(\.\./interactive/[^"]+\.html)">(.*?)</a>', app, s)

# "Earlier views" table links to PNGs -> figures embedded below the table
earlier = re.findall(r'<a href="(\.\./figures/[^"]+\.png)">([^<]+)</a>', s)
s = re.sub(r'<a href="(\.\./figures/[^"]+\.png)">([^<]+)</a>', r'\2 (below)', s)
figs = "".join('<p><b>%s</b></p><img src="data:image/png;base64,%s" alt="%s">' % (t, b64(p), t) for p, t in earlier)
s = s.replace("</table>\n</body>", "</table>\n" + figs + "\n</body>")

s = s.replace("Click an image to open it full size.", "Click an image to open it full size (click again or press Esc to close). This single file contains all figures and both interactive views.")
s = s.replace("</style>", """#ov{display:none;position:fixed;inset:0;background:rgba(255,255,255,.97);overflow:auto;z-index:9;cursor:zoom-out}
#ov img{width:auto;max-width:none;border:none;margin:1rem;cursor:zoom-out} .load{font-size:.9rem;padding:.4rem .9rem;cursor:pointer;margin:.4rem 0}
iframe{width:100%;border:1px solid #e6e6e6;border-radius:6px}
</style>""", 1)
s = s.replace("</body>", """<div id="ov" onclick="this.style.display='none'"></div>
%s
<script>
document.querySelectorAll("img").forEach(i => i.addEventListener("click", () => { const o = document.getElementById("ov");
  o.innerHTML = ""; const c = i.cloneNode(); c.removeAttribute("style"); o.appendChild(c); o.style.display = "block"; }));
document.addEventListener("keydown", e => { if (e.key === "Escape") document.getElementById("ov").style.display = "none"; });
function loadApp(key, h, btn){
  const bytes = Uint8Array.from(atob(document.getElementById("src_" + key).textContent), c => c.charCodeAt(0));
  const f = document.createElement("iframe"); f.style.height = h + "px"; f.srcdoc = new TextDecoder("utf-8").decode(bytes);
  document.getElementById("box_" + key).appendChild(f); btn.remove(); }
</script></body>""" % "\n".join(store))
s = s.replace("<title>GCATmb: exploration figures", "<title>GCATmb: exploration figures (single file)")
open(out, "w", encoding="utf-8").write(s)
left = re.findall(r'(?:src|href)="(?!data:|#)[^"]+"', s)
print("wrote", out, round(os.path.getsize(out) / 1e6, 1), "MB; external references left:", left)

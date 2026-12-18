# Standalone interactive network explorer (single HTML file, vis-network inlined; no pandoc on this host so no saveWidget).
# Shared layout from 01_networks.R with community hulls; colour by community, phylum, paper dimensions (G1-G3, H) or host/lifestyle
# factors (03_factors.R); side panel with a community x variable heatmap (click a column to recolour, a row to highlight a community).
suppressMessages({library(data.table); library(jsonlite)})
o <- readRDS("networks/out/01_networks.rds"); res <- o$res
fx <- readRDS("networks/out/03_factors.rds"); out <- fx$out; lab <- fx$lab; grp <- fx$grp
ranks <- names(res)
dims <- c(G1 = "G1 transit-diversity", G2 = "G2 Prevotella colonisation", G3 = "G3 disturbance", H = "H favourable-disturbed")
vars <- data.frame(id = c(names(dims), names(lab)), label = c(unname(dims), unname(lab)), group = c(rep("dimensions", 4), unname(grp[names(lab)])),
                   lim = c(rep(.8, 4), rep(.25, length(lab))))
dat <- lapply(setNames(ranks, ranks), function(rk) {
  r <- res[[rk]]; nd <- r$nd; e <- r$ed[edge | pcor != 0]; L <- r$layout; L <- scale(L) * (110 + 28 * sqrt(nrow(nd)))
  ta <- out[[rk]]$taxa
  val <- lapply(nd$taxon, function(t) { v <- c(sapply(names(dims), function(k) nd[taxon == t][[paste0("r_", k)]]), setNames(ta[taxon == t, r], ta[taxon == t, factor]))
    round(v[vars$id], 3) })
  sig <- lapply(nd$taxon, function(t) { s <- c(sapply(names(dims), function(k) abs(nd[taxon == t][[paste0("r_", k)]]) >= .1), setNames(ta[taxon == t, q < .05], ta[taxon == t, factor]))
    as.integer(s[vars$id]) })
  K <- max(nd$community)
  comm <- if (K > 0) lapply(seq_len(K), function(k) { x <- nd[community == k][order(-mean_pct)]; lb <- r$cmap$label[k]; ca <- out[[rk]]$comm[community == lb]  # lb: data.table would read r as its column
    v <- c(r$cg[k, names(dims)], setNames(ca$r, ca$factor)); s <- c(abs(r$cg[k, names(dims)]) >= .1, setNames(ca$q < .05, ca$factor))
    list(id = k, label = r$cmap$label[k], colour = r$cmap$colour[k], n = nrow(x), pct = round(sum(x$mean_pct), 1), stability = round(mean(x$stability, na.rm = TRUE), 2),
         top = head(x$taxon, 6), val = round(unname(v[vars$id]), 3), sig = as.integer(unname(s[vars$id]))) }) else list()
  list(nodes = lapply(seq_len(nrow(nd)), function(i) list(id = nd$taxon[i], x = round(L[nd$taxon[i], 1]), y = round(L[nd$taxon[i], 2]), community = nd$community[i],
         phylum = if ("Phylum" %in% names(nd)) nd$Phylum[i] else nd$taxon[i], family = if ("Family" %in% names(nd)) nd$Family[i] else "",
         mean_pct = signif(nd$mean_pct[i], 3), deg_pos = nd$deg_pos[i], deg_neg = nd$deg_neg[i], role = nd$role[i],
         stability = round(nd$stability[i], 2), val = unname(val[[i]]), sig = unname(sig[[i]]))),
       edges = data.frame(from = e$a, to = e$b, r = round(e$r, 3), pcor = round(e$pcor, 3), marg = e$edge, dir = e$pcor != 0),
       comm = comm, Q = round(r$Q, 3))
})
js <- paste(readLines(file.path(system.file(package = "visNetwork"), "htmlwidgets/lib/vis/vis-network.min.js"), warn = FALSE), collapse = "\n")
css <- paste(readLines(file.path(system.file(package = "visNetwork"), "htmlwidgets/lib/vis/vis-network.min.css"), warn = FALSE), collapse = "\n")
page <- r"---(<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>GCATmb co-abundance networks</title>
<style>__CSS__
body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;margin:0;color:#191919;background:#fff}
#bar{display:flex;flex-wrap:wrap;gap:14px;align-items:center;padding:9px 14px;border-bottom:1px solid #e6e6e6;font-size:13px}
#bar label{display:flex;gap:5px;align-items:center} select{font-size:13px;max-width:290px}
#wrap{display:flex;height:calc(100vh - 50px)} #net{flex:1;position:relative} #side{width:430px;border-left:1px solid #e6e6e6;display:flex;flex-direction:column}
#tabs{display:flex;border-bottom:1px solid #e6e6e6} #tabs button{flex:1;border:0;background:#f6f6f6;padding:7px;font-size:12.5px;cursor:pointer;border-right:1px solid #e6e6e6}
#tabs button.on{background:#fff;font-weight:600} .pane{padding:10px 12px;font-size:12.5px;overflow:auto;flex:1;display:none} .pane.on{display:block}
h3{margin:4px 0 8px;font-size:14px} .k{color:#666} table{border-collapse:collapse} td{padding:1px 6px 1px 0;vertical-align:top}
.sw{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px;vertical-align:middle}
#hm{border-collapse:collapse;font-size:10.5px} #hm td,#hm th{border:1px solid #fff;padding:0} #hm td.c{width:17px;height:19px;text-align:center;cursor:pointer;font-size:8.5px}
#hm th.v{writing-mode:vertical-rl;transform:rotate(180deg);font-weight:400;height:118px;padding:2px 0;cursor:pointer;white-space:nowrap;text-align:left}
#hm th.v.cur{font-weight:700;color:#c42a2b} #hm th.g{font-weight:600;font-size:10px;color:#555;text-align:left;padding-left:2px}
#hm td.n{white-space:nowrap;padding-right:6px;cursor:pointer;font-size:11px} #hm tr.sel td.n{font-weight:700}
#leg{position:absolute;left:12px;bottom:12px;background:rgba(255,255,255,.92);padding:6px 9px;border:1px solid #e6e6e6;border-radius:4px;font-size:11.5px;max-width:330px}
.bar{height:10px;width:200px;background:linear-gradient(90deg,#1757ac,#6aabf1,#f4f4f4,#f08a8b,#c42a2b);margin:3px 0}
</style></head><body>
<div id="bar"><b>GCATmb co-abundance networks</b>
<label>Rank <select id="lvl"></select></label>
<label>Edges <select id="ety"><option value="marg">marginal (beyond null, |r| &ge; 0.2)</option><option value="dir">direct (partial r beyond null)</option><option value="none">none</option></select></label>
<label><input type="checkbox" id="neg"> negative edges</label>
<label><input type="checkbox" id="hull" checked> community outlines</label>
<label>Colour <select id="col"></select></label>
<span id="info" class="k"></span></div>
<div id="wrap"><div id="net"><div id="leg"></div></div>
<div id="side"><div id="tabs"><button data-p="pc" class="on">Communities</button><button data-p="pt">Taxon</button><button data-p="ph">Help</button></div>
<div id="pc" class="pane on"></div>
<div id="pt" class="pane"><h3>Click a taxon</h3></div>
<div id="ph" class="pane"><p><b>Nodes</b>: taxa kept at the rank (mean relative abundance &ge; 0.05%, present in &ge; 50%). Size = mean relative abundance.</p>
<p><b>Communities</b>: Leiden on positive marginal edges; dashed outlines. The layout weights within-community edges more, so communities occupy their own regions. C0 / grey = unassigned.</p>
<p><b>Edges</b>: marginal = CLR correlation beyond a permutation-renormalisation null, |r| &ge; 0.2, bootstrap-stable; direct = partial correlation given all other taxa, beyond the same null, |partial r| &ge; 0.1. Red positive, blue negative.</p>
<p><b>Dimensions</b>: correlation of each taxon (residual CLR) with the paper gradients G1-G3 and H (colour &plusmn;0.8). <b>Factors</b>: partial correlation with each host, lifestyle, diet or gut/medication factor, adjusted for age and sex (colour &plusmn;0.25). Black node outline = |r| &ge; 0.1 for dimensions, BH q &lt; 0.05 for factors.</p>
<p><b>Community heatmap</b>: the same measures for community scores (mean standardised CLR of members); numbers shown where significant. Click a column to colour the network by it, a row to highlight that community.</p></div>
</div></div>
<script>__JS__</script>
<script>
const D = __DATA__, V = __VARS__;
const PP = ["#3b6fd1","#e6a23c","#2e9e6a","#c2477d","#7a5bc7","#8c6d31","#17becf","#d62728","#bcbd22","#636363","#9edae5","#ff9896"];
const $ = i => document.getElementById(i);
function div(v,lim){if(v==null||isNaN(v))return "#dddddd";v=Math.max(-1,Math.min(1,v/lim));const a=[23,87,172],m=[244,244,244],b=[196,42,43];const t=Math.abs(v),c=v<0?a:b;
  return "rgb("+m.map((x,i)=>Math.round(x+(c[i]-x)*t)).join(",")+")";}
const nice = s => s.replace(/_/g," ");
Object.keys(D).forEach(k=>$("lvl").add(new Option(k,k))); $("lvl").value="Genus";
[["Structure",[["community","community"],["phylum","phylum"]]]].concat(["dimensions","host","lifestyle","diet","gut/medication"].map(g=>[g,V.filter(v=>v.group==g).map(v=>[v.id,v.label])]))
  .forEach(([g,opts])=>{const og=document.createElement("optgroup");og.label=g;opts.forEach(([v,l])=>og.appendChild(new Option(l,v)));$("col").appendChild(og)});
document.querySelectorAll("#tabs button").forEach(b=>b.onclick=()=>{document.querySelectorAll("#tabs button,.pane").forEach(x=>x.classList.remove("on"));b.classList.add("on");$(b.dataset.p).classList.add("on")});
let net=null, nodes=null, selComm=null;
function hull(P){P=P.slice().sort((a,b)=>a.x-b.x||a.y-b.y);const cr=(o,a,b)=>(a.x-o.x)*(b.y-o.y)-(a.y-o.y)*(b.x-o.x);const lo=[],up=[];
  for(const p of P){while(lo.length>=2&&cr(lo[lo.length-2],lo[lo.length-1],p)<=0)lo.pop();lo.push(p)}
  for(const p of P.slice().reverse()){while(up.length>=2&&cr(up[up.length-2],up[up.length-1],p)<=0)up.pop();up.push(p)}
  return lo.slice(0,-1).concat(up.slice(0,-1));}
function draw(keepView){
  const d=D[$("lvl").value], ety=$("ety").value, neg=$("neg").checked, col=$("col").value, vi=V.findIndex(v=>v.id==col), vv=V[vi];
  const phy=[...new Set(d.nodes.map(n=>n.phylum))]; const ph=Object.fromEntries(phy.map((p,i)=>[p,PP[i%PP.length]]));
  const CC=Object.fromEntries([[0,"#bdbdbd"]].concat(d.comm.map(c=>[c.id,c.colour])));
  const colour=n=>col=="community"?CC[n.community]:col=="phylum"?ph[n.phylum]:div(n.val[vi],vv.lim);
  const dim=n=>selComm!==null&&n.community!==selComm;
  const view=keepView&&net?{s:net.getScale(),p:net.getViewPosition()}:null;
  nodes=new vis.DataSet(d.nodes.map(n=>{const sg=vi>=0&&n.sig[vi];return {id:n.id,label:nice(n.id),x:n.x,y:n.y,value:n.mean_pct,shape:"dot",
     color:{background:colour(n),border:sg?"#191919":"#ffffff",highlight:{background:colour(n),border:"#000"}},borderWidth:sg?2:1,opacity:dim(n)?0.15:1,
     font:{size:11,face:"system-ui",color:dim(n)?"rgba(0,0,0,0.15)":"#191919"},
     title:nice(n.id)+(vi>=0?"\n"+vv.label+": "+(n.val[vi]==null?"NA":n.val[vi].toFixed(2)):"")+"\ncommunity "+(n.community?d.comm[n.community-1].label:"none"),raw:n}}));
  const es=ety=="none"?[]:d.edges.filter(e=>e[ety]).map((e,i)=>{const w=ety=="marg"?e.r:e.pcor;return {id:i,from:e.from,to:e.to,w:w,
     color:{color:w>0?"rgba(150,150,150,0.35)":"rgba(23,87,172,0.30)"},width:0.4+5*Math.abs(w)*(ety=="dir"?1.6:1)}}).filter(e=>neg||e.w>0);
  if(ety=="dir")es.forEach(e=>e.color={color:e.w>0?"rgba(196,42,43,0.6)":"rgba(23,87,172,0.6)"});
  net=new vis.Network($("net"),{nodes:nodes,edges:new vis.DataSet(es)},{physics:false,nodes:{scaling:{min:5,max:38}},edges:{smooth:false},interaction:{hover:true,tooltipDelay:100}});
  if(view)net.moveTo({scale:view.s,position:view.p});
  net.on("beforeDrawing",ctx=>{if(!$("hull").checked)return;const pos=net.getPositions();
    d.comm.forEach(c=>{const P=d.nodes.filter(n=>n.community==c.id).map(n=>pos[n.id]);if(P.length<3)return;const cx=P.reduce((s,p)=>s+p.x,0)/P.length,cy=P.reduce((s,p)=>s+p.y,0)/P.length;
      const H=hull(P).map(p=>{const dx=p.x-cx,dy=p.y-cy,l=Math.hypot(dx,dy)||1;return {x:p.x+dx/l*28,y:p.y+dy/l*28}});
      ctx.beginPath();H.forEach((p,i)=>i?ctx.lineTo(p.x,p.y):ctx.moveTo(p.x,p.y));ctx.closePath();
      const on=selComm===null||selComm==c.id;ctx.globalAlpha=on?0.07:0.02;ctx.fillStyle=c.colour;ctx.fill();ctx.globalAlpha=on?0.9:0.2;
      ctx.setLineDash([7,5]);ctx.lineWidth=1.6;ctx.strokeStyle=c.colour;ctx.stroke();ctx.setLineDash([]);
      const top=H.reduce((a,b)=>a.y<b.y?a:b);ctx.font="bold 15px system-ui";ctx.fillStyle=c.colour;ctx.textAlign="center";ctx.fillText(c.label,cx,top.y-8);ctx.globalAlpha=1;})});
  $("info").textContent=d.nodes.length+" taxa, "+es.filter(e=>e.w>0).length+" positive / "+es.filter(e=>e.w<0).length+" negative edges shown; modularity Q = "+d.Q;
  // legend
  let lg="";
  if(col=="community")lg=d.comm.map(c=>"<span class=sw style=background:"+c.colour+"></span>"+c.label).join(" &nbsp;")+" &nbsp;<span class=sw style=background:#bdbdbd></span>none";
  else if(col=="phylum")lg=phy.map(p=>"<span class=sw style=background:"+ph[p]+"></span>"+p).join("<br>");
  else lg="<b>"+vv.label+"</b><div class=bar></div><div style='display:flex;justify-content:space-between;width:200px'><span>-"+vv.lim+"</span><span>0</span><span>+"+vv.lim+"</span></div>"+
     (vv.group=="dimensions"?"r with the dimension; outline |r| &ge; 0.1":"partial r (age, sex adjusted); outline q &lt; 0.05");
  $("leg").innerHTML=lg;
  // community heatmap
  const groups=["dimensions","host","lifestyle","diet","gut/medication"];
  let h="<p class=k>Community scores vs all variables. Click a column to colour the network, a row to highlight (click again to clear).</p><table id=hm><tr><th></th>";
  groups.forEach(g=>{const n=V.filter(v=>v.group==g).length;h+="<th class=g colspan="+n+">"+g+"</th>"});h+="</tr><tr><th></th>";
  V.forEach(v=>h+="<th class='v"+(v.id==col?" cur":"")+"' data-v="+v.id+">"+v.label+"</th>");h+="</tr>";
  d.comm.forEach(c=>{h+="<tr data-c="+c.id+(selComm==c.id?" class=sel":"")+"><td class=n title='"+c.top.map(nice).join(", ")+"'><span class=sw style=background:"+c.colour+"></span>"+c.label+" ("+c.n+")</td>";
    c.val.forEach((x,i)=>h+="<td class=c data-v="+V[i].id+" style=background:"+div(x,V[i].lim)+" title='"+c.label+" | "+V[i].label+": "+(x==null?"NA":x.toFixed(2))+"'>"+(c.sig[i]?(V[i].group=="dimensions"?x.toFixed(1).replace("0.","."):x.toFixed(2).replace("0.",".")):"")+"</td>");h+="</tr>"});
  h+="</table><h3 style=margin-top:14px>Members</h3>";
  d.comm.forEach(c=>h+="<div style=margin-bottom:5px><span class=sw style=background:"+c.colour+"></span><b>"+c.label+"</b> "+c.n+" taxa, "+c.pct+"% mean abundance, stability "+c.stability+": <i>"+c.top.map(nice).join(", ")+"</i>"+(c.n>6?", &hellip;":"")+"</div>");
  if(!d.comm.length)h="<p class=k>No communities at this rank.</p>";
  $("pc").innerHTML=h;
  document.querySelectorAll("#hm th.v, #hm td.c").forEach(x=>x.onclick=ev=>{ev.stopPropagation();$("col").value=x.dataset.v;draw(true)});
  document.querySelectorAll("#hm td.n").forEach(x=>x.onclick=()=>{const c=+x.parentNode.dataset.c;selComm=selComm===c?null:c;draw(true)});
  net.on("click",p=>{if(!p.nodes.length)return;const n=nodes.get(p.nodes[0]).raw;
    const nb=ety=="none"?[]:d.edges.filter(e=>e[ety]&&(e.from==n.id||e.to==n.id)).map(e=>({t:e.from==n.id?e.to:e.from,w:ety=="marg"?e.r:e.pcor})).sort((a,b)=>b.w-a.w);
    const row=(k,v)=>"<tr><td class=k>"+k+"</td><td>"+v+"</td></tr>", cw=w=>"<span style=color:"+(w>0?"#c42a2b":"#1757ac")+">"+w.toFixed(2)+"</span>";
    let t="<h3>"+nice(n.id)+"</h3><table>"+row("phylum",n.phylum)+(n.family?row("family",n.family):"")+row("mean %",n.mean_pct)+
      row("community",n.community?d.comm[n.community-1].label+" (stability "+n.stability+")":"none")+row("role",n.role)+row("marginal degree","+"+n.deg_pos+" / -"+n.deg_neg)+"</table>";
    t+="<p class=k>Dimensions and factors (bold = outlined)</p><table>"+V.map((v,i)=>row(v.label,n.val[i]==null?"NA":(n.sig[i]?"<b>":"")+cw(n.val[i])+(n.sig[i]?"</b>":""))).join("")+"</table>";
    if(nb.length)t+="<p class=k>"+(ety=="marg"?"Marginal":"Direct")+" partners ("+nb.length+")</p><table>"+nb.slice(0,10).map(x=>row(nice(x.t),cw(x.w))).join("")+
      (nb.length>10?"<tr><td class=k>&hellip;</td></tr>"+nb.slice(Math.max(10,nb.length-4)).map(x=>row(nice(x.t),cw(x.w))).join(""):"")+"</table>";
    $("pt").innerHTML=t; document.querySelector("#tabs button[data-p=pt]").click();});
}
["ety","neg","col","hull"].forEach(i=>$(i).addEventListener("change",()=>draw(true)));
$("lvl").addEventListener("change",()=>{selComm=null;draw(false)}); draw(false);
</script></body></html>)---"
# literal placeholder replacement (sub() would interpret backslashes in the minified library)
rep1 <- function(s, key, val) { i <- regexpr(key, s, fixed = TRUE); paste0(substr(s, 1, i - 1), val, substr(s, i + nchar(key), nchar(s))) }
html <- rep1(page, "__CSS__", css)
html <- rep1(html, "__VARS__", toJSON(vars, dataframe = "rows"))
html <- rep1(html, "__DATA__", toJSON(dat, auto_unbox = TRUE, dataframe = "rows", digits = NA, na = "null"))
html <- rep1(html, "__JS__", js)  # last, so placeholders cannot be matched inside the library
writeLines(html, "networks/networks_interactive.html")
cat("networks/networks_interactive.html", round(file.size("networks/networks_interactive.html") / 1e6, 1), "MB\n")

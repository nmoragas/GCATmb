# Standalone HTML report for the co-abundance network analysis (figures embedded as base64).
suppressMessages({library(data.table); library(base64enc)})
o <- readRDS("networks/out/01_networks.rds"); res <- o$res; s <- copy(o$summ); cross <- o$cross
asr <- fread("networks/out/01_assortativity.csv")
img <- function(f, w = "100%") sprintf('<img src="data:image/png;base64,%s" style="width:%s">', base64encode(file.path("networks/fig", f)), w)
tab <- function(d, digits = 2) { d <- as.data.frame(d); for (j in seq_along(d)) if (is.numeric(d[[j]])) d[[j]] <- ifelse(is.na(d[[j]]), "", formatC(d[[j]], digits = digits, format = "fg", flag = "#"))
  paste0("<table><tr>", paste0("<th>", names(d), "</th>", collapse = ""), "</tr>",
         paste0(apply(d, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>")), collapse = ""), "</table>") }
it <- function(x) paste0("<i>", gsub("_", " ", x), "</i>")

t1 <- s[, .(Rank = level, Taxa = taxa, Pairs = pairs, `Edges +` = edges_pos, `Edges −` = edges_neg, `q<0.001 any |r|` = sig_any_r,
            `Direct +` = direct_pos, `Direct −` = direct_neg, `Neg. edges also direct` = sprintf("%d / %d", both_neg, edges_neg),
            Communities = communities, Q = round(Q, 2), `Q null (mean ± SD)` = ifelse(is.na(Q_null), "–", sprintf("%.2f ± %.2f", Q_null, Q_null_sd)),
            `Bootstrap ARI` = round(ARI_boot, 2))]
cdesc <- function(rk) { r <- res[[rk]]; nd <- r$nd; K <- max(nd$community)
  rbindlist(lapply(seq_len(K), function(k) { x <- nd[community == k][order(-mean_pct)]; if (nrow(x) < 3) return(NULL)
    data.table(Community = r$cmap$label[k], `Genus match` = r$cmap$genus_match[k], Taxa = nrow(x), `Mean %` = round(sum(x$mean_pct), 1), Stability = round(mean(x$stability, na.rm = TRUE), 2),
               `Main members` = paste(it(head(x$taxon, 7)), collapse = ", "), G1 = round(r$cg[k, "G1"], 2), G2 = round(r$cg[k, "G2"], 2), G3 = round(r$cg[k, "G3"], 2), H = round(r$cg[k, "H"], 2)) })) }
dneg <- res$Genus$ed[pcor < 0][order(pcor)][1:12, .(`Taxon A` = it(a), `Taxon B` = it(b), `Marginal r` = round(r, 2), `Partial r` = round(pcor, 2), `Marginal edge` = ifelse(edge, "yes", "no"))]
asr2 <- asr[, .(Rank = level, `Same higher taxon` = by, `Edge type` = type, Edges = n_edges, Observed = round(obs, 2), Expected = round(exp, 2), `Obs/Exp` = round(ratio, 2),
                p = ifelse(ratio >= 1, p, p_low))]
spe <- res$Species$ed; nd <- res$Species$nd; spe[, sameg := nd$Genus[match(a, nd$taxon)] == nd$Genus[match(b, nd$taxon)]]
flip <- spe[sameg & edge & r > 0 & pcor < 0, .N]; dsame <- spe[pcor > 0 & sameg, .N]; dall <- spe[pcor > 0, .N]

fx <- readRDS("networks/out/03_factors.rds"); gc <- fx$out$Genus$comm
gct <- dcast(gc[, .(community, factor = fx$lab[factor], v = ifelse(q < .05, sprintf("<b>%+.2f</b>", r), sprintf("<span style=\'color:#999\'>%+.2f</span>", r)))], factor ~ community, value.var = "v")
gct <- gct[match(fx$lab, factor)]; setnames(gct, "factor", "Factor (partial r, age/sex adjusted; bold q < 0.05)")

css <- "body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;max-width:1150px;margin:30px auto;padding:0 20px;color:#191919;line-height:1.5}
h1{font-size:24px} h2{font-size:19px;border-bottom:1px solid #e6e6e6;padding-bottom:4px;margin-top:34px} h3{font-size:15.5px}
table{border-collapse:collapse;font-size:12.5px;margin:10px 0} th,td{border-bottom:1px solid #e6e6e6;padding:4px 8px;text-align:left;vertical-align:top} th{background:#f6f6f6}
.cap{font-size:13px;color:#444;margin:4px 0 20px} .box{background:#f4f8fd;border-left:3px solid #3b6fd1;padding:8px 14px;margin:14px 0} .warn{background:#fdf6ec;border-left:3px solid #e6a23c;padding:8px 14px;margin:14px 0}
code{background:#f4f4f4;padding:1px 4px;border-radius:3px;font-size:12px}"

html <- paste0('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GCATmb co-abundance networks</title><style>', css, '</style></head><body>
<h1>Bacterial co-abundance networks and communities across taxonomic ranks</h1>
<p>GCATmb, 1,292 participants, shotgun metagenomes (Kraken2/Bracken, UHGG, batch-corrected counts). Analysis date 2026-12-11. Code: <code>networks/00-06_*.R</code>; interactive explorer: <code>networks/networks_interactive.html</code>.</p>

<div class="box"><b>Summary.</b>
<ul>
<li>At every rank, many taxon pairs are associated beyond chance (positive and negative). With n = 1,292, even |r| = 0.1 is significant, so an effect-size floor (|r| ≥ 0.2) defines the edges.</li>
<li><b>Communities exist from order level down</b>. Modularity is well above a degree-preserving rewiring null at order (Q 0.42 vs 0.33), family (0.56 vs 0.29), genus (0.52 vs 0.21) and species (0.60 vs 0.19), and communities are stable under bootstrap (ARI 0.77–0.91). At class level the partition is no better than chance (Q 0.14 vs 0.18).</li>
<li>The communities are the population gradients seen from the taxon side. At genus level: C1 (', it("Blautia, Bifidobacterium, Dorea, Collinsella"), ') goes with low G1 (r = −0.86); C2 (', it("CAG-170, Akkermansia, Methanobrevibacter"), ') with high G1 and H (0.79); C3 (', it("Bacteroides, Phocaeicola, Alistipes, Prevotella"), ') with G3 (0.85); C5 (CAG-269 group) with low G3 (−0.74); C4 groups the butyrate producers (', it("Faecalibacterium, Roseburia, Agathobacter, Lachnospira"), '), which are only moderately tied to the gradients.</li>
<li><b>Most negative associations are indirect.</b> Of 889 negative genus edges, only 9 remain once all other genera are conditioned on. They are mainly the opposition between communities (or gradients). The clearest direct exclusion is ', it("Dialister"), '–', it("Phascolarctobacterium"), ' (r = −0.61, partial r = −0.62), which matches the carrier-state exclusion found in the bimodal-genera analysis (V12). ', it("Prevotella"), ' vs ', it("Bacteroides"), ' is weak here (r = −0.10).</li>
<li><b>Phylogeny structures the network.</b> Positive edges join taxa of the same family or order 2.5–3.6 times more often than expected by chance, and direct positive edges 4–5 times more often. Negative edges are depleted within families (0.1–0.3×). This suggests co-occurring relatives (shared niche or habitat filtering), not competitive exclusion between close relatives.</li>
<li><b>Lifestyle maps onto the communities</b> (section 4.7): looser stools go with C1 and C4. Antibiotics, smoking, PPI, detectable FIT and higher BMI go towards C1/C3 and away from C2/C5. A fibre-rich/Mediterranean diet goes with C5 and C2. Effects are small (|partial r| &le; 0.26).</li>
<li>Communities are partly nested across ranks (ARI child vs parent 0.19–0.56). Community labels and colours are aligned to the genus communities C1–C5 at every rank, and all maps share the genus orientation. Species communities subdivide genus communities (C1a–c, C4a–e). Order and family communities merge them (C1+4, C2+5, C3/C3+4).</li>
</ul></div>

<h2>1. Question</h2>
<p>Which bacteria are more (positive) or less (negative) abundant together than expected by chance? Do these associations form communities (guilds), and does the answer depend on the taxonomic rank of the analysis?</p>

<h2>2. Data</h2>
<p>Batch-corrected Bracken counts for 4,518 species (<code>audit/out/02_core.rds</code>, median 5.9 M reads/sample). The full UHGG lineage comes from the phyloseq tax table (<code>networks/00_lineage.R</code>). At each rank, counts were summed and taxa were kept if their mean relative abundance was ≥ 0.05% and they were present (> 0.01%) in ≥ 50% of participants. The rest were pooled into an "other" part so the composition stays complete.</p>',
tab(s[, .(Rank = level, `Taxa kept` = taxa, `Taxon pairs` = pairs)]),
'<h2>3. Methods</h2>
<h3>3.1 Compositional transform</h3>
<p>Centred log-ratio (CLR; pseudocount 1 read) over kept taxa + "other", then residualised on sequencing batch and log DNA yield (technical; the data are already batch-corrected, so this is a safeguard).</p>
<h3>3.2 Marginal associations beyond chance (co-abundance)</h3>
<p>Pearson correlation of residual CLR. CLR correlations are biased towards −1/p, strongly so at phylum level (null mean −0.085 with 9 taxa). The null distribution was therefore built by <b>permutation-renormalisation</b> (Faust et al. 2012, CoNet/ReBoot): each taxon\'s counts were permuted independently across participants, the CLR recomputed and correlations recalculated (200 permutations). This null keeps the compositional artefact but removes any real association. Each pair was tested with z = (atanh r − null mean)/null SD, with Benjamini–Hochberg correction. <b>Edge</b> = q &lt; 0.001 vs this null, |r| ≥ 0.2, 95% bootstrap interval (200 resamples of participants) excluding 0, and r on the same side of the null mean.</p>
<h3>3.3 Direct (conditional) associations</h3>
<p>Two taxa can correlate only because both follow a third taxon or a gradient. Partial correlations remove this: the association of each pair given all other kept taxa. Since n (1,292) is much larger than p (≤ 182), no penalised graphical lasso (SPIEC-EASI) is needed. The CLR covariance of the full composition is singular, so partial correlations come from its Moore–Penrose inverse (the SPIEC-EASI rationale: the CLR precision matrix approximates the basis precision). Partial correlations were tested against the same permutation null, which absorbs the closure bias. <b>Direct edge</b> = q &lt; 0.001, |partial r| ≥ 0.1, and partial r on the same side of the null mean.</p>
<h3>3.4 Communities</h3>
<p>Leiden algorithm (modularity, best of 20 starts) on positive marginal edges weighted by r; singletons and isolated taxa are left unassigned (C0). Three checks: <b>beyond chance</b>, by comparing Q with 100 degree-preserving rewirings of the same graph with shuffled weights; <b>stability</b>, by re-detecting communities in 100 bootstrap samples (adjusted Rand index vs the reference, and each taxon\'s co-assignment rate with its own community); <b>robustness to indirect links</b>, by detecting communities on the direct network too (ARI marginal vs direct). Hub roles follow Guimerà &amp; Amaral (within-module degree z, participation coefficient).</p>
<p><b>Alignment across ranks.</b> Community numbers from separate runs are arbitrary, so every rank is relabelled against the genus communities (reference C1–C5). Each species carries its mean abundance and, through its lineage, a community at each rank; the overlap of a community with each genus community is the abundance share of its species falling there. <i>Finer rank (species)</i>: each community takes the label of its best genus match (&ge; 25% share); several species communities matching the same genus community get suffixes (C4a, C4b, ... by abundance) in shades of its colour. <i>Coarser ranks</i>: their communities merge genus communities, so the label lists every genus community with &ge; 25% share (e.g. C1+4) and takes the colour of the largest; communities of fewer than 3 taxa are not aligned. Unmatched communities are labelled N1, N2, ... in grey. <b>Layouts</b>: genus is laid out first. Each other rank starts from the abundance-weighted genus positions of its taxa, is refined with the same force-directed algorithm, and is then rotated, reflected and scaled onto those genus positions (Procrustes), so every map has the same orientation.</p>
<h3>3.5 Phylogeny and gradients</h3>
<p><b>Phylogenetic assortativity</b>: the share of edges joining taxa of the same higher taxon (e.g. two genera of the same family), compared with 2,000 permutations of the taxonomic labels across nodes. <b>Cross-rank concordance</b>: ARI between a taxon\'s community and its parent taxon\'s community at the rank above. <b>Community scores</b>: the mean standardised residual CLR of the members, correlated with the gradients G1–G3 and H of the main analysis.</p>

<h2>4. Results</h2>
<h3>4.1 Edges and communities by rank</h3>', tab(t1), img("N1_overview.png"),
'<p class="cap"><b>Figure N1.</b> A: share of taxon pairs with an edge (marginal, right; direct, left). B: modularity of the observed partition vs the degree-preserving rewired null (mean ± 2 SD); class level is not beyond chance. C: bootstrap stability of the partition. D: phylogenetic assortativity. Positive edges (red) and direct positive edges (orange) are enriched within the same higher taxon; negative edges (blue) are depleted within families and orders.</p>

<h3>4.2 Network maps</h3>', img("N2_network_Genus.png"),
'<p class="cap"><b>Figure N2 (genus).</b> Nodes = genera (size = mean relative abundance, colour = community); red = positive, blue = negative edges (transparency ∝ |r|). Layout from positive edges, with within-community edges weighted more, so each community occupies its own region and the negative edges cross between communities: the "hairball" of blue lines is the opposition between C1 (upper left) and C2/C3/C5 (right, bottom). Order, family and species maps are in <code>networks/fig/N2_network_*.png</code>; the interactive explorer shows all ranks.</p>',
img("N2_networks_panel.png"), '<p class="cap"><b>Figure N2 (panel).</b> Family (top left), genus (top right), order (bottom left) and species (bottom right) networks.</p>',
'<h3>4.3 Communities</h3><p><b>Genus level</b> (r with gradients = correlation of the community score with G1, G2, G3 and H):</p>', tab(cdesc("Genus")),
'<p><b>Family level</b> (labels aligned to genus; C1+4 = merges genus C1 and C4):</p>', tab(cdesc("Family")), '<p><b>Species level</b> (communities with ≥ 3 species; labels aligned to genus, a/b/c = subdivisions):</p>', tab(cdesc("Species")),
img("N4_communities_gradients.png", "85%"),
'<p class="cap"><b>Figure N4.</b> A: community scores vs gradients at four ranks. At every rank one community follows −G1 (fast transit/low diversity: Lachnospiraceae, ', it("Blautia, Bifidobacterium"), '), one follows +G1/H (CAG-170, Oscillospirales, ', it("Akkermansia"), ', Methanobrevibacter) and one follows +G3 (Bacteroidales). B: genus communities, mean r within (diagonal) and between. C1–C2 and C3–C5 are the antagonistic pairs.</p>',
img("N3_genus_heatmap.png"),
'<p class="cap"><b>Figure N3.</b> Genus correlation matrix, ordered by community and, within each community, by correlation with H. Upper triangle: marginal r. Lower triangle: partial r (×2 for visibility). The block structure of the marginal matrix mostly disappears in the partial matrix: within-block association is carried by chains of direct links, and the between-block negative correlation is indirect.</p>

<h3>4.4 Direct associations</h3>', img("N6_direct_genus.png"),
'<p class="cap"><b>Figure N6.</b> Direct genus network (partial correlation beyond the permutation null). Solid = also a marginal edge; dashed = direct only (masked marginally by other taxa). It is a sparse, mostly positive backbone (98 positive / 30 negative). Communities appear as chains (Bacteroidales at the bottom, CAG-269/C5 at the top, the Lachnospiraceae C1 in the middle).</p>',
'<p>Strongest direct negative associations (genus):</p>', tab(dneg),
'<h3>4.5 Phylogenetic structure</h3>', tab(asr2[Rank %in% c("Family", "Genus", "Species")], 3),
'<p>Edges follow phylogeny: at genus level, 30% of positive edges join two genera of the same family vs 10% expected (3.0×), and for direct positive edges 47% vs 10% (4.8×). Negative edges within the same family are rare (2% vs 10%). Close relatives tend to be abundant together, consistent with shared ecological niches (and, at species level, partly with read assignment; see caveats).</p>',
'<h3>4.6 Across ranks</h3>', img("N5_cross_rank_flows.png", "90%"),
'<p class="cap"><b>Figure N5.</b> Each of the 182 species is carried to its genus\'s and family\'s community (height = mean abundance; flow colour = species community). Labels are aligned to genus. Family C1+4 (Lachnospiraceae) splits at genus level into C1 (', it("Blautia, Gemmiger"), ') and C4 (', it("Agathobacter, Roseburia"), '). Family C3 (Oscillospiraceae + Bacteroidaceae) mostly feeds genus C3, but its Oscillospiraceae part goes to C4 (', it("Faecalibacterium"), '). At species level genus C4 splits into C4a (', it("Agathobacter, Roseburia, Lachnospira"), ') and C4b (', it("Faecalibacterium"), ' species) plus three small groups. Genus C5 (CAG-269) has no species community of its own: its species join species C2 with ', it("Akkermansia, Methanobrevibacter"), ' and CAG-170/CAG-83.</p>',
tab(cross[, .(`Child rank` = child, `Parent rank` = parent, `Taxa compared` = n, ARI = round(ARI, 2))]),
'<p>Family-level analysis lumps functionally different genera: Oscillospiraceae contains both CAG-170/UBA-type genera (G1+) and ', it("Faecalibacterium"), '-allied genera; Lachnospiraceae contains both the C1 (', it("Blautia, Dorea"), ') and C4 (', it("Roseburia, Agathobacter"), ') guilds. <b>Genus is the most informative rank</b>: stable communities, a clear mapping to the gradients, and fewer classification artefacts than species.</p>',
img("N7_phylum_class.png", "75%"), '<p class="cap"><b>Figure N7.</b> Phylum and class: correlation matrices (upper: r; lower: partial r; * = edge). With 9–15 taxa a network adds little. Note the strong closure bias (null mean of r −0.085 at phylum level).</p>',

'<h3>4.7 Communities coloured by the paper dimensions and by host and lifestyle factors</h3>
<p>Same layout and communities as Figure N2; nodes are coloured by the correlation of each taxon with G1-G3 and H (Figure N8) or by its partial correlation with each factor, adjusted for age and sex (Figure N9). Figure N10 summarises the same measures for the community scores. Factors: host (age, sex, BMI, education), lifestyle (current smoking at sampling, alcohol &ge; 5 g/day, physical activity), diet (FFQ prudent and western patterns; week-before stool-questionnaire MEDAS, healthy plant-based index, ultra-processed foods, fermented foods, fibre-rich plants) and gut/medication (antibiotics &le; 3 months, PPI, laxative last week, Bristol stool form, detectable faecal haemoglobin).</p>
<div class="box"><ul>
<li><b>Communities are colour-coherent.</b> Each community is almost uniformly red or blue for its dimension (N8): C2 (CAG-170, <i>Akkermansia</i>) for G1/H, C3 (<i>Bacteroides/Phocaeicola</i>) for G3, C1 (<i>Blautia</i>) against G1/H. <i>Prevotella</i> is the only strongly G2-coloured genus; G2 is a single-taxon axis, not a community.</li>
<li><b>Stool form is the strongest factor at every rank.</b> Looser stools (higher Bristol) go with C1 (+0.25) and the butyrate producers C4 (+0.23); firmer stools go with C2 (&minus;0.26) and C3 (&minus;0.18). C4 is linked to almost nothing else, so its own axis is stool form/transit.</li>
<li><b>Disturbance factors</b> (antibiotics &le; 3 m, current smoking, PPI, detectable FIT, ultra-processed foods, higher BMI) point the same way: towards C1 and C3, away from C2 and C5. Antibiotics: C1 +0.16, C3 +0.12, C5 &minus;0.19. Smoking: C1 +0.14, C2 &minus;0.13. PPI: C3 +0.10, C5 &minus;0.12.</li>
<li><b>Healthy diet</b> (fibre-rich plants, MEDAS, prudent FFQ pattern) goes with C5 (+0.10 to +0.18) and C2, and against C3 (fibre &minus;0.15, MEDAS &minus;0.12) and C1 (prudent &minus;0.13). Age, alcohol, the western pattern and fermented foods show little at community level.</li>
<li>Effects are small (|partial r| &le; 0.26) compared with the dimensions (|r| up to 0.86). Factors shift the balance between communities; they do not define them.</li>
</ul></div>',
img("N8_dimensions_Genus.png"), '<p class="cap"><b>Figure N8.</b> Genus network coloured by each taxon\'s correlation with G1, G2, G3 and H; dashed outlines = communities; black node outline = |r| &ge; 0.1. Family and species versions: <code>networks/fig/N8_dimensions_Family.png</code>, <code>N8_dimensions_Species.png</code>.</p>',
img("N9_factors_Genus.png"), '<p class="cap"><b>Figure N9.</b> Genus network coloured by host, lifestyle, diet and gut/medication factors (partial r adjusted for age and sex, colour capped at &plusmn;0.25; black outline = BH q &lt; 0.05). Species version: <code>networks/fig/N9_factors_Species.png</code>.</p>',
img("N10_communities_factors.png"), '<p class="cap"><b>Figure N10.</b> Community scores vs dimensions and factors at family, genus and species level.</p>',
'<p><b>Genus communities vs factors</b>:</p>', tab(gct),
'<p>The interactive explorer (<code>networks/networks_interactive.html</code>) has the same views. Choose a rank and a colour (community, phylum, any dimension or factor). The Communities tab shows the community x variable heatmap: click a column to recolour the network, a row to highlight a community. Click a taxon for its values and partners.</p>',

'<h2>5. Caveats</h2>
<div class="warn"><ul>
<li><b>Species level and read assignment.</b> ', dsame, ' of ', dall, ' direct positive species edges join species of the same genus, and ', flip, ' congeneric pairs have a positive marginal r but a <i>negative</i> partial r (e.g. two ', it("Acetatifactor"), ' species, r 0.47 / partial −0.62; ', it("Phocaeicola dorei"), ' vs an unnamed ', it("Phocaeicola"), ' genome, r 0.74 / partial −0.37). This is the signature of Bracken redistributing reads between near-identical genomes. Within-genus species edges should not be read as ecology; genus-level results are safer.</li>
<li><b>Correlation is not interaction.</b> Co-abundance can come from shared responses to transit time, diet or host factors (the gradients), cross-feeding or competition. Partial correlations remove only confounding by other <i>measured taxa</i>, not by host factors.</li>
<li><b>Abundance, not presence/absence.</b> With deep sequencing almost every taxon has some reads (low-level background), so "co-occurrence" was analysed as co-abundance. Presence/absence co-occurrence for the bimodal (carrier/non-carrier) genera is in the V12 analysis (<code>reanalysis/21_bimodal_genera.R</code>).</li>
<li>Thresholds (|r| ≥ 0.2, |partial r| ≥ 0.1, q &lt; 0.001, prevalence/abundance filter) are effect-size choices. With q &lt; 0.001 alone, 54% of genus pairs would be edges (see table, column "q&lt;0.001 any |r|").</li>
<li>Single time point; communities describe between-person covariation, not within-person dynamics.</li>
</ul></div>

<h2>6. Files</h2>
<table><tr><th>File</th><th>Content</th></tr>
<tr><td><code>networks/00_lineage.R</code></td><td>Full UHGG lineage for the 4,518 species</td></tr>
<tr><td><code>networks/01_networks.R</code></td><td>Networks, nulls, communities, assortativity (≈1 min on 24 cores)</td></tr>
<tr><td><code>networks/02_figures.R</code></td><td>Figures N1–N7</td></tr>
<tr><td><code>networks/03_factors.R</code>, <code>04_factor_figures.R</code></td><td>Taxon and community associations with host/lifestyle factors (<code>out/03_*.csv</code>); figures N8–N10</td></tr>
<tr><td><code>networks/05_interactive.R</code>, <code>06_report.R</code></td><td>Interactive explorer, this report. Run order: 00, 01, 02, 03, 04, 05, 06</td></tr>
<tr><td><code>networks/out/01_edges_&lt;Rank&gt;.csv</code></td><td>All marginal and direct edges with r, null, z, q, bootstrap CI, partial r</td></tr>
<tr><td><code>networks/out/01_nodes_&lt;Rank&gt;.csv</code></td><td>Taxa: lineage, abundance, community, stability, degree, hub role, correlation with G1–G3/H</td></tr>
<tr><td><code>networks/out/01_summary.csv</code>, <code>01_assortativity.csv</code>, <code>01_cross_rank.csv</code></td><td>Tables of this report</td></tr>
<tr><td><code>networks/run.sh</code></td><td>Runs a script with the project R setup: <code>networks/run.sh networks/01_networks.R</code></td></tr>
</table>
</body></html>')
writeLines(html, "networks/report_networks.html")
cat("networks/report_networks.html", round(file.size("networks/report_networks.html") / 1e6, 1), "MB\n")

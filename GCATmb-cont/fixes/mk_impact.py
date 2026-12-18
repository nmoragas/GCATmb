# Builds fixes/impact_report.html: per manuscript item, what the corrected analyses (fixes/f01-f10) change.
import base64, pathlib
D = pathlib.Path(__file__).parent

def img(name, cap):
    b = base64.b64encode((D / "fig" / name).read_bytes()).decode()
    return '<figure><img src="data:image/png;base64,%s" alt="%s"><figcaption>%s</figcaption></figure>' % (b, cap, cap)

S = {"ok": ("Unchanged", "s0"), "num": ("Numbers change", "s1"), "text": ("Text must change", "s2"),
     "redo": ("Replace", "s3"), "drop": ("Drop / reframe", "s3"), "new": ("New (proposed)", "s4")}

def badge(k):
    return '<span class="st %s">%s</span>' % (S[k][1], S[k][0])

# item, status, what was wrong, old (v6), new (corrected), action, script
ROWS = [
 ["Table 1", "num", "N=1300 denominators and rows not updated after exclusions; one man counted under breast conditions",
  "Age 58.9; Barcelona 947; Overweight 583 / Obese 266; Cancer 137; No medication 891; Breast cancer 16",
  "Age 57.9 (matches text); Barcelona 942; Overweight 584 / Obese 265; Cancer 133; No medication 884; Breast cancer 15; 13 rows change by 1&ndash;7",
  "Replace with <code>Table1_corrected.xlsx</code>", "f01"],
 ["Table 2", "num", "Medication labels swapped; BMI counts in ID/LD wrong; physical-activity medians",
  "Significant: BMI, education, digestive, HTA, smoking, medication, PA, diet, unhealthy score, GMHI",
  "Same significant set after BH. BMI ID 118/86/139, LD 157/111/241; PA medians 66.4/73.3/60.3 (HD&ndash;ID p=0.12, so 'higher PA in HD' only vs LD)",
  "Replace with <code>Table2_corrected.xlsx</code>; soften PA sentence", "f02"],
 ["Figure 1 (cohort, pyramid, map)", "ok", "&mdash;", "", "Province counts change by &le;5; no visible change", "None (optionally redraw map with 942/112)", "f01"],
 ["Results: sequencing depth + Supp Fig 2A", "text", "Reported 'reads' are genome-length-normalised units; exclusion reason '<2 M reads' is wrong",
  "Median 6,465,485 reads (896,951&ndash;10,118,737); 1 sample excluded for &lt;2 M reads",
  "Raw read pairs median 24.07 M (9.7&ndash;24.2 M); Bracken-classified median 18.99 M (2.54&ndash;21.63 M); excluded sample had 24.0 M raw pairs but only 2.54 M classified",
  "Rewrite paragraph; replace Supp Fig 2A", "f03"],
 ["Results: taxonomy counts + Supp Fig 2B", "text", "Counts of genera/families/phyla after filtering wrong; median reads per species in normalised units",
  "502 taxa, 219 genera, 73 families, 11 phyla; 136,638 reads/species",
  "502 species, 183 genera, 57 families, 10 phyla; median Bracken reads/species 281,221",
  "Correct numbers", "f03"],
 ["Figure 2A&ndash;D + text (phyla)", "text", "Phylum percentages shifted by one row in the text",
  "Pseudomonadota 3.3%, Actinomycetota 1.2% (values shifted down one phylum)",
  "Bacillota 66.1, Bacteroidota 23.4, Pseudomonadota 4.1, Actinomycetota 3.3, Verrucomicrobiota 1.1 (pooled %)",
  "Fix the text; figure itself unchanged", "f03"],
 ["Figure 2E (PCA)", "ok", "&mdash;", "", "Unaffected", "None", ""],
 ["Figure 3A + Supp Table 2 (alpha)", "text", "Shannon/Chao1 on non-integer normalised values (Chao1 invalid); no age/sex adjustment; FDR per stratum; coefficient of first level only",
  "10 factors 'with both indices': smoking, antibiotics, BMI, digestive, adenoma/polyp, HTA, Helicobacter, CRC, cancer, alcohol",
  "Rarefied integer counts, age/sex adjusted, global F, one BH per index. Shannon: BMI, alcohol, smoking, digestive, cancer, antibiotics, medication, diet. Chao1: smoking, adenoma/polyp, digestive, antibiotics, medication. Lost: HTA, Helicobacter, CRC (and BMI, alcohol, cancer for richness). Gained: medication, diet",
  "Replace figure and table; rewrite paragraph (no factor list 'common to both')", "f04"],
 ["Figure 3B + Supp Table 3 (beta)", "text", "FDR claimed but raw p used for the list; list contains variables not significant and duplicates (diabetes twice); sex-specific variables tested on full sample",
  "21 factors 'significant (p&lt;0.04)', incl. menarche, sedentary, cancer, rhinitis, cardiovascular",
  "17 at FDR (same 17 with age+sex adjustment): medication, diet, smoking, antibiotics, BMI, digestive, sex, HTA, age, education, COPD, adenoma/polyp, diabetes, Helicobacter, respiratory, alcohol, IBD. Not significant: menarche, sedentary, cancer, rhinitis, cardiovascular. R&sup2; values unchanged (medication 0.0067, diet 0.0052)",
  "Replace figure/table; correct the list", "f05"],
 ["Figure 4A&ndash;B (alpha by cluster)", "ok", "Normalised-value Chao1", "HD &gt; ID &gt; LD", "Same order on rarefied counts: Shannon 4.99/4.75/4.42, observed 3246/3152/2892, Chao1 3508/3438/3183; KW p&lt;1e-90",
  "Redraw from rarefied counts (optional)", "f04"],
 ["Figure 4C (PERMANOVA between clusters)", "drop", "Circular: clusters were built from the same distances, so p&lt;0.05 is guaranteed", "PERMANOVA p&lt;0.05", "&mdash;",
  "Drop the test; keep the ordination as description", ""],
 ["Figure 4D + genus paragraph", "redo", "Heatmap of mean normalised values, not a DA result, although captioned as ANCOM-BC",
  "20 genera named with a direction",
  "LinDA (bias-corrected, age/sex): 200 genera; LD vs HD 119 higher in HD, 47 higher in LD. 16 of 20 named directions hold; not supported: Eubacterium HD&gt;ID (ns), Mediterraneibacter HD&gt;ID (higher in ID), Gemmiger, Parabacteroides, Faecalibacterium LD&gt;HD (ns)",
  "Replace with corrected Fig 4D; edit 5 genus statements", "f06b"],
 ["Supp Tables 4&ndash;6 (species ANCOM-BC)", "num", "'Enriched/Depleted' labels inverted relative to the reference",
  "Labels as printed", "Same fits, relabelled with explicit 'higher in X': HD&ndash;ID 355 (196 HD / 159 ID), HD&ndash;LD 395 (191 HD / 204 LD), LD&ndash;ID 395 (237 LD / 158 ID)",
  "Replace tables", "f06"],
 ["Results: unhealthy score, GMHI + Supp Figs 3&ndash;4", "ok", "GMHI missed one health-scarce species (name mismatch)", "GMHI HD 0.30, ID 0.25, LD &minus;0.32", "0.29 / 0.25 / &minus;0.32; r=0.9999 with v6",
  "None (fix the name in code)", "f10"],
 ["Figure 5 (pairwise logistic) + Supp Table 7 (multinomial)", "ok", "&mdash;", "Medication LR &chi;&sup2;=30.47, smoking 13.71", "Reproduced exactly (McFadden R&sup2; 0.038)", "Report R&sup2; to convey weak discrimination", "f07"],
 ["Results: LDA", "text", "Proportion of trace computed incorrectly; accuracy not compared with chance",
  "LD1/LD2 51.3% / 48.7%", "90.4% / 9.6%; accuracy 0.46 (CV 0.45) vs 0.39 always predicting the largest cluster",
  "Correct numbers; state weak discrimination", "f07"],
 ["Supp Table 8 (within-cluster regression)", "ok", "&mdash;", "R&sup2;&lt;0.05", "Unchanged", "None", ""],
 ["Figure 6 + Supp Table 9 + functional text", "redo", "Stratified rows added to community totals (inflation median 1.36&times;, 5&ndash;95% 1.00&ndash;1.94&times;); UNMAPPED/UNINTEGRATED tested; cluster names mixed between reference fits; heatmap scaled twice",
  "LD vs ID 192/45; HD vs ID 90/133; HD vs LD 77/60. LD 'enriched in PWY-1269, PWY-6147 (isoprenoid), PWY-5005'; HD methanogenesis",
  "LinDA on unstratified CPM, 450 pathways: LD vs ID 177 higher LD / 45 higher ID; HD vs ID 130 / 68; HD vs LD 94 / 61. Methanogenesis (METHANOGENESIS-PWY, PWY-5209) highest in HD: holds. PWY-1269 and PWY-6147 are highest in ID, not LD. PWY-5005 is biotin (not isoprenoid) and is highest in LD",
  "Replace table and heatmap; rewrite LD/ID pathway sentences", "f08"],
 ["New table/figure: two continuous scores", "new", "Clusters explain little and are weakly separated (see audit)", "&mdash;",
  "Diversity score (R&sup2; 0.10): antibiotics &minus;0.46 SD, smoking &minus;0.25, obesity &minus;0.24, digestive &minus;0.22, diet +0.14 per SD. Prevotella score (R&sup2; 0.04): male +0.20, obesity +0.22",
  "Add as main or supplementary analysis", "f09"],
]

order = ["redo", "drop", "text", "num", "new", "ok"]
cnt = {k: sum(r[1] == k for r in ROWS) for k in order}
rows_html = "".join("<tr><td><b>%s</b></td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td><code>%s</code></td></tr>"
                    % (r[0], badge(r[1]), r[2], r[3], r[4], r[5], r[6]) for r in ROWS)
summary = " &middot; ".join("%s <b>%d</b>" % (badge(k), cnt[k]) for k in order if cnt[k])

html = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GCATmb v6: impact of corrections on tables and figures</title><style>
:root{--ink:#191919;--ink2:#666;--line:#e6e6e6;--soft:#f6f6f4}
body{font:15px/1.55 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:var(--ink);margin:0}
main{max-width:1240px;margin:0 auto;padding:32px 28px 80px}
h1{font-size:26px;margin:0 0 4px}h2{font-size:20px;margin:36px 0 10px;border-bottom:1px solid var(--line);padding-bottom:6px}
.sub{color:var(--ink2);margin:0 0 20px}.box{background:var(--soft);border-left:4px solid var(--ink);padding:14px 18px;margin:16px 0}
table{border-collapse:collapse;width:100%%;font-size:13px;margin:10px 0 18px}
th,td{border-bottom:1px solid var(--line);padding:7px 8px;text-align:left;vertical-align:top}th{background:var(--soft);font-weight:600;position:sticky;top:0}
code{font-size:12px;color:#444}img{max-width:100%%;border:1px solid var(--line)}figcaption{color:var(--ink2);font-size:13px;margin-bottom:22px}
.st{display:inline-block;font-size:11.5px;font-weight:600;padding:1px 7px;border-radius:3px;white-space:nowrap;border:1px solid #bbb}
.s0{background:#fff}.s1{background:#eef3fb;border-color:#9bb8e3}.s2{background:#fdf0e4;border-color:#e8a46b}.s3{background:#191919;color:#fff;border-color:#191919}.s4{background:#e8f5ec;border-color:#7cbf8e}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:18px}
</style></head><body><main>
<h1>GCATmb manuscript v6 &mdash; what the corrections change</h1>
<p class="sub">Every error flagged in the audit (<code>audit/GCATmb_audit_report.html</code>) re-implemented in <code>fixes/f01&ndash;f10</code>,
keeping the authors' data, covariates and models and changing only what each error required &middot; 2026-12-04</p>

<div class="box"><b>Bottom line.</b> No processing step needs redoing, and no headline conclusion is reversed. The demographic and
cluster-association results (Tables 1&ndash;2, Figure 5, GMHI, unhealthy score) stand with small number corrections. What must change:
the sequencing-depth and taxonomy-count text, the factor lists for alpha and beta diversity, the LDA numbers, Figure 4D (rebuilt as a
real differential-abundance result), and the functional analysis (Figure 6 / Supp Table 9), whose input double counted. In the corrected
functional analysis the overall picture is similar (methanogenesis highest in HD), but two of the pathways the text assigns to LD are
highest in ID. The circular PERMANOVA in Figure 4C should be dropped.<br><br>%s</div>

<h2>Item-by-item impact</h2>
<table><tr><th style="width:12%%">Manuscript item</th><th>Status</th><th style="width:17%%">What was wrong</th><th style="width:17%%">v6</th><th style="width:28%%">Corrected</th><th style="width:13%%">Action</th><th>Script</th></tr>
%s</table>

<h2>Methods of the corrections (where non-standard)</h2>
<ul>
<li><b>Alpha diversity:</b> integer ConQuR-corrected Bracken counts collapsed to species, rarefied once without replacement to the minimum depth (4.68 M; <code>vegan::rrarefy</code>), Shannon, observed richness and Chao1. Each factor tested with age and sex in the model (type-II F, all levels jointly); sex-specific factors within women/men adjusted for age; one BH correction per index.</li>
<li><b>Beta diversity:</b> Bray&ndash;Curtis on the published normalised table; <code>adonis2(by="margin")</code> with age and sex, 999 permutations; sex-specific variables within sex; one BH over all 44 factors.</li>
<li><b>Genus and pathway differential abundance:</b> LinDA (MicrobiomeStat; Zhou et al. 2022), a linear model on log-ratios with bias correction for the compositional reference shift, model <code>~ cluster + age + sex</code>, one BH over all features &times; contrasts. Used instead of ANCOM-BC because ANCOMBC could not be installed in this environment (its solver needs Rust); ANCOM-BC through a conda <code>bioconductor-ancombc</code> environment would reproduce the authors' exact method. A plain CLR model was rejected for direction: LD has fewer genera, which raises every CLR value and makes nearly all genera look higher in LD.</li>
<li><b>Pathways:</b> HUMAnN unstratified rows only, UNMAPPED/UNINTEGRATED removed, pathways in &lt;10%% of samples not tested, CPM treated as proportions.</li>
<li><b>LDA:</b> proportion of between-group variance from the squared singular values; classification accuracy with leave-one-out CV.</li>
</ul>

<h2>Corrected figures</h2>
<div class="grid">
%s
%s
%s
%s
</div>
%s

<h2>Files</h2>
<p>Corrected tables in <code>fixes/out/</code>: <code>Table1_corrected.xlsx</code>, <code>Table2_corrected.xlsx</code>, <code>SuppTable2_alpha_corrected.xlsx</code>,
<code>SuppTable3_beta_corrected.xlsx</code>, <code>SuppTables4-6_species_ANCOMBC_corrected.xlsx</code>, <code>genus_DA_LinDA.xlsx</code>,
<code>SuppTables7-8_models.xlsx</code>, <code>SuppTable9_pathways_LinDA_corrected.xlsx</code>, <code>NewTable_two_scores.xlsx</code>. Figures in <code>fixes/fig/</code>. Logs <code>fixes/out/f*_log.txt</code>.</p>
</main></body></html>
""" % (summary, rows_html,
       img("SuppFig2A_depth_corrected.png", "Supp Fig 2A corrected: raw read pairs and classified reads per sample"),
       img("Fig3A_alpha_corrected.png", "Fig 3A corrected: alpha diversity associations (rarefied counts, age/sex adjusted, BH)"),
       img("Fig3B_beta_corrected.png", "Fig 3B corrected: PERMANOVA R&sup2;, BH over all factors"),
       img("Fig4D_genus_corrected.png", "Fig 4D corrected: LinDA log2 fold change by contrast for the 20 genera named in the v6 text (Fig 4D corrected: LinDA log2 fold change by contrast, 25 genera with largest LD vs HD changegt;0 = higher in the first cluster)"),
       img("NewFig_two_scores_forest.png", "Proposed new figure: host factors and the two continuous microbiome scores (mutually adjusted, HC3 CI)"))
(D / "impact_report.html").write_text(html)
print("written", len(html))

# Builds the self-contained HTML audit report (figures embedded as base64).
import base64, pathlib

ROOT = pathlib.Path(__file__).resolve().parent
def img(name, cap):
    if not (ROOT / "fig" / name).exists():   # figure from a job still running
        return '<p><i>[%s not yet available]</i></p>' % name
    b = base64.b64encode((ROOT / "fig" / name).read_bytes()).decode()
    return '<figure><img src="data:image/png;base64,%s" alt="%s"><figcaption>%s</figcaption></figure>' % (b, cap, cap)

def table(head, rows, cls=""):
    h = "".join("<th>%s</th>" % x for x in head)
    r = "".join("<tr>" + "".join("<td>%s</td>" % c for c in row) + "</tr>" for row in rows)
    return '<table class="%s"><thead><tr>%s</tr></thead><tbody>%s</tbody></table>' % (cls, h, r)

def sev(s):
    return '<span class="sev %s">%s</span>' % (s.lower(), s)

robust = table(["Criterion", "Result", "Reading"], [
    ["Reproducibility of code", "Filter (502 sp), zero replacement, CLR and k-means reproduce exactly; 440/343/509", "OK"],
    ["k-means local optima (5 seeds)", "ARI 1.00", "OK"],
    ["Elbow (used in paper)", "No clear elbow; gradual decline", "Ambiguous"],
    ["Average silhouette", "k=2: 0.066; k=3: 0.062 (max at k=2). Authors' own plot shows the same", "Very weak (&lt;0.25 = no substantial structure)"],
    ["Calinski-Harabasz", "Max at k=2", "Does not support k=3"],
    ["Gap statistic", "Tibshirani rule: k=5", "Does not support k=3"],
    ["Between/total SS at k=3", "0.116 vs 0.099 (mean) / 0.106 (max) in Gaussian null with same covariance", "Only slightly above no-cluster data"],
    ["Bootstrap stability k=3", "median ARI 0.92; Jaccard HD 0.93, ID 0.94, LD 0.95; 90% of samples stable in &ge;90% resamples", "Stable"],
    ["Same, on null data", "Gaussian null k=3: ARI 0.67", "Real data clearly more stable than null"],
    ["Prediction strength", "k=2 0.63; <b>k=3 0.84</b>; k=4 0.66; k=5 0.67 (null k=3: 0.55)", "Supports k=3"],
    ["Technical confounding", "Batch p=0.54; raw depth p=0.77; no-ConQuR ARI 0.97", "Not technical"],
    ["Age/sex adjustment", "Unadjusted CLR ARI 0.93", "Adjustment is irrelevant"],
    ["Species filter", "prev 10%: 0.82; prev 25%: 0.22; prev 1%/0.01%: 0.32", "Sensitive"],
    ["Taxonomic level", "Genus-level CLR: 0.33", "Sensitive"],
    ["Algorithm", "PAM 0.18; Ward 0.23; GMM(3) 0.53 (BIC prefers 5); DMM(3) 0.41 (DMM fit unreliable, best k=7); Bray-Curtis PAM 0.17", "Partition is algorithm-specific"],
    ["What the clusters encode", "Shannon + log(Prevotella/Bacteroides) alone predict 76% of labels", "Diversity gradient &times; Prevotella axis"],
])

issues = [
    ["Critical", "HUMAnN pathway table double counted: unstratified totals summed with collapsed stratified rows (inflation 1.0&ndash;2.0&times;, pathway- and sample-specific); UNMAPPED/UNINTEGRATED kept as features; CPM fed to ANCOM-BC",
     "7_humann3_functionality/4_analisis_diferencial_MetaCyc/4_analisis_diferencial_humann_concat.Rmd l.108&ndash;145", "Use unstratified rows only, drop UNMAPPED/UNINTEGRATED, rerun all functional DA (Fig 6, Supp T9, text)"],
    ["Critical", "&ldquo;Reads&rdquo; reported are genome-length-normalised sums (median 6,465,485; 896,951&ndash;10.1M). Real classified reads: median 18,989,452 (2.54M&ndash;21.6M). Excluded sample 321140523 had 2.54M reads, so &ldquo;&lt;2M reads&rdquo; criterion is false",
     "1_preprocessing/6_post_kraken/5_number_of_reads.Rmd", "Report raw/post-QC read counts; restate the exclusion reason"],
    ["Major", "Clustering PERMANOVA (R&sup2;=0.116) and PCA separation are circular: tested on the same distance used to build clusters",
     "6_clusters/1_clusters.Rmd l.373&ndash;408", "Drop p-value; report silhouette, stability instead"],
    ["Major", "ANCOM-BC species Supp Tables 4&ndash;6: Enriched/Depleted labels inverted (lfc = other &minus; reference); current xlsx also swap ID/LD column names",
     "6_clusters/1_clusters.Rmd l.~1010&ndash;1060, ~1310&ndash;1360", "Fix sign convention and column mapping; regenerate tables and genus bar plots"],
    ["Major", "HUMAnN per-cluster narrative mixes cluster indices across reference fits: e.g. PWY-1269/PWY-6147 highest in ID (not LD); methanogenesis/PWY-5209 highest in HD (not ID). PWY-5005 (biotin) and PWY-6147 (pterin) are not isoprenoid pathways",
     "same HUMAnN Rmd, sections 5&ndash;6", "Rewrite after rerun"],
    ["Major", "Fig 4D / genus paragraph is a z-score of mean raw counts per cluster, not ANCOM-BC; every genus shows a &lsquo;high&rsquo; cluster. Mediterraneibacter HD&gt;ID and Acetatifactor ID&gt;LD not supported (Mediterraneibacter relative abundance is highest in LD: 0.63% vs HD 0.56%). Main butyrate producers are also highest in LD (Faecalibacterium 6.9% vs 5.9% HD; Roseburia 2.8 vs 1.4; Agathobacter 4.9 vs 3.2), so the &lsquo;healthy&rsquo; HD label must not be read as more butyrate producers",
     "6_clusters/1_clusters.Rmd heatmap", "Run genus-level DA or describe as descriptive"],
    ["Major", "Alpha diversity: &ldquo;10 factors&rdquo; uses raw p; with FDR only 6 (BMI, smoking, antibiotics, digestive, CRC, cancer). Multi-level factors keep only the 2nd coefficient (medication reported p=0.98; antibiotic contrast p&lt;1e-9 discarded). BH-FDR applied separately to the all-sex (35), women-only (8) and men-only (1) test sets",
     "4_diversity_analysis/1_diversity_all.Rmd", "Global F-test per variable; FDR"],
    ["Major", "Beta diversity: 21 at raw p, 17 at FDR; CVD listed (p=0.35), IBD omitted, diabetes listed twice; &ldquo;all p&lt;0.04&rdquo; false (rhinitis 0.046); PERMANOVA was vegan::adonis2, not RVAideMemoire; <code>p.adjust.m=&quot;fdr&quot;</code> is not an adonis2 argument (silently ignored)",
     "4_diversity_analysis/beta_R2_sp.R; result_beta_R2_BEC_sp.rds", "Correct text and Methods"],
    ["Major", "Rarefaction (replace=TRUE) and Chao1 on genome-length-normalised pseudo-counts; Chao1 singletons/doubletons meaningless",
     "0_rarefaction/GCAT_rarefied_ps_specie.R", "Rarefy raw integer counts without replacement, or drop Chao1"],
    ["Major", "Table 1: several rows from 1300-sample set (medication 891/231/178, probiotics, rhinitis, asthma, respiratory, HRT, breast cancer, province, cancer 137 vs 133, BMI). Text: digestive 30% (=25.7%), autoimmune 11% (=8.3%), urban 10.6% (=86.4%), women 682 (=679)",
     "Manuscript Table 1", "Regenerate from 1292 phyloseq sample_data"],
    ["Major", "Table 2: row labelled &lsquo;Antibiotics use&rsquo; is non-antibiotic medication; BMI counts out of date",
     "Manuscript Table 2", "Relabel; regenerate"],
    ["Major", "LDA: &lsquo;51.3%/48.7% of between-group variance&rsquo; is score variance after varimax; true split 90.4%/9.6%; accuracy 46% (CV 45%) vs 39% baseline, only 9 people predicted ID. 3-level ordinal predictors coded asymmetrically (&minus;1, 0.5, 1)",
     "6_clusters/2_feature_importance.Rmd l.~2886", "Report correctly; note weak discrimination"],
    ["Major", "Taxonomy counts and phylum percentages wrong: the 502 filtered species span 183 genera, 57 families, 10 phyla (text: 219/73/11, which come from filtering the genus/family/phylum tables separately). Phylum means are Bacillota 65.2%, Bacteroidota 24.2%, Pseudomonadota 4.3%, Actinomycetota 3.3%, Verrucomicrobiota 1.2%; the text gives Pseudomonadota 3.3% and Actinomycetota 1.2%, i.e. values shifted by one phylum",
     "Results (taxonomy paragraph, Fig 2A)", "Recompute from the 502-species table; correct text"],
    ["Minor", "Physical activity: p=0.003 driven by ID vs LD; HD vs LD p=0.064 (&lsquo;HD higher PA&rsquo; unsupported). Table prints means for a skewed variable", "Table 2 / text", "Report medians (66/73/60)"],
    ["Minor", "Stepwise models use raw (not residual) diversity; HD Shannon selects digestive + HTA (contradicts &lsquo;no variables&rsquo;); LMG absolute not %; Supp table numbering inconsistent (7/8/9)", "2_feature_importance.Rmd l.~2096", "Align text with outputs"],
    ["Minor", "LD-vs-ID ORs use LD as reference with ID outcome (Methods say HD reference for each pair)", "Fig 5 / Methods", "Reword or invert"],
    ["Minor", "GMHI: Hungatella hathewayi rename mismatch (28 not 27 species); constants not renormalised, contradicting Methods", "6_clusters/3_relaccio_GMHI.Rmd", "Fix name; correct Methods"],
    ["Minor", "Unhealthy score: digestive definition 316 vs Table 2 332; &le;40 vs &lt;40 MET; breast disease counted in 1 man", "5_healthy_mb/1_calcul_healthy_score.Rmd", "Harmonise"],
    ["Minor", "ConQuR used age+sex only; batch associated with urbanisation, education, medication; all 1300 in ConQuR. GTDB _A/_B suffix stripping merges 110 lineages. KNN imputation uses all columns incl. IDs/dates; 4 diet scores hard-coded", "1_preprocessing, 0_metadata", "Disclose in Methods"],
    ["Minor", "Figure 6 heatmap: <code>pheatmap(scale=\"column\")</code> applied to a matrix already z-scored by row (double scaling)", "HUMAnN Rmd, Fig 6", "Scale once"],
    ["Minor", "<code>1_taxonomy.Rmd</code> loads <code>GCAT_phyloseqobject_BEC.rds</code> (N=1,300) instead of <code>_BEC_net.rds</code> (N=1,292); Methods arithmetic 1,300 &minus; 7 = 1,293, not 1,292 (the low-depth exclusion is mentioned only later)", "3_taxonomy/1_taxonomy.Rmd; Methods", "Use the 1,292 object; state 1,300 &minus; 7 &minus; 1"],
    ["Minor", "Reproducibility: CLR/filter chunks eval=FALSE; helpers in microbiome/pipelines/*.R not in the repo; hard-coded absolute paths; duplicated Methods section on scores; Fig 2E/3B legends say Bray-Curtis (analysis is Aitchison)", "various", "Bundle helpers, relative paths, knit end-to-end"],
]
issues_tab = table(["Severity", "Issue", "Location", "Fix"], [[sev(a), b, "<code>%s</code>" % c, d] for a, b, c, d in issues], "issues")

claims = table(["Manuscript claim", "Verdict", "Evidence"], [
    ["&ldquo;Three distinct gut microbiome clusters were identified&rdquo;", sev("Partial"), "k=3 is reproducible and resampling-stable beyond null, but separation is very weak (silhouette 0.06, 3.5% negative, 11.6% variance); clusters are regions of a continuum, not distinct types. &lsquo;Distinct&rsquo; should go."],
    ["Elbow method determined k", sev("Weak"), "Elbow ambiguous; silhouette and CH favour k=2, gap k=5. Prediction strength (0.84) is the best argument for k=3 and should be reported."],
    ["&ldquo;identification of robust microbial clusters&rdquo; (Discussion)", sev("Partial"), "Robust to seeds, resampling, batch correction, age/sex adjustment, PC truncation; NOT robust to filter, taxonomic level or algorithm (ARI 0.17&ndash;0.53)."],
    ["Clusters differ in beta diversity (PERMANOVA)", sev("Invalid"), "Circular by construction."],
    ["HD highest / LD lowest alpha diversity", sev("Supported"), "Shannon (unrarefied) medians 4.99/4.75/4.49 (HD/ID/LD); but Chao1 computation is not valid on normalised counts."],
    ["&ldquo;HD more heterogeneous&rdquo;", sev("Untested"), "No dispersion test (betadisper) performed."],
    ["Table 2 differences, ORs, multinomial LR &chi;&sup2;", sev("Supported"), "Recomputed exactly (except mislabelled medication row and stale BMI counts)."],
    ["ID = Prevotella / smoking-associated", sev("Supported"), "ID has the highest Prevotella/Bacteroides ratio; smoking OR 2.38 vs HD. Causal language should be softened."],
    ["LD = Bacteroides, antibiotics, digestive disease, poor diet", sev("Supported"), "LD-high genera confirmed; OR antibiotics 2.92, digestive 1.58, diet 0.82."],
    ["Functional (HUMAnN) profiles per cluster", sev("Invalid"), "Input double counted and cluster indices mixed; must be rerun before any claim."],
    ["10 factors associated with alpha diversity; 21 with beta", sev("Error"), "6 and 17 after FDR; list errors."],
    ["Read depth and exclusion criterion", sev("Error"), "Numbers are normalised units, not reads."],
    ["&ldquo;502 taxa &hellip; 219 genera, 73 families, 11 phyla&rdquo;; phylum percentages", sev("Error"), "183 genera, 57 families, 10 phyla; Pseudomonadota 4.3% and Actinomycetota 3.3% (text values belong to the next phylum)."],
    ["HD linked to SCFA production / healthier functions (Discussion)", sev("Partial"), "HD is the most diverse, but the main butyrate producers (Faecalibacterium, Roseburia, Agathobacter) have their highest relative abundance in LD. Mediterraneibacter is also highest in LD."],
])

# Section 4: alternative groupings (scripts 09-14) ---------------------------
alt_summary = table(["Approach", "Question it answers", "Result", "Reading"], [
    ["1a. SigClust (Liu 2008)", "Is a 2-way split stronger than in one Gaussian cloud with the same spectrum?",
     "Whole data: cluster index 0.930 vs null 0.935&ndash;0.950, p&lt;0.001. Published pairs: 0.90&ndash;0.92 vs null median 0.93&ndash;0.94, all p&lt;1e-12",
     "Statistically non-Gaussian, but the gain is ~1&ndash;3%% of variance: significant because n=1292, not because groups are separated"],
    ["1b. Hartigan dip test, PC1&ndash;PC5", "Is there more than one mode along the main axes?",
     "p = 0.67, 0.98, 0.93, 0.46, 0.96", "No multimodality on any axis: one continuous cloud"],
    ["1c. M3C consensus clustering (John 2020)", "Which k gives the most reproducible consensus, relative to cluster-free reference data?",
     "Best k=3 (RCSI 1.86; k=4 0.63; k=5 0.56). PAC 0.06 vs 0.42 in null; p&lt;1e-5 (beta fit). M3C k=3 vs published: ARI 0.97",
     "Supports k=3 as the most <i>stable</i> partition (same message as prediction strength), not as separated groups"],
    ["2. DMM on read counts (Holmes 2012)", "Do count-based community types (as in FGFP enterotyping) recover the clusters?",
     "%(DMM_ROW)s", "%(DMM_READ)s"],
    ["3a. Published enterosignatures (Frioux 2023)", "How does GCAT map onto the 5 reference guilds?",
     "Median model fit 0.77 (6.6%% &lt; 0.4 poorly described). Primary ES: Firm 72%%, Prev 18%%, Bact 9%%, Esch 1%%, Bifi 0.2%%. Only 2%% of samples have one ES &gt; 0.9",
     "Most people are mixtures of guilds; clusters are not ES-pure (Fig 10)"],
    ["3b. De novo NMF on GCAT genera", "Does GCAT reproduce the guilds without supervision?",
     "Bi-cross-validation suggests 6 signatures (stable across 50 starts, cosine &ge;0.99). Cosine with published ES: Prev 0.99, Bact 0.87, Esch 0.84; Firm splits into an Agathobacter/Roseburia/Lachnospira (0.74) and an Oscillospiraceae/Alistipes/Akkermansia (0.54) signature; a Bifidobacterium/Blautia/Gemmiger signature (Bifi 0.26)",
     "The guild structure replicates in GCAT; the 6-signature model is a richer and externally comparable description than 3 clusters"],
], "issues")

score_tab = table(["Score", "What it measures", "R&sup2; covariates", "R&sup2; by clusters", "Covariates (FDR&lt;0.05), standardised &beta; [95%% CI]"], [
    ["Shannon", "species diversity", "0.061", "0.25", "antibiotics &minus;0.46 [&minus;0.62, &minus;0.30]; obesity &minus;0.27 [&minus;0.43, &minus;0.11]; digestive disease &minus;0.19 [&minus;0.32, &minus;0.06]"],
    ["log(Prevotella/Bacteroides)", "enterotype axis", "0.031", "0.54", "male +0.18 [0.06, 0.30]; age/10y &minus;0.12 [&minus;0.21, &minus;0.04]"],
    ["PC1 (10.1%%)", "diverse, Prevotella-rich &harr; Phascolarctobacterium/Anaerostipes; &asymp; ES_Prev (&rho; 0.67) &minus; ES_Bact (&minus;0.57)", "0.063", "0.64", "antibiotics &minus;0.35 [&minus;0.50, &minus;0.20]; male +0.20 [0.08, 0.31]; digestive &minus;0.19 [&minus;0.31, &minus;0.06]; diet +0.11/SD [0.05, 0.18]"],
    ["PC2 (7.7%%)", "uncultured Oscillospirales (CAG-*, UMGS) &harr; Prevotella; &asymp; ES_Firm (&rho; 0.57)", "0.076", "0.62", "smoker &minus;0.32 [&minus;0.50, &minus;0.13]; antibiotics &minus;0.31 [&minus;0.47, &minus;0.15]; obesity &minus;0.31 [&minus;0.47, &minus;0.15]; age/10y +0.12 [0.03, 0.20]; diet +0.08/SD [0.03, 0.14]"],
    ["PC3 (5.9%%)", "Bifidobacterium &harr; Alistipes; &asymp; ES_Bifi (&rho; 0.61)", "0.019", "0.02", "none"],
    ["ES_Bact", "Bacteroides guild", "0.034", "0.28", "male &minus;0.17 [&minus;0.29, &minus;0.05]; medication (global test)"],
    ["ES_Firm", "Firmicutes guild", "0.030", "0.22", "smoker &minus;0.33 [&minus;0.51, &minus;0.14]"],
    ["ES_Prev", "Prevotella guild", "0.030", "0.53", "none"],
    ["ES_Bifi", "Bifidobacterium guild", "0.014", "0.01", "none"],
    ["ES_Esch", "Escherichia guild", "0.044", "0.00", "ex-smoker +0.19 [0.07, 0.30]; diet &minus;0.08/SD [&minus;0.14, &minus;0.03]; age (global)"],
])

alt = """
<h2>4. Alternative ways to define groups, and continuous scores</h2>
<p>Four complementary approaches were run to obtain a more robust picture than one k-means partition: (1) formal <b>clusterability tests</b> against cluster-free data; (2) <b>Dirichlet-multinomial mixtures</b> on read counts, the method used for enterotypes in large cohorts, giving each person a membership probability; (3) <b>enterosignatures</b>, which describe each sample as a mixture of a few bacterial guilds (non-negative matrix factorisation) and can be compared with a published reference model; (4) <b>continuous scores</b> (diversity, Prevotella/Bacteroides, principal components, enterosignature weights) related to the same covariates as the published multinomial model.</p>
<p class="sub">Inputs: clustering input (age/sex-residualised CLR, 502 species) for (1); ConQuR-corrected integer Bracken counts (before genome-length normalisation) for (2), 495/502 filtered species matched plus an &lsquo;Other&rsquo; column (21%% of reads), subsampled to 10,000 reads/sample as in FGFP; genus relative abundances with GTDB lineages (UHGG) for (3), 1,126 genera (216 after the 0.1%%/5%% filter for de novo NMF); unadjusted CLR and Shannon for (4), because age and sex had been regressed out of the clustering input. Scripts <code>audit/09_prep.R</code>&ndash;<code>14_alt_figures.R</code>.</p>
%(alt_summary)s

<h3>4.1 Is there cluster structure at all?</h3>
%(f8)s
<p>Two different questions give two different answers. <b>Separation</b>: there is no multimodality along any principal axis, and the best 2-way split leaves 93%% of the variance within groups versus 94%% in Gaussian data &mdash; SigClust is &lsquo;significant&rsquo; only because 1,292 samples detect tiny departures from normality. <b>Reproducibility</b>: consensus clustering prefers k=3 over the null and over other k, and its k=3 solution is essentially the published one (ARI 0.97). The data contain a <i>stable way to cut a continuum in three</i>, not three separated groups.</p>

<h3>4.2 Model-based community types on counts (DMM)</h3>
%(f9)s
<p>%(DMM_TEXT)s</p>

<h3>4.3 Enterosignatures: people as mixtures of guilds</h3>
%(f10)s
<p>Mapped onto the published five-guild model, GCAT samples are well described (median fit 0.77) and mostly mixtures: the dominant guild exceeds 0.9 in only 2%% of people. HD and LD are both Firmicutes-dominated mixtures differing mainly in their Bacteroides share; ID is the Prevotella-rich end. A de novo factorisation of GCAT alone recovers the Prevotella, Bacteroides and Escherichia guilds almost exactly and splits Firmicutes in two &mdash; external replication of the axes that define the clusters.</p>

<h3>4.4 Continuous scores and covariates</h3>
<p>If groups are not clearly separated, a score keeps more information and is easier to relate to exposures. Each score (standardised) was regressed on all covariates of the published multinomial model plus age and sex jointly (linear model, HC3 robust SE, global tests for multi-level factors, BH-FDR over all scores &times; covariates; n=1,292, no missing data).</p>
%(score_tab)s
%(f11)s
<p>Covariates explain little of any score (R&sup2; 2&ndash;8%%) &mdash; as expected for the gut microbiome, where diet, medication and lifestyle together typically explain &lt;10%% of variation. The consistent signals are <b>antibiotics</b> (lower diversity and lower PC1/PC2: towards the Bacteroides, low-diversity end), <b>obesity</b> (lower diversity and PC2), <b>smoking</b> (lower PC2 and Firmicutes guild: towards Prevotella), <b>digestive disease</b> (lower diversity and PC1), <b>diet score</b> (higher PC1 and PC2), and <b>sex</b> (men more Prevotella). These are the same exposures that distinguish the clusters in Table 2 / Fig 5, so the scores reproduce the cluster story with explicit effect sizes and without discretisation. The three clusters capture 54&ndash;64%% of the variance of PC1, PC2 and log(P/B), but almost none of PC3 (Bifidobacterium/Alistipes) or of the Bifidobacterium and Escherichia guilds &mdash; information the clusters discard.</p>
%(f12)s
<p>Which summary carries more information about each exposure? Each exposure was modelled on age + sex plus one microbiome representation; the AIC gain penalises the extra parameters. PC1&ndash;3 (3 df) is the best or equal-best representation for smoking, antibiotics, digestive disease, hypertension, obesity and diet (e.g. diet: AIC gain 42 vs 13 for clusters); clusters are better only for education. Enterosignature weights carry age information that the other summaries miss but are weaker for disease variables. Nothing predicts CVD or physical activity.</p>

<h3>4.5 More explicable gradients: compositional axes at genus level</h3>
<p><b>Which data and geometry each analysis uses.</b> Microbiome profiles are compositions: sequencing gives relative, not absolute, abundances, so analyses should be scale-invariant and, ideally, based on log-ratios (Aitchison geometry). All gradient analyses here satisfy this.</p>
%(metric_tab)s
<p><b>Species vs genus.</b> PCA on species-level CLR gives each species equal weight, so genera with many species (Prevotella: 113 species in UHGG) dominate the first axis; at genus level the leading axis is instead the diversity/&lsquo;health&rsquo; axis and Prevotella moves to a later axis (RC4). Genus level is used here because named genera are easier to explain and the matrix is almost free of zeros (219 genera, 96.6%% of abundance, 0.8%% zeros after the 0.1%%/5%% filter), which makes the result insensitive to zero replacement (robust PCA without imputation gives the same first two axes: canonical correlation 1.00/0.99).</p>
<p><b>Rotation and alternatives.</b> PCA axes are linear combinations of all genera. Three ways to get more explicable dimensions were compared: (i) <b>varimax rotation</b> of the first 5 Aitchison PCs (same 5-dimensional space, 33%% of variance, but each axis concentrates on fewer genera, often of one family); (ii) <b>principal balances</b>, i.e. log-ratios between two groups of genera; (iii) <b>pairwise log-ratios</b> selected greedily to explain the most CLR variance (Greenacre 2019). Balances and single log-ratios are easier to write down but capture less variance (22%% and 24%% with 5 axes) and pick large or obscure groups here (first balance: 86 vs 59 genera; top ratios involve uncultured GTDB genera such as SFEL01, CAG-269). <b>Varimax is the best compromise</b>: same information as PCA, axes interpretable by family.</p>
%(f13)s
%(rc_tab)s
<p>The rotated axes relate to covariates in a more specific way than unrotated PCs: antibiotics, digestive disease and diet load on RC2 (UBA660/CAG-508 vs Bacteroidales&ndash;Enterobacteria; antibiotics &beta;=&minus;0.42, digestive &minus;0.34, diet +0.19/SD); sex and obesity on RC4 (Prevotella&ndash;Sutterellaceae vs Akkermansia; male +0.36, obese +0.23); education on RC5. The 5 genus axes carry clearly more information about exposures than the 3 clusters (e.g. diet AIC gain 81 vs 13, digestive disease 44 vs 13, smoking 29 vs 17), and more than balances or single log-ratios.</p>
%(f14)s
<p><b>UMAP and t-SNE</b> are useful pictures but poor scores: their axes have no meaning, distances between distant points are not preserved, results depend on tuning parameters and seed, and t-SNE in particular can create apparent clusters from continuous data. Here, at all settings, they show one continuous cloud with the published clusters as adjacent regions and smooth gradients of RC1 and RC4 across it. HDBSCAN on UMAP labels %(hdb_noise)s of samples as noise and its groups agree poorly with the published clusters (ARI %(hdb_ari)s): there are no islands. They should be used only for display, coloured by continuous scores.</p>
%(f15)s

<h3>4.6 A minimal framework: two rotated scores (from the second audit, verified)</h3>
<p>A second, independent audit (<code>report2.html</code>) proposed replacing the clusters with two scores: a varimax rotation of the first two PCs of the unadjusted species CLR (the plane in which k-means draws the clusters). I re-computed it (<code>audit/16_check_report2.R</code>). The rotation gives a <b>Diversity score</b> (Spearman &rho; with Shannon 0.68, with observed richness 0.76, almost unrelated to log P/B, 0.26) and a <b>Prevotella score</b> (&rho; with log P/B 0.73, with Shannon &minus;0.02). k-means on PC1&ndash;PC2 alone reproduces the published clusters (ARI 0.91), so these two scores contain the clusters: LD = low diversity, HD = high diversity, ID = high Prevotella.</p>
%(f16)s
%(two_tab)s
<p>For a fair comparison both representations use 2 degrees of freedom (3 clusters = 2 dummy variables; 2 scores = 2 slopes). The scores carry more information for 5 of 7 exposures, by a large margin for diet (AIC gain 40 vs 13) and obesity (19 vs 8); clusters are slightly better for hypertension and education. The 5 genus-level rotated axes of &sect;4.5 carry more information still, but use 5 df and are harder to explain. <b>The two-score framework is the simplest replacement for the clusters</b>: same biology, same exposures, a direct link to Shannon and the enterotype axis, and no arbitrary cut-points.</p>
<p><b>Points of the second audit that did not hold.</b> (i) It reported a correlation of &minus;0.23 between the diversity score and &lsquo;sequencing depth&rsquo;; with the real raw read pairs (n=1,292) the correlation is &minus;0.002 (Shannon &minus;0.03, richness &minus;0.05). The &minus;0.23 arises only with the total of Bracken-<i>classified</i> reads, which reflects the classification fraction (less diverse samples are better covered by the reference), not depth. (ii) It concluded that redundancy analysis shows &lsquo;only 1&ndash;2 host-associated axes&rsquo;; with the same 11 covariates I obtain R&sup2; 2.95%% (adjusted 1.8%%) and three significant constrained axes (permutation p = 0.002, 0.002, 0.042). (iii) Statements that the data &lsquo;prove there are no clusters&rsquo; overstate the evidence: the data show weak separation but a reproducible 3-way partition (&sect;3.2, &sect;4.1). Its proposal of sparse balances learned on one batch and validated on the other was not re-tested here.</p>
<div class="box"><b>Recommendation for the manuscript.</b> Keep the three groups as a descriptive device &mdash; they are the most stable 3-way partition (prediction strength 0.84; M3C best k=3) &mdash; but (i) describe them as positions along continuous gradients, (ii) add the continuous-score models as the primary association analysis or a sensitivity analysis, with effect sizes and FDR &mdash; the simplest choice is the two rotated scores of &sect;4.6 (Diversity, Prevotella), which contain the clusters and beat them on most exposures at equal df, and (iii) for explicable gradients use varimax-rotated genus-level Aitchison axes (&sect;4.5), interpreted by their leading genera/families, and (iv) report the enterosignature mapping so GCAT is comparable with other cohorts. %(DMM_REC)s</div>
"""

import json
metric_tab = table(["Analysis", "Input", "Transformation", "Geometry"], [
    ["Published clusters (k-means)", "ConQuR-corrected, genome-length-normalised species abundances; 502 species (&gt;0.1%% in &ge;5%%)", "zero replacement (cmultRepl SQ) &rarr; CLR &rarr; residualised on age, sex", "Aitchison (log-ratio)"],
    ["Shannon", "all 4,518 species, relative abundance", "&minus;&Sigma;p log p", "scale-invariant, not log-ratio"],
    ["log(Prevotella/Bacteroides)", "genus sums (amalgamations)", "log-ratio", "Aitchison"],
    ["Enterosignatures (NMF)", "genus relative abundances (TSS)", "non-negative factorisation (KL)", "parts-based, scale-invariant"],
    ["DMM", "ConQuR-corrected integer read counts", "multinomial subsample to 10,000", "count model"],
    ["Species PCs (&sect;4.4)", "same 502 species, unadjusted", "CLR", "Aitchison"],
    ["Genus axes (&sect;4.5)", "219 genera (&gt;0.1%% in &ge;5%%)", "cmultRepl SQ &rarr; CLR; RPCA: rclr on non-zero values only", "Aitchison"],
    ["UMAP / t-SNE", "genus CLR", "nonlinear embedding of Aitchison distances", "visual only"],
]) % {}
rc_tab = table(["Axis", "%% variance", "Positive pole (genus, family)", "Negative pole", "Correlates with"], [
    ["RC1 &lsquo;diversity&rsquo;", "11.1", "uncultured Oscillospirales/Christensenellales: CAG-349, UBA11512, CAG-312, Phil1, PeH17", "Enterocloster, Anaerostipes (Lachnospiraceae), Holdemania, Adlercreutzia, Streptococcus, Haemophilus", "Shannon r=0.59; species PC1 &rho;=0.69"],
    ["RC2", "9.2", "UBA660 / CAG-508 block: CAG-594, CAG-302, CAG-433, CAG-533", "Acidaminococcus, Flavonifractor, Escherichia, Alistipes, Parabacteroides", "ES_Bact &rho;=&minus;0.40; species PC1 &rho;=0.54"],
    ["RC3", "4.0", "CAG-239 family (CAG-267, 51-20, CAG-495), Gastranaerophilaceae (Melainabacteria)", "Dialister, Intestinibacter, Enterobacter, Escherichia, Klebsiella", "ES_Esch &rho;=&minus;0.28"],
    ["RC4 &lsquo;Prevotella&rsquo;", "4.2", "Duodenibacillus, Prevotella, Prevotellamassilia, Catenibacterium", "Akkermansia, Parasutterella, CAG-314", "ES_Prev &rho;=0.58; log P/B 0.52"],
    ["RC5", "4.5", "Senegalimassilia, Ellagibacter (Coriobacteriia), Enterobacteriaceae, Methanobrevibacter", "Barnesiella, Coprobacter, Tidjanibacter, Alistipes, Odoribacter (Bacteroidales)", "ES_Bact &rho;=&minus;0.57; ES_Bifi 0.50"],
]) % {}
two_tab = table(["Score", "Correlates (Spearman)", "R&sup2; covariates", "Covariates p&lt;0.05 (HC3), standardised &beta;"], [
    ["Diversity", "Shannon 0.68, richness 0.76, log P/B 0.26", "0.102", "antibiotics &minus;0.46; smoker &minus;0.25; obese &minus;0.24, overweight &minus;0.14; digestive disease &minus;0.22; diet +0.14/SD; male +0.11"],
    ["Prevotella", "log P/B 0.73, Shannon &minus;0.02", "0.038", "male +0.20; obese +0.22; smoker +0.22; age &minus;0.09/10y; secondary education &minus;0.30"],
]) % {}
DMM = json.loads((ROOT / "out" / "11_dmm_summary.json").read_text())
alt_summary = alt_summary % DMM
score_tab = score_tab % {}
alt = alt % dict(DMM, alt_summary=alt_summary, score_tab=score_tab, metric_tab=metric_tab, rc_tab=rc_tab,
    hdb_noise="50%", hdb_ari="0.15", two_tab=two_tab,
    f16=img("f16_two_scores.png", "Figure 16. Left: the two varimax-rotated species scores, coloured by published cluster. Right: information about each exposure carried by the 3 clusters vs the 2 scores, both with 2 df (AIC gain over age + sex)."),
    f13=img("f13_axes.png", "Figure 13. Genus-level Aitchison variance captured by PCA/varimax, principal balances and greedy pairwise log-ratios; leading loadings of the five varimax-rotated axes (genus, family)."),
    f14=img("f14_rc_cov.png", "Figure 14. Rotated axes regressed on covariates, and information about exposures carried by clusters vs genus-level compositional representations."),
    f15=img("f15_embed.png", "Figure 15. UMAP (three neighbourhood sizes) and t-SNE of genus CLR, coloured by published cluster and by RC1/RC4."),
    f8=img("f8_clusterability.png", "Figure 8. Clusterability. Top left: PC1 density (grey = all samples; lines = published clusters). Top right: SigClust 2-means cluster index for GCATmb vs 1,000 Gaussian null datasets. Bottom: M3C consensus clustering vs 25 cluster-free reference datasets (PAC-based p and relative cluster stability index)."),
    f9=img("f9_dmm.png", "Figure 9. Dirichlet-multinomial mixtures on read counts: model evidence by k, membership certainty at k=3, and agreement with the published clusters."),
    f10=img("f10_es.png", "Figure 10. Published enterosignatures fitted to GCAT: per-sample guild weights by published cluster, weight of the dominant guild, and de novo NMF rank selection (bi-cross-validation)."),
    f11=img("f11_scores.png", "Figure 11. Continuous scores regressed jointly on covariates (standardised effects; numbers where FDR&lt;0.05) and variance of each score explained by the covariates and by the 3 clusters."),
    f12=img("f12_repr.png", "Figure 12. Information about each exposure (AIC gain over age + sex) carried by the 3 clusters, Shannon + log P/B, PC1&ndash;3, and enterosignature weights."))

css = """
:root{--ink:#191919;--ink2:#666;--line:#e6e6e6;--bg:#fff;--soft:#f6f6f4}
body{font:15px/1.55 system-ui,-apple-system,Segoe UI,Roboto,sans-serif;color:var(--ink);background:var(--bg);margin:0}
main{max-width:1080px;margin:0 auto;padding:32px 28px 80px}
h1{font-size:27px;margin:0 0 4px}h2{font-size:20px;margin:40px 0 10px;border-bottom:1px solid var(--line);padding-bottom:6px}
h3{font-size:16px;margin:24px 0 6px}.sub{color:var(--ink2);margin:0 0 20px}
.box{background:var(--soft);border-left:4px solid var(--ink);padding:14px 18px;margin:16px 0}
table{border-collapse:collapse;width:100%;font-size:13.5px;margin:10px 0 18px}
th,td{border-bottom:1px solid var(--line);padding:7px 8px;text-align:left;vertical-align:top}
th{font-weight:600;background:var(--soft)}code{font-size:12px;color:#444;word-break:break-word}
figure{margin:18px 0}img{max-width:100%;border:1px solid var(--line)}figcaption{color:var(--ink2);font-size:13px;margin-top:4px}
.sev{display:inline-block;font-size:11.5px;font-weight:600;padding:1px 7px;border-radius:3px;border:1px solid #bbb;white-space:nowrap}
.sev.critical,.sev.invalid,.sev.error{background:#191919;color:#fff;border-color:#191919}
.sev.major,.sev.weak,.sev.partial{background:#d9d9d9}
.sev.minor,.sev.untested{background:#fff}
.sev.supported{background:#fff;border-style:dashed}
ul li{margin:3px 0}
"""

html = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>GCATmb manuscript audit</title><style>%s</style></head><body><main>
<h1>GCATmb descriptive manuscript &mdash; code, claims and cluster robustness audit</h1>
<p class="sub">Manuscript_descriptive_v6.docx &middot; audit 2026-12-04 &middot; scripts in <code>audit/</code></p>

<h2>1. Question</h2>
<p>(a) Is the analysis code correct and does it match the Methods? (b) Do the data support the claims? (c) Are the three microbiome clusters (HD n=440, ID n=343, LD n=509) &mdash; the main claim &mdash; robust?</p>

<div class="box"><b>Bottom line.</b>
<ul>
<li>The clustering pipeline is <b>reproducible</b> and the k=3 k-means partition is <b>stable under resampling</b> well beyond what structureless data give (prediction strength 0.84 vs 0.55 under a null). Technical factors (batch, depth, ConQuR) do not drive it.</li>
<li>But the clusters are <b>weakly separated regions of a continuum</b> (silhouette 0.06; between-cluster variance 11.6%%, barely above 10.6%% for data with no clusters), defined mainly by a diversity gradient and a Prevotella-vs-Bacteroides axis. The specific partition changes substantially with the species filter, taxonomic level or algorithm (ARI 0.17&ndash;0.53). &ldquo;Distinct clusters&rdquo; and &ldquo;robust&rdquo; overstate the evidence; &ldquo;reproducible configurations / enterotype-like gradients&rdquo; is defensible.</li>
<li><b>Alternative groupings (&sect;4)</b> give a consistent picture: no multimodality on any axis; consensus clustering against a null and prediction strength both pick k=3 as the most <i>stable</i> cut and reproduce the published partition (ARI 0.97); people are mixtures of the known enterosignature guilds, which GCAT replicates de novo. <b>Continuous scores</b> (diversity, Prevotella/Bacteroides, PC1&ndash;PC2, guild weights) relate to the same exposures as the clusters (antibiotics, obesity, smoking, digestive disease, diet, sex) with explicit effect sizes, and carry as much or more information about most exposures than the 3 groups. The simplest replacement is <b>two varimax-rotated scores</b> (Diversity, Prevotella; &sect;4.6), which contain the clusters (ARI 0.91) and carry more information than them for 5 of 7 exposures at equal df.</li>
<li>Association results (Table 2, logistic ORs, multinomial) recompute exactly. Two <b>critical</b> errors need fixing before submission: the HUMAnN table is double counted (all functional results invalid as they stand) and read counts are reported in normalised units (exclusion criterion misstated). Several major reporting errors (inverted ANCOM-BC labels, FDR not applied as stated, Table 1 partly from the 1300 set, LDA variance) are listed in &sect;5.</li>
</ul></div>

<h2>2. Data and approach</h2>
<p>Inputs (read-only): <code>GCAT_phyloseqobject_BEC_net.rds</code> (4,518 species &times; 1,292 samples, genome-length-normalised ConQuR counts, 73 covariates), saved CLR matrix (502 species after prevalence filter: relative abundance &gt;0.1%% in &ge;5%% samples), cluster labels, all analysis Rmd scripts. Real read counts from <code>count_reads</code> and Bracken output.</p>
<p>Approach: (i) re-run the published pipeline from the phyloseq object and compare with the saved objects; (ii) code review of every step with recomputation of the manuscript numbers (two parallel reviewers covering preprocessing/diversity/Table 1 and cluster characterisation; critical findings verified independently); (iii) robustness analyses of the clustering:</p>
<ul>
<li><b>Number of clusters</b>: elbow, average silhouette, Calinski-Harabasz, gap statistic (scaled-PCA reference).</li>
<li><b>Null models</b>: 40 datasets each from a Gaussian with the same covariance as the data, and with independently permuted PC scores &mdash; i.e. data with the same correlation structure but no clusters. If k-means statistics on real data are similar to those on null data, the clusters are a partition of a continuum.</li>
<li><b>Stability</b>: 200 bootstrap resamples (clusterboot-style Jaccard per cluster, ARI vs reference), prediction strength (Tibshirani &amp; Walther 2005; &ge;0.8 = supported), each also computed on null data.</li>
<li><b>Sensitivity</b>: re-clustering under alternative reasonable choices (filters, genus level, no batch correction, no adjustment, PAM, Ward, Gaussian mixtures, Dirichlet-multinomial mixtures, classical Bray-Curtis enterotyping); agreement measured with adjusted Rand index (ARI: 1 identical, 0 chance).</li>
</ul>

<h2>3. Cluster robustness</h2>
%s
<h3>3.1 How many clusters?</h3>
%s
<p>The elbow is not sharp. Silhouette and CH both peak at k=2 and are uniformly tiny; the gap statistic keeps increasing to k=5. The authors' own silhouette plot (<code>6_clusters/figures/0_plot_inflexio_k_cluster.jpeg</code>) also peaks at k=2, but only the elbow is reported.</p>
%s
<p>Against data with the same covariance but no clusters, the observed between/total SS (0.116) and silhouette (0.062) are only slightly higher than the null maxima (0.106, 0.051): there is some non-Gaussian structure, but most of what k-means captures would also appear in structureless data.</p>
<h3>3.2 Stability</h3>
%s
<p>The k=3 partition is reproducible under resampling and clearly more stable than k=3 on null data (bootstrap ARI 0.92 vs 0.67; prediction strength 0.84 vs 0.55). k=3 is the only k reaching prediction strength 0.8 &mdash; the strongest argument in favour of the authors' choice and worth adding to the paper.</p>
<h3>3.3 Geometry</h3>
%s
<p>Samples form one continuous cloud; clusters are adjacent wedges with no gaps. Unstable samples lie on the boundaries. Silhouettes are all close to 0.</p>
<h3>3.4 Sensitivity to analytic choices</h3>
%s
<p>The solution is robust to seeds, ConQuR, the age/sex adjustment and PC truncation, partly robust to a stricter 10%% prevalence filter, but changes substantially with other filters, genus level or other algorithms. Model-based methods prefer different k (Gaussian mixture BIC: 5; DMM: non-monotonic evidence with best k=7, fit unreliable on normalised pseudo-counts).</p>
%s
<p>Two interpretable axes &mdash; Shannon diversity and log(Prevotella/Bacteroides) &mdash; reproduce 76%% of the labels: HD = high diversity, LD = low diversity &amp; Bacteroides, ID = Prevotella. This matches the known Prevotella/Bacteroides enterotype gradient and supports interpreting the clusters as positions along gradients.</p>

%s

<h2>5. Code and reporting issues</h2>
%s

<h2>6. Manuscript claims vs data</h2>
%s

<h2>7. Recommendations</h2>
<ul>
<li>Fix the two critical issues (HUMAnN double counting &rarr; rerun functional analysis; read counts) and regenerate Tables 1&ndash;2, Supp T4&ndash;6 and Fig 4D/6 from current data.</li>
<li>Reframe the main claim: &ldquo;three reproducible, weakly separated microbiome configurations along diversity and Prevotella&ndash;Bacteroides gradients&rdquo;. Remove &ldquo;distinct&rdquo; and the circular PERMANOVA; add a supplementary robustness figure (silhouette, prediction strength with null, bootstrap Jaccard, sensitivity ARI) &mdash; the material in &sect;3&ndash;4 can be reused.</li>
<li>Complement or replace the cluster associations with continuous scores &mdash; preferably the two rotated scores of &sect;4.6 (Diversity, Prevotella); alternatives in &sect;4.4&ndash;4.5: same exposures, explicit effect sizes, more information than the 3 groups for most exposures. Report the enterosignature mapping for comparability with other cohorts.</li>
<li>Apply FDR consistently as stated, report global tests for multi-level factors, fix the alpha-diversity rarefaction/Chao1, correct the taxonomy counts and phylum percentages, and correct the Methods (PERMANOVA package, GMHI normalisation, OR references).</li>
<li>Make the pipeline reproducible: include <code>microbiome/pipelines/*.R</code> helpers in the GitHub repo, relative paths, and knit each Rmd end-to-end (several chunks are <code>eval=FALSE</code> or fail).</li>
</ul>

<h2>8. Audit files</h2>
<p><code>audit/01_lineage_check.R</code>, <code>02_reproduce.R</code> (exact reproduction), <code>03_k_selection_stability.R</code>, <code>03b_null_stability.R</code>, <code>04_sensitivity.R</code>, <code>04b_noBEC.R</code>, <code>05_dmm.R</code> (Slurm), <code>06_verify_reads.R</code>, <code>07_figures.R</code>; alternative groupings and scores: <code>09_prep.R</code>, <code>10_clusterability.R</code> (SigClust, dip, M3C; Slurm), <code>11_dmm_counts.R</code> (Slurm), <code>12_enterosignatures.py</code> (cvanmf; uv env in <code>pyproject.toml</code>; Slurm), <code>13_scores.R</code>, <code>14_alt_figures.R</code>, <code>15_gradients.R</code>, <code>15b_rpca.py</code> (gemelli), <code>16_check_report2.R</code> (verification of the second audit); R packages sigclust/M3C/ConsensusClusterPlus installed in <code>.tmp/Rlib</code>; reviewer scripts and notes in <code>audit/agent_pre/</code> and <code>audit/agent_clu/</code>. Not verifiable here: shared helpers in <code>microbiome/pipelines/</code> and the UHGG genome-length reference (not mounted).</p>
</main></body></html>
""" % (css, robust,
       img("f1_ksel.png", "Figure 1. Choice of k on age/sex-adjusted CLR residuals. Grey x: mean silhouette at k=3 in Gaussian null data."),
       img("f2_null.png", "Figure 2. k=3 statistics on 80 null datasets without clusters vs GCATmb (black line)."),
       img("f3_stability.png", "Figure 3. Bootstrap ARI (200 resamples), per-cluster Jaccard, and prediction strength; grey x = same metric on Gaussian null data."),
       img("f4_geometry.png", "Figure 4. PCA of adjusted CLR residuals: published labels, per-sample bootstrap stability, and silhouette widths."),
       img("f5_sensitivity.png", "Figure 5. Agreement of alternative analyses with the published partition."),
       img("f6_drivers.png", "Figure 6. Clusters in the plane of Shannon diversity and Prevotella/Bacteroides log-ratio."),
       alt, issues_tab, claims)

(ROOT / "GCATmb_audit_report.html").write_text(html)
print("written", len(html) // 1024, "KB")

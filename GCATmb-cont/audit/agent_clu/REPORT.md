# Agent report: cluster downstream (ANCOMBC, Table 2, models, LDA, GMHI, scores, HUMAnN). Item 1 verified by reading code (lines 108-145).
1 CRITICAL HUMAnN: 7_humann3.../4_analisis_diferencial_humann_concat.Rmd l.108-145 sums unstratified rows + collapsed stratified rows -> double counting (ratio 1.00-2.00, mean 1.39, pathway/sample-specific). UNMAPPED/UNINTEGRATED kept as features; CPM input to ANCOMBC. All functional results must be rerun.
2 MAJOR HUMAnN per-cluster lists mix up cluster indices across reference fits -> text misattributes (PWY-1269, PWY-6147 highest in ID not LD; methanogenesis/PWY-5209 highest in HD not ID). PWY-5005 = biotin, PWY-6147 = pterin, not isoprenoid. Headline counts 192/45, 90/133, 77/60 match saved rds.
3 MAJOR ANCOMBC species Supp Tables 4-6 Enriched/Depleted labels inverted (lfc = other - ref, coded as enriched in ref). Current xlsx outputs also have swapped column names (vs2 = ID). Manuscript Supp T4 from older run.
4 MAJOR Fig 4D/genus paragraph: heatmap = z-score of mean raw ConQuR counts per cluster, not ANCOMBC; Mediterraneibacter HD>ID and Acetatifactor ID>LD unsupported; LD-high genera confirmed.
5 MAJOR Table 2 medication rows mislabelled: "Antibiotics use" row = non-antibiotic medication.
6 MAJOR LDA 51.3/48.7% is share after varimax of score variance; true between-group 90.4/9.6%. LDA accuracy 46% (CV 45%) vs 39% baseline; only 9 predicted ID.
7 MINOR physical activity p=0.003 driven by ID vs LD; HD vs LD p=0.064 -> "HD higher PA" unsupported. Report medians.
8 MINOR stepwise: vars_div trailing comma; raw not residual diversity; HD Shannon selects digestive+HTA (contradicts "no variables"); LMG absolute not %. Supp table numbering inconsistent.
9 MINOR LD vs ID OR uses LD reference with ID outcome; reword.
10 MINOR GMHI: Hungatella hathewayi rename mismatch (28 not 27); constants not renormalised (contradicts Methods).
11 MINOR unhealthy score: digestive def differs (316 vs 332), <=40 vs <40, breast disease counted in 1 man.
12 MINOR Table 2 BMI counts out of date (ID 118/86/139, LD 157/111/241).
Confirmed: Table 2 rest, all ORs, multinomial chi2, GMHI 5/7 & 27/43, ANCOMBC set sizes 284/326/287.

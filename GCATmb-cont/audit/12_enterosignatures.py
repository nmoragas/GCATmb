"""Option 3: describe each sample as a mixture of community types (NMF).

a) fit the published 5 enterosignatures (Frioux et al. 2023, cvanmf '5es')
   to GCAT genus relative abundances (UHGG = GTDB taxonomy)
b) de novo NMF on GCAT: rank by bi-cross-validation (as in Frioux 2023),
   compare de novo signatures with the published ones.
Inputs: .tmp/alt/genus_relab.tsv (audit/09_prep.R). Outputs: audit/out/12_*.
Run with PYTHONHASHSEED fixed: cvanmf genus matching iterates over sets, so
ambiguous matches can change with the hash seed (checked via HASH_CHECK).
"""
import os, sys, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from cvanmf import reapply, denovo, models

out = "audit/out"
y = pd.read_csv(".tmp/alt/genus_relab.tsv", sep="\t", index_col=0)
mode = sys.argv[1] if len(sys.argv) > 1 else "all"

# a) published model ------------------------------------------------------
d = reapply.reapply(y=y, model="5es", output_dir=None)
h = d.scaled("h").T                                    # samples x 5, rows sum 1
tag = os.environ.get("PYTHONHASHSEED", "na")
if mode == "hashcheck":                                 # only weights, for stability
    h.to_csv(f".tmp/alt/es_h_hash{tag}.tsv", sep="\t")
    sys.exit(0)
fm = d.feature_mapping.to_df()
matched = y.loc[y.index.isin(fm["input_feature"])].sum(axis=0)
pd.DataFrame({**{c: h[c] for c in h.columns},
              "model_fit": d.model_fit, "primary": d.primary_signature,
              "matched_abund": matched}).to_csv(f"{out}/12_es_samples.tsv", sep="\t")
summ = {"n_genera_input": int(y.shape[0]), "n_genera_mapped": int(fm.shape[0]),
        "n_model_genera": int(models.five_es().w.shape[0]),
        "median_matched_abund": float(matched.median()),
        "model_fit_median": float(d.model_fit.median()),
        "model_fit_lt04": float((d.model_fit < 0.4).mean()),
        "primary_counts": d.primary_signature.value_counts().to_dict(),
        "max_weight_gt05": float((h.max(axis=1) > 0.5).mean()),
        "max_weight_gt09": float((h.max(axis=1) > 0.9).mean())}

# b) de novo --------------------------------------------------------------
# same abundance filter as the manuscript, at genus level: >0.1% in >=5%
keep = ((y > 0.001).mean(axis=1) >= 0.05)
x = y.loc[keep]
x = x / x.sum(axis=0)
summ["denovo_genera"] = int(x.shape[0])
ranks = list(range(2, 11))
rs = denovo.rank_selection(x, ranks=ranks, shuffles=50, seed=4298, progress_bar=False)
tab = denovo.BicvResult.results_to_table(rs)
tab.to_csv(f"{out}/12_bicv.tsv", sep="\t")
summ["suggest_rank"] = {k: int(v) for k, v in denovo.suggest_rank(rs).items()}

decs = denovo.decompositions(x, ranks=ranks, random_starts=50, top_n=10,
                             seed=4298, progress_bar=False)
stab = denovo.signature_similarity(decs)
stab.to_csv(f"{out}/12_signature_stability.tsv", sep="\t")

# cosine similarity of de novo signatures with the 5 published ES (rank 5 and
# suggested ranks), after mapping GCAT genus names to model names
mp = dict(zip(fm["input_feature"], fm["model_feature"]))
W5 = models.five_es().w
def cos_to_es(dec):
    w = dec.w.copy()
    w.index = [mp.get(i) for i in w.index]
    w = w.loc[[i is not None for i in w.index]].groupby(level=0).sum()
    w = w.reindex(W5.index).fillna(0)
    a = w.values / np.linalg.norm(w.values, axis=0)
    b = W5.values / np.linalg.norm(W5.values, axis=0)
    return pd.DataFrame(a.T @ b, index=w.columns, columns=W5.columns)

rk = sorted(set([5] + list(summ["suggest_rank"].values())))
for r in rk:
    best = decs[r][0]
    cos_to_es(best).to_csv(f"{out}/12_cos_rank{r}.tsv", sep="\t")
    best.scaled("h").T.to_csv(f"{out}/12_denovo_rank{r}_samples.tsv", sep="\t")
    # top genera per de novo signature, for naming
    top = {c: best.w[c].sort_values(ascending=False).head(5).index.str.split(";").str[-1].tolist()
           for c in best.w.columns}
    summ[f"top_genera_rank{r}"] = top
with open(f"{out}/12_summary.json", "w") as f:
    json.dump(summ, f, indent=1, default=str)
print(json.dumps(summ, indent=1, default=str))

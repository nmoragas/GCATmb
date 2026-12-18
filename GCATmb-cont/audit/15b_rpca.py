"""Robust Aitchison PCA (Martino et al. 2019, gemelli) on the filtered genus table.

rclr = CLR computed on observed (non-zero) values only; zeros are treated as
missing and the low-rank structure is estimated by matrix completion, so no
pseudo-count / cmultRepl imputation is involved. Sensitivity check of the CLR
axes to zero handling. Input written by audit/15_gradients.R.
"""
import warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from biom import Table
from gemelli.rpca import rpca

g = pd.read_csv(".tmp/alt/genus_counts_filtered.tsv", sep="\t", index_col=0)  # genera x samples
# rclr needs counts-like data; genome-normalised pseudo-counts are scale-free per sample
tab = Table(np.round(g.values).astype(float), observation_ids=g.index.astype(str), sample_ids=g.columns.astype(str))
ord_, dist = rpca(tab, n_components=3, max_iterations=10)
s = ord_.samples.copy(); s.columns = ["RPCA1", "RPCA2", "RPCA3"]
s.to_csv("audit/out/15b_rpca_samples.tsv", sep="\t")
f = ord_.features.copy(); f.columns = ["RPCA1", "RPCA2", "RPCA3"]
f.to_csv("audit/out/15b_rpca_features.tsv", sep="\t")
print("proportion explained:", np.round(ord_.proportion_explained.values, 3))
for c in f.columns:
    o = f[c].sort_values()
    print(c, "| -:", list(o.index[:5]), "| +:", list(o.index[-5:][::-1]))

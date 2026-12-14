"""Null for script 13: for every gene with >=20-exon reads, pooled short(2..8 exons)/full(>=20 exons) in 2 mo vs 18-20 mo
cortex/hippocampus; rank Adgrl1-3 log odds-ratio within all genes with enough reads.
Usage: python scripts/14_encode_long_gene_null.py <encode_dir> <out_dir>"""
import sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
D, out = sys.argv[1:3]
R = pd.read_csv(f"{out}/encode_mouse_brain_longread_adgrl.tsv", sep="\t")
res = []
for t in ["cortex", "hippocampus"]:
    acc = {a: R[(R.tissue == t) & (R.age == a)].file.tolist() for a in ["2mo", "18-20mo"]}
    agg = {}
    for a, fl in acc.items():
        parts = []
        for f in fl:
            q = pd.read_csv(f"{D}/{f}.tsv", sep="\t"); c = q.columns[-1]
            q["cls"] = np.where(q.n_exons >= 20, "full", np.where((q.n_exons > 1) & (q.n_exons <= 8), "short", "other"))
            parts.append(q.groupby(["annot_gene_name", "cls"])[c].sum())
        agg[a] = pd.concat(parts, axis=1).sum(axis=1).unstack(fill_value=0)
    y, o = agg["2mo"].reindex(columns=["full", "short"], fill_value=0), agg["18-20mo"].reindex(columns=["full", "short"], fill_value=0)
    g = y.index.intersection(o.index)
    df = pd.DataFrame({"y_short": y.loc[g, "short"], "y_full": y.loc[g, "full"], "o_short": o.loc[g, "short"], "o_full": o.loc[g, "full"]})
    df = df[(df.y_full + df.o_full >= 15) & (df.y_full + df.y_short + df.o_full + df.o_short >= 25)]
    df["log2OR_aged"] = np.log2(((df.o_short + .5) / (df.o_full + .5)) / ((df.y_short + .5) / (df.y_full + .5)))
    df["pctile"] = df.log2OR_aged.rank(pct=True); df["tissue"] = t
    res.append(df)
    print(t, "genes tested:", len(df), " median log2OR:", round(df.log2OR_aged.median(), 3), " frac>0:", round((df.log2OR_aged > 0).mean(), 3))
    print(df.loc[df.index.intersection(["Adgrl1", "Adgrl2", "Adgrl3", "Nrxn1", "Nlgn1", "Dlg4"])].round(3).to_string())
pd.concat(res).to_csv(f"{out}/encode_long_gene_short_full_null.tsv", sep="\t")

"""Replicate the METSIM-array ADGRL2 ~ BMI finding in adipose RNA-seq, and test weight loss.

(1) GSE135134 METSIM subcutaneous adipose RNA-seq, 434 men (TPM; BMI, age, TIN, batch in GEO):
    log2(TPM+1) ~ BMI_z + age + TIN + batch, genome-wide (genes with mean TPM >= 1) to rank ADGRL2.
(2) GSE141221 DiOGenes adipose RNA-seq (counts): baseline (CID1), after 8-wk 800 kcal/d LCD (CID2),
    after 6-mo weight maintenance (CID3). Paired within-person log2CPM change, genome-wide one-sample t.
Usage: python scripts/17_adipose_rnaseq_obesity.py <GSE135134 dir> <GSE141221 dir> <out dir>
"""
import sys, gzip, re
import numpy as np, pandas as pd
from scipy import stats

d1, d2, out = sys.argv[1:4]
GENES = {"ENSG00000117114": "ADGRL2", "ENSG00000072071": "ADGRL1", "ENSG00000150471": "ADGRL3", "ENSG00000162618": "ADGRL4"}


def series_meta(path):
    rows = {}
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1"):
            f = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if f[0] == "!Sample_title":
                rows["title"] = f[1:]
            else:
                key = f[1].split(":")[0].strip()
                rows[key] = [x.rsplit(":", 1)[1].strip() if ":" in x else x for x in f[1:]]
    return pd.DataFrame(rows)


def ols_t(Y, X, j):
    """t for column j of design X, for every column of Y (n x g)."""
    XtX = np.linalg.inv(X.T @ X)
    B = XtX @ X.T @ Y
    R = Y - X @ B
    s2 = (R ** 2).sum(0) / (X.shape[0] - X.shape[1])
    se = np.sqrt(s2 * XtX[j, j])
    t = B[j] / se
    return B[j], t, 2 * stats.t.sf(np.abs(t), X.shape[0] - X.shape[1])


res = []
# ---- (1) METSIM RNA-seq
m = series_meta(f"{d1}/matrix.txt.gz")
tpm = pd.read_csv(f"{d1}/tpm.txt.gz", sep="\t", index_col=0)
tpm.index = tpm.index.str.split(".").str[0]
m = m.set_index("title").loc[tpm.columns.astype(str)]
bmi = m["bmi"].astype(float); age = m["age"].astype(float); tin = m["transcript integrity number"].astype(float)
batch = pd.get_dummies(m["sequencing batch"], drop_first=True).astype(float)
X = np.column_stack([np.ones(len(m)), (bmi - bmi.mean()) / bmi.std(), age, tin, batch.values])
keep = (tpm.mean(axis=1) >= 1) | tpm.index.isin(list(GENES))  # always test ADGRL1-4 (ADGRL3 is low in adipose)
Y = np.log2(tpm.loc[keep].T.values + 1)
b, t, p = ols_t(Y, X, 1)
g = pd.DataFrame({"beta_per_sd_bmi": b, "t": t, "p": p}, index=tpm.index[keep])
g["pct_abs_t"] = g.t.abs().rank(pct=True)
for e, s in GENES.items():
    if e in g.index:
        r = g.loc[e]
        res.append(dict(dataset="GSE135134 METSIM RNA-seq", gene=s, test="BMI (per SD)", n=len(m), beta=r.beta_per_sd_bmi,
                        t=r.t, p=r.p, genome_pct_abs_t=r.pct_abs_t, mean_tpm=tpm.loc[e].mean()))

# ---- (2) DiOGenes weight loss
m2 = series_meta(f"{d2}/matrix.txt.gz")
m2["key"] = m2["title"].str.replace(r"_S\d+$", "", regex=True).str.replace(r"b$", "", regex=True).str.replace("-", "_")
m2["cid"] = m2[[c for c in m2.columns if c.startswith("cid")][0]].str.upper()
m2 = m2.drop_duplicates("key").set_index("key")
cnt = pd.read_csv(f"{d2}/counts.csv.gz", index_col=0)
cnt.index = cnt.index.str.split(".").str[0]
cols = [c for c in cnt.columns if c in m2.index]
cnt = cnt[cols]
lib = cnt.sum(axis=0)
cpm = np.log2(cnt / lib * 1e6 + 1)
cpm = cpm.loc[(cnt / lib * 1e6).mean(axis=1) >= 1]
meta = m2.loc[cols, ["individual", "cid"]]
for a_, b_ in (("CID1", "CID2"), ("CID1", "CID3"), ("CID2", "CID3")):
    A = meta[meta.cid == a_].reset_index().drop_duplicates("individual").set_index("individual")["key"]
    B = meta[meta.cid == b_].reset_index().drop_duplicates("individual").set_index("individual")["key"]
    ids = A.index.intersection(B.index)
    D = cpm[B.loc[ids].values].values - cpm[A.loc[ids].values].values
    tt, pp = stats.ttest_1samp(D, 0, axis=1)
    gg = pd.DataFrame({"mean_dlog2": D.mean(1), "t": tt, "p": pp}, index=cpm.index)
    gg["pct_abs_t"] = gg.t.abs().rank(pct=True)
    for e, s in GENES.items():
        if e in gg.index:
            r = gg.loc[e]
            res.append(dict(dataset="GSE141221 DiOGenes", gene=s, test=f"{a_}->{b_} paired", n=len(ids), beta=r.mean_dlog2,
                            t=r.t, p=r.p, genome_pct_abs_t=r.pct_abs_t, mean_tpm=np.nan))

R = pd.DataFrame(res)
R.to_csv(f"{out}/adipose_rnaseq_obesity_adgrl.tsv", sep="\t", index=False)
print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

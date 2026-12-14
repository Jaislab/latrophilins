"""Is the age-related rise of ADGRL2-212 (and ADGRL3-201) specific, or shared by 3' fragments genome-wide?
For every eligible 3'-fragment transcript (scripts/07) in each GTEx brain region:
  fraction = fragment TPM / gene TPM;  fraction ~ age + RIN + ischemic time + sex + Hardy  -> t(age)
Then rank ADGRL2-212 / ADGRL3-201 within the null distribution of the same region.
Usage: python scripts/09_fragment_null_test.py <gtex_dir> <null_transcripts.tsv> <out_dir>"""
import sys
import numpy as np, pandas as pd
from scipy import stats
gdir, ntf, out = sys.argv[1:4]
X = pd.read_csv(f"{gdir}/tx_null_brain.tsv", sep="\t", index_col=0)
gene = X.pop("gene_id").str[:15]; X.index = X.index.str[:15]; gene.index = X.index
ann = pd.read_csv(ntf, sep="\t").set_index("transcript")
frags = [t for t in ann.index[ann.is_fragment] if t in X.index]
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID").dropna(subset=["SMRIN", "SMTSISCH"])
m = m.loc[m.index.intersection(X.columns)]
m["age"] = m.AGE.str[:2].astype(float).add(5) / 10
tot = X.groupby(gene).sum()
rows = []
for tis, idx in m.groupby("SMTSD").groups.items():
    d = m.loc[idx]
    Z = pd.get_dummies(d[["SEX", "DTHHRDY"]].fillna(-1).astype(int).astype(str), drop_first=True).astype(float)
    A = np.column_stack([np.ones(len(d)), d.age, d.SMRIN, d.SMTSISCH, Z.values]); inv = np.linalg.pinv(A.T @ A)
    gt = tot.loc[gene[frags].values, idx].values
    F = X.loc[frags, idx].values / np.where(gt > 0, gt, np.nan)
    ok = (np.nanmedian(gt, 1) >= 5) & (np.nanmean(F, 1) >= 0.05)          # expressed gene, non-trivial fragment
    for t, y, g in zip(np.array(frags)[ok], F[ok], gt[ok]):
        y = np.nan_to_num(y); b = inv @ A.T @ y; r = y - A @ b
        dof = len(y) - np.linalg.matrix_rank(A); se = np.sqrt((r @ r) / dof * np.diag(inv))
        rows.append(dict(tissue=tis, transcript=t, gene=gene[t], mean_frac=y.mean(), gene_tpm=np.median(g),
                         t_age=b[1] / se[1], t_RIN=b[2] / se[2]))
R = pd.DataFrame(rows); R.to_csv(f"{out}/fragment_null_brain_age.tsv", sep="\t", index=False)
summ = []
for tis, d in R.groupby("tissue"):
    s = dict(tissue=tis, n_fragments=len(d), null_median_t_age=d.t_age.median(), frac_null_positive=(d.t_age > 0).mean(),
             null_median_t_RIN=d.t_RIN.median())
    for lab, t in [("ADGRL2-212", "ENST00000402328"), ("ADGRL3-201", "ENST00000502815")]:
        v = d[d.transcript == t]
        if len(v):
            s[f"{lab}_t_age"] = v.t_age.iloc[0]; s[f"{lab}_pctile"] = (d.t_age < v.t_age.iloc[0]).mean()
            s[f"{lab}_z_vs_null"] = (v.t_age.iloc[0] - d.t_age.median()) / (stats.iqr(d.t_age) / 1.349)
    summ.append(s)
S = pd.DataFrame(summ); S.to_csv(f"{out}/fragment_null_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(S.round(3).to_string())

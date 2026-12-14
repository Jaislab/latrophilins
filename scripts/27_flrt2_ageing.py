"""FLRT2 in brain ageing, and its relation to the short ADGRL isoforms (GTEx v8 + mouse brain-region atlas).
GTEx, per brain region (covariates as scripts/09: RIN, ischaemic time, sex, Hardy):
  FLRT2 log2(TPM+1) ~ age + covariates                                 -> t(age)
  ADGRL2-212 / ADGRL3-201 fraction vs FLRT2: partial r after age + covariates
  ADGRL2-212 / ADGRL3-201 fraction ~ age + covariates (+ FLRT2)        -> does FLRT2 explain the age effect?
Mouse (GSE212336, gene level; scripts/03 output results/tables/mouse_age.tsv): Flrt2 log2 CPM per 10 months.
Usage: python scripts/27_flrt2_ageing.py <gtex_dir> <out_dir>"""
import sys
import numpy as np, pandas as pd
from scipy import stats
gdir, out = sys.argv[1:3]
SHORT = {"ADGRL2-212": ("ENST00000402328", "ENSG00000117114"), "ADGRL3-201": ("ENST00000502815", "ENSG00000150471")}
X = pd.read_csv(f"{gdir}/tx_null_brain.tsv", sep="\t", index_col=0)
gene = X.pop("gene_id").str[:15].values; X.index = X.index.str[:15]
K = pd.read_csv(f"{gdir}/flrt_tpm.tsv", sep="\t", skiprows=2, index_col=1).drop(columns="Name")
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID").dropna(subset=["SMRIN", "SMTSISCH"])
m = m.loc[m.index.intersection(X.columns).intersection(K.columns)]
m["age"] = m.AGE.str[:2].astype(float).add(5) / 10


def fit(A, y, j):
    inv = np.linalg.pinv(A.T @ A); b = inv @ A.T @ y; r = y - A @ b; df = len(y) - np.linalg.matrix_rank(A)
    t = b[j] / np.sqrt(r @ r / df * inv[j, j]); return b[j], t, 2 * stats.t.sf(abs(t), df)


rows = []
for tis, idx in m.groupby("SMTSD").groups.items():
    d = m.loc[idx]
    Z = pd.get_dummies(d[["SEX", "DTHHRDY"]].fillna(-1).astype(int).astype(str), drop_first=True).astype(float)
    A = np.column_stack([np.ones(len(d)), d.age, d.SMRIN, d.SMTSISCH, Z.values])
    fl = np.log2(K.loc["FLRT2", idx].astype(float).values + 1)
    b, t, p = fit(A, fl, 1)
    r = dict(tissue=tis.replace("Brain - ", ""), n=len(d), FLRT2_median_tpm=np.median(2 ** fl - 1), FLRT2_age_log2_per_decade=b, FLRT2_age_t=t, FLRT2_age_p=p)
    resid = lambda y: y - A[:, 2:] @ np.linalg.lstsq(A[:, 2:], y, rcond=None)[0]  # remove technical covariates (keep age)
    for lab, (tx, g) in SHORT.items():
        gt = X.loc[gene == g, idx].sum().values
        if np.median(gt) < 5: continue
        f = np.nan_to_num(X.loc[tx, idx].values / np.where(gt > 0, gt, np.nan))
        if f.mean() < 0.05: continue
        _, ta, pa = fit(A, f, 1)
        _, taf, paf = fit(np.column_stack([A, fl]), f, 1)
        _, tf, pf = fit(np.column_stack([A, fl]), f, A.shape[1])          # FLRT2 term, adjusted for age + covariates
        rr, rp = stats.pearsonr(resid(fl), resid(f))                       # covariate-adjusted, age left in
        r.update({f"{lab}_age_t": ta, f"{lab}_age_t_adjFLRT2": taf, f"{lab}_FLRT2_t_adjAge": tf, f"{lab}_FLRT2_p_adjAge": pf,
                  f"{lab}_r_FLRT2": rr, f"{lab}_r_FLRT2_p": rp})
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(f"{out}/gtex_flrt2_age_short_isoform.tsv", sep="\t", index=False)
pd.set_option("display.width", 260, "display.max_columns", 30)
print(R.round(3).to_string(index=False))
print("FLRT2 age t < 0 in", (R.FLRT2_age_t < 0).sum(), "/", len(R), "regions; sign test p =",
      stats.binomtest((R.FLRT2_age_t < 0).sum(), len(R)).pvalue)

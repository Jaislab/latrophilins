"""ADGRL2-212 (7TM+C-tail transcript) in ageing brain: robustness checks.
For each brain region: age effect on (a) 212 fraction, (b) log2 TPM of 212, (c) log2 TPM of full-length 205,
(d) 212 fraction restricted to RIN >= 7; plus the RIN coefficient itself.
Usage: python scripts/08_adgrl2_212_robustness.py <gtex_dir> <out_dir>"""
import sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
gdir, out = sys.argv[1:3]
tx = pd.read_csv(f"{gdir}/tx_tpm.tsv", sep="\t").set_index("transcript_id")
gid = tx.pop("gene_id").str[:15]
L2 = tx[gid == "ENSG00000117114"]; L2.index = L2.index.str[:15]
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID")
m["age"] = m.AGE.str[:2].astype(float).add(5) / 10; m["hardy"] = m.DTHHRDY.fillna(-1).astype(int).astype(str); m["sex"] = m.SEX.astype(str)
m = m[m.SMTSD.str.startswith("Brain")].dropna(subset=["SMRIN", "SMTSISCH"]); m = m.loc[m.index.intersection(L2.columns)]
tot = L2.sum(); f212 = L2.loc["ENST00000402328"] / tot
rows = []
for tis, idx in m.groupby("SMTSD").groups.items():
    d = m.loc[idx, ["age", "sex", "hardy", "SMRIN", "SMTSISCH"]].copy()
    d["frac"] = f212[idx]; d["l212"] = np.log2(L2.loc["ENST00000402328", idx] + 1)
    d["l205"] = np.log2(L2.loc["ENST00000370717", idx] + 1); d["ltot"] = np.log2(tot[idx] + 1)
    f = " ~ age + SMRIN + SMTSISCH + C(sex) + C(hardy)"
    r = dict(tissue=tis, n=len(d), mean_frac212=d.frac.mean(), mean_tpm212=L2.loc["ENST00000402328", idx].mean())
    for y in ["frac", "l212", "l205", "ltot"]:
        fit = smf.ols(y + f, data=d).fit(); r[f"{y}_age_t"] = fit.tvalues["age"]; r[f"{y}_age_p"] = fit.pvalues["age"]
        if y == "frac": r["frac_RIN_t"] = fit.tvalues["SMRIN"]
    hi = d[d.SMRIN >= 7]
    fit = smf.ols("frac" + f, data=hi).fit(); r["frac_RIN7_n"] = len(hi); r["frac_RIN7_age_t"] = fit.tvalues["age"]; r["frac_RIN7_age_p"] = fit.pvalues["age"]
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(f"{out}/adgrl2_212_robustness_brain.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(R.round(4).to_string())

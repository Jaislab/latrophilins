"""GTEx v8: ADGRL1-4 (+ligands) gene expression and isoform usage vs age, per tissue.

Model (per tissue, per feature): y ~ age(decade, bracket midpoint) + sex + Hardy scale (cat) + ischemic time + RIN
  gene level: y = log2(TPM+1)
  isoform level: y = isoform fraction (transcript TPM / sum of that gene's transcript TPMs)
Usage: python scripts/01_gtex_age.py <gtex_dir> <out_dir>
"""
import sys, re
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

gdir, out = sys.argv[1], sys.argv[2]
MIN_N = 70
ADGRL = {"ENSG00000072071": "ADGRL1", "ENSG00000117114": "ADGRL2",
         "ENSG00000150471": "ADGRL3", "ENSG00000162618": "ADGRL4"}

sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
meta = sa.merge(sp, on="SUBJID")
meta["age"] = meta.AGE.str.slice(0, 2).astype(float).add(5) / 10  # decade units, bracket midpoint
meta["sex"] = meta.SEX.map({1: "M", 2: "F"})
meta["hardy"] = meta.DTHHRDY.fillna(-1).astype(int).astype(str)
meta = meta.set_index("SAMPID")[["SMTSD", "age", "AGE", "sex", "hardy", "SMTSISCH", "SMRIN"]]
meta = meta.dropna(subset=["SMTSISCH", "SMRIN"])

def fit(df, y):
    d = df.copy(); d["y"] = y
    terms = ["age", "SMTSISCH", "SMRIN"]
    if d.sex.nunique() > 1: terms.append("C(sex)")
    if d.hardy.nunique() > 1: terms.append("C(hardy)")
    m = smf.ols("y ~ " + " + ".join(terms), data=d).fit()
    return m.params["age"], m.bse["age"], m.pvalues["age"]

def run(expr, label_of, level, min_expr):
    rows = []
    common = expr.columns.intersection(meta.index)
    for tis, idx in meta.loc[common].groupby("SMTSD").groups.items():
        if len(idx) < MIN_N: continue
        md = meta.loc[idx]
        for feat in expr.index:
            y = expr.loc[feat, idx].astype(float)
            if level == "gene":
                if y.median() < min_expr: continue
                yv = np.log2(y + 1)
            else:
                yv = y
                if yv.mean() < min_expr: continue
            b, se, p = fit(md, yv.values)
            rows.append(dict(tissue=tis, feature=feat, label=label_of(feat), n=len(idx),
                             mean=float(y.mean()), beta_per_decade=b, se=se, p=p))
    r = pd.DataFrame(rows)
    r["fdr"] = multipletests(r.p, method="fdr_bh")[1]
    return r.sort_values("p")

# ---- gene level
g = pd.read_csv(f"{gdir}/gene_tpm.tsv", sep="\t", skiprows=2).set_index("Name")
sym = g.pop("Description")
gres = run(g, lambda f: sym[f], "gene", 1.0)
gres.to_csv(f"{out}/gtex_gene_age.tsv", sep="\t", index=False)
print(gres[gres.label.str.startswith("ADGRL")].head(30).to_string())

# ---- isoform level (if transcript file is complete)
import os
if os.path.exists(f"{gdir}/tx.done"):
    t = pd.read_csv(f"{gdir}/tx_tpm.tsv", sep="\t").set_index("transcript_id")
    gid = t.pop("gene_id").str.replace(r"\..*", "", regex=True)
    t = t[gid.isin(ADGRL.keys())]; gid = gid[t.index]
    tot = t.groupby(gid).transform("sum")
    frac = t / tot.replace(0, np.nan)
    # also restrict to tissues where the parent gene is expressed (gene median TPM >= 2)
    tres = run(frac.fillna(0), lambda f: ADGRL[gid[f]], "tx", 0.05)
    gexp = gres.set_index(["tissue", "label"])["mean"]
    tres = tres[[ (r.tissue, r.label) in gexp.index and gexp[(r.tissue, r.label)] >= 2 for r in tres.itertuples()]]
    tres["fdr"] = multipletests(tres.p, method="fdr_bh")[1]
    tres.to_csv(f"{out}/gtex_isoform_fraction_age.tsv", sep="\t", index=False)
    print(tres.head(40).to_string())

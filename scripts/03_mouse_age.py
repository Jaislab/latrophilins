"""Mouse ageing: Adgrl1-4 vs age.
 (a) Tabula Muris Senis bulk (GSE132040; 17 organs, 1-27 mo)
 (b) Hahn et al. brain-region ageing atlas (GSE212336; 15 regions, 3-28 mo)
Counts -> CPM (library-size from all genes) -> log2(CPM+1); OLS y ~ age_months(/10) + sex per tissue.
Usage: python scripts/03_mouse_age.py <data_dir> <out_dir>"""
import sys, re, gzip
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
D, out = sys.argv[1], sys.argv[2]
GENES = ["Adgrl1", "Adgrl2", "Adgrl3", "Adgrl4", "Flrt1", "Flrt2", "Flrt3", "Tenm1", "Tenm2", "Tenm3", "Tenm4"]

def analyse(cpm, md, study):
    rows = []
    for tis, idx in md.groupby("tissue").groups.items():
        m = md.loc[idx]
        if m.age.nunique() < 3 or len(idx) < 12: continue
        for g in GENES:
            if g not in cpm.index: continue
            y = cpm.loc[g, idx]
            if y.median() < 1: continue
            d = m.copy(); d["y"] = np.log2(y.values + 1)
            f = "y ~ age" + (" + C(sex)" if d.sex.nunique() > 1 else "")
            r = smf.ols(f, data=d).fit()
            rows.append(dict(study=study, tissue=tis, gene=g, n=len(idx), median_cpm=y.median(),
                             log2fc_per_10mo=r.params["age"], se=r.bse["age"], p=r.pvalues["age"]))
    return pd.DataFrame(rows)

# (a) TMS bulk
c = pd.read_csv(f"{D}/GSE132040/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz", index_col=0)
c = c[~c.index.str.startswith("__")]
c.columns = c.columns.str.replace(".gencode.vM19", "", regex=False)
meta = pd.read_csv(f"{D}/GSE132040/GSE132040_MACA_Bulk_metadata.csv.gz").set_index("Sample name")
meta = meta.loc[meta.index.intersection(c.columns)]
meta = meta[pd.to_numeric(meta["characteristics: age"], errors="coerce").notna()]
meta = pd.DataFrame({"tissue": meta["source name"].str.replace(r"_\d+$", "", regex=True),
                     "age": meta["characteristics: age"].astype(float) / 10,
                     "sex": meta["characteristics: sex"]}, index=meta.index)
c = c[meta.index]; lib = c.sum(); keep = lib > 1e5; c, meta = c.loc[:, keep], meta[keep]
cpm = c.loc[c.index.intersection(GENES)] / lib[keep] * 1e6
a = analyse(cpm, meta, "TMS_bulk_GSE132040")
cpm.T.join(meta).to_csv(f"{out}/tms_adgrl_cpm.tsv", sep="\t")

# (b) brain-region atlas
c = pd.read_csv(f"{D}/GSE212336/GSE212336_BulkSeq_Counttable.txt.gz", sep="\t", index_col=0)
sm = {}
with gzip.open(f"{D}/GSE212336/GSE212336_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        v = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        if line.startswith("!Sample_source_name_ch1"): sm["tissue"] = v
        if line.startswith("!Sample_description") and v[0].startswith("BulkSeq_"): sm["col"] = v
        if line.startswith("!Sample_characteristics_ch1"): sm[v[0].split(":")[0]] = [x.split(": ", 1)[1] for x in v]
md = pd.DataFrame(sm).set_index("col")
md = pd.DataFrame({"tissue": md.tissue, "age": md["age (months)"].astype(float) / 10, "sex": md.Sex}, index=md.index)
md = md.loc[md.index.intersection(c.columns)]
c = c[md.index]; lib = c.sum()
cpm2 = c.loc[c.index.intersection(GENES)] / lib * 1e6
b = analyse(cpm2, md, "BrainAtlas_GSE212336")
cpm2.T.join(md).to_csv(f"{out}/brainatlas_adgrl_cpm.tsv", sep="\t")
res = pd.concat([a, b])
res["fdr"] = res.groupby("study").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
res.sort_values("p").to_csv(f"{out}/mouse_age.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(res[res.gene.str.startswith("Adgrl")].sort_values(["study","gene","tissue"]).to_string())

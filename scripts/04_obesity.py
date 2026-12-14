"""Obesity: latrophilin expression vs adiposity.
 (a) METSIM subcutaneous adipose, 770 men (GSE70353, HG-U219): y ~ trait(z) + age, all probes -> ADGRL rank among genome
 (b) Arner subcutaneous adipose, obese vs non-obese women (GSE25401, HuGene 1.0 ST): y ~ obese + age
 (c) Mouse hypothalamus HFD vs LFD x sex x fasted/refed (GSE358479): gene log2CPM and Adgrl isoform fractions
Usage: python scripts/04_obesity.py <data_dir> <out_dir>"""
import sys, gzip, io
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
D, out = sys.argv[1], sys.argv[2]

def series_matrix(path):
    ch, data, titles = {}, [], None
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    i0 = lines.index("!series_matrix_table_begin"); i1 = lines.index("!series_matrix_table_end")
    for l in lines[:i0]:
        v = [x.strip('"') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_title"): titles = v
        if l.startswith("!Sample_geo_accession"): gsm = v
        if l.startswith("!Sample_characteristics_ch1") and ": " in v[0]:
            ch[v[0].split(": ")[0]] = [x.split(": ", 1)[1] if ": " in x else np.nan for x in v]
    md = pd.DataFrame(ch, index=gsm); md["title"] = titles
    X = pd.read_csv(io.StringIO("\n".join(lines[i0 + 1:i1])), sep="\t", index_col=0)
    return md, X

def ols_all(X, md, formula_terms, key):
    """Fast OLS of every row of X on design; returns t, beta, p for `key`."""
    import statsmodels.api as sm
    d = pd.get_dummies(md[formula_terms], drop_first=True).astype(float)
    d.insert(0, "const", 1.0)
    A = d.values; Y = X[md.index].values.T
    beta, *_ = np.linalg.lstsq(A, Y, rcond=None)
    resid = Y - A @ beta; dof = A.shape[0] - A.shape[1]
    s2 = (resid ** 2).sum(0) / dof
    j = list(d.columns).index(key)
    se = np.sqrt(s2 * np.linalg.inv(A.T @ A)[j, j])
    t = beta[j] / se
    from scipy import stats
    return pd.DataFrame({"beta": beta[j], "se": se, "t": t, "p": 2 * stats.t.sf(np.abs(t), dof)}, index=X.index)

res = []
# (a) METSIM
md, X = series_matrix(f"{D}/GSE70353/GSE70353_series_matrix.txt.gz")
probes = {"11721890_s_at": "ADGRL1", "11721891_at": "ADGRL1", "11743568_a_at": "ADGRL2", "11745273_a_at": "ADGRL2",
          "11726897_s_at": "ADGRL3", "11726898_s_at": "ADGRL3", "11753153_a_at": "ADGRL3",
          "11727005_at": "ADGRL4", "11758653_s_at": "ADGRL4"}
X = X.astype(float)
X = X[X.mean(1) > X.mean(1).quantile(0.25)]  # drop lowest-expressed quartile for genome-wide ranking
traits = ["bmi", "whr", "totfa", "matsuda", "homair", "p_adipon", "p_crp", "s_tottg"]
for tr in traits:
    m = md[["age", tr]].apply(pd.to_numeric, errors="coerce").dropna()
    if tr in ("matsuda", "homair", "p_crp", "s_tottg", "p_adipon"): m[tr] = np.log(m[tr].clip(lower=1e-3))
    m["z"] = (m[tr] - m[tr].mean()) / m[tr].std()
    r = ols_all(X, m, ["z", "age"], "z")
    r["pct_rank_abs_t"] = r.t.abs().rank(pct=True)
    for p, g in probes.items():
        if p in r.index:
            res.append(dict(dataset="METSIM_adipose_GSE70353", contrast=f"per SD {tr}" + (" (log)" if tr in ("matsuda","homair","p_crp","s_tottg","p_adipon") else ""),
                            gene=g, feature=p, n=len(m), mean_expr=X.loc[p].mean(), beta=r.loc[p, "beta"], se=r.loc[p, "se"],
                            p=r.loc[p, "p"], genome_pct_rank=r.loc[p, "pct_rank_abs_t"]))
# (b) Arner GSE25401
md, X = series_matrix(f"{D}/GSE25401/GSE25401_series_matrix.txt.gz")
md["obese"] = md.title.str.contains("_Obese").astype(float); md["age"] = md.age.astype(float)
X = X.astype(float); X.index = X.index.astype(str)
r = ols_all(X, md, ["obese", "age"], "obese"); r["pct"] = r.t.abs().rank(pct=True)
for p, g in {"8034783": "ADGRL1", "7902565": "ADGRL2", "8095303": "ADGRL3", "7917182": "ADGRL4"}.items():
    res.append(dict(dataset="Arner_adipose_GSE25401", contrast=f"obese vs non-obese ({int(md.obese.sum())} vs {int((1-md.obese).sum())})",
                    gene=g, feature=p, n=len(md), mean_expr=X.loc[p].mean(), beta=r.loc[p, "beta"], se=r.loc[p, "se"],
                    p=r.loc[p, "p"], genome_pct_rank=r.loc[p, "pct"]))
adip = pd.DataFrame(res)
adip.to_csv(f"{out}/obesity_human_adipose.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(adip.to_string())

# (c) GSE358479 mouse hypothalamus
md, _ = (None, None)
with gzip.open(f"{D}/GSE358479/GSE358479_series_matrix.txt.gz", "rt") as fh:
    t = [l for l in fh if l.startswith("!Sample_title")][0]
titles = [x.strip('"\n') for x in t.split("\t")[1:]]
md = pd.DataFrame([x.split("_") for x in titles], columns=["mice", "id", "tissue", "sex", "diet", "state"])
md.index = md.id.str.replace("ID", ""); md = md[["sex", "diet", "state"]]
md["diet"] = pd.Categorical(md.diet, ["LFD", "HFD"]) if "LFD" in set(md.diet) else md.diet
print(md.value_counts().to_string())
xl = pd.read_excel(f"{D}/GSE358479/GSE358479_Results_matrix.xlsx", sheet_name=None)
G = xl["Genes"].set_index("gene_id"); sym = G.gene_name
cnt = G[[c for c in G.columns if str(c) in md.index]]; cnt.columns = cnt.columns.astype(str)
md = md.loc[cnt.columns]
lcpm = np.log2(cnt / cnt.sum() * 1e6 + 1)
keep = (cnt / cnt.sum() * 1e6).median(1) > 1
r = ols_all(lcpm[keep], md, ["diet", "sex", "state"], [c for c in pd.get_dummies(md[["diet"]], drop_first=True).columns][0])
r["fdr"] = multipletests(r.p, method="fdr_bh")[1]; r["gene"] = sym[r.index]; r["pct"] = r.t.abs().rank(pct=True)
gl = r[r.gene.isin(["Adgrl1", "Adgrl2", "Adgrl3", "Adgrl4", "Flrt2", "Flrt3", "Tenm2", "Tenm3", "Tenm4"])]
print("HFD effect (log2FC), hypothalamus, adj. sex+state:\n", gl.to_string())
gl.assign(dataset="Hypothalamus_HFDvsLFD_GSE358479").to_csv(f"{out}/obesity_mouse_hypothalamus_gene.tsv", sep="\t")
# diet x sex interaction per gene
rows = []
for gid in gl.index:
    d = md.copy(); d["y"] = lcpm.loc[gid].values
    for s in ["male", "female"]:
        mm = smf.ols("y ~ C(diet) + C(state)", data=d[d.sex == s]).fit()
        k = [x for x in mm.params.index if x.startswith("C(diet)")][0]
        rows.append(dict(gene=sym[gid], sex=s, log2fc_HFD=mm.params[k], p=mm.pvalues[k]))
    mi = smf.ols("y ~ C(diet)*C(sex) + C(state)", data=d).fit()
    rows.append(dict(gene=sym[gid], sex="diet x sex interaction", log2fc_HFD=mi.params.iloc[-2] if False else mi.params[[x for x in mi.params.index if ":" in x][0]],
                     p=mi.pvalues[[x for x in mi.params.index if ":" in x][0]]))
print(pd.DataFrame(rows).to_string())
pd.DataFrame(rows).to_csv(f"{out}/obesity_mouse_hypothalamus_by_sex.tsv", sep="\t", index=False)
# transcript-level isoform fractions
T = xl["Transcripts"].set_index("transcript_id"); T.columns = T.columns.astype(str); T = T[md.index]
tx2g = G.transcripts_ids.dropna().astype(str).str.split(r"[,;|\s]+", regex=True).explode().str.strip()
tx2g = pd.Series(tx2g.index, index=tx2g.values)
rows = []
for g in ["Adgrl1", "Adgrl2", "Adgrl3"]:
    gid = sym[sym == g].index[0]
    txs = [t for t in tx2g[tx2g == gid].index if t in T.index]
    sub = T.loc[txs]; frac = sub / sub.sum()
    for t in txs:
        if frac.loc[t].mean() < 0.05 and not t.startswith("ENSMUST00000198139"): continue  # always test Adgrl2-209 (short 7TM isoform)
        d = md.copy(); d["y"] = frac.loc[t].values
        mm = smf.ols("y ~ C(diet) + C(sex) + C(state)", data=d).fit()
        k = [x for x in mm.params.index if x.startswith("C(diet)")][0]
        rows.append(dict(gene=g, transcript=t, mean_frac=frac.loc[t].mean(), mean_counts=sub.loc[t].mean(),
                         delta_frac_HFD=mm.params[k], p=mm.pvalues[k]))
iso = pd.DataFrame(rows); iso["fdr"] = multipletests(iso.p, method="fdr_bh")[1]
print(iso.to_string()); iso.to_csv(f"{out}/obesity_mouse_hypothalamus_isoforms.tsv", sep="\t", index=False)

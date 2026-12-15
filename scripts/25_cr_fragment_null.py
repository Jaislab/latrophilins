"""Caloric / dietary restriction and fasting: Adgrl2-209 / Adgrl3-219 isoform fraction vs matched 3'-fragment null.

Raw reads (SRA) quantified with salmon 1.10 against Ensembl 114 GRCm39 cDNA + ncRNA (scripts/25a_cr_salmon_quant.sh;
GSE69952, GSE227689 and GSE289833 subsampled to the first 8M spots). Fraction = transcript NumReads / gene NumReads.
Null and filters as scripts/21 (cds_start_NF / mRNA_start_NF protein-coding transcripts with 5' end in the 3' half of
genes > 50 kb that also have a complete model; gene mean >= 100 reads, transcript mean >= 10, mean fraction >= 0.02),
applied within each dataset/tissue.
  GSE200820  hypothalamus, 3-mo CR (n=5) or calorie dilution (n=6) vs ad lib (n=6), male C57BL/6J
  GSE69952   hippocampus CA1, CR vs ad lib at 5 and 15 months (n=5-6 per group)
  GSE227689  aged (19-mo) female: ad lib vs late-onset DR (aDR), hypothalamus / posterior hippocampus / motor cortex
  GSE289833  8-wk male: 18-h fasted vs fed, hypothalamus and hippocampus (n=3 per group)
  GSE236077  male C57BL/6 on chow: 16-h (pair-housed) or 24-h (single-housed) fast vs chow, 5 brain regions each
             (Todorov et al. 2024 Sci Data; authors' QC 'ok' samples only; HFD arm not used; first 8M read pairs)
  GSE96627   male C57BL/6 on chow: 24-h fast vs ad lib, laser-captured ARC / PVN / VMH / DMH (n=4-6; all reads)
Usage: python scripts/25_cr_fragment_null.py <Ensembl mouse GTF> <cr data dir> <out tsv>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd
from scipy import stats

gtf, D, out = sys.argv[1:4]
TARGET = {"ENSMUST00000198139": "Adgrl2-209", "ENSMUST00000124117": "Adgrl3-219"}

genes, tx = {}, []
with gzip.open(gtf, "rt") as fh:
    for l in fh:
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[2] == "gene" and 'gene_biotype "protein_coding"' in f[8]:
            genes[re.search(r'gene_id "([^"]+)"', f[8]).group(1)] = (int(f[3]), int(f[4]))
        elif f[2] == "transcript":
            a = f[8]; tags = re.findall(r'tag "([^"]+)"', a)
            tx.append(dict(gene=re.search(r'gene_id "([^"]+)"', a).group(1), transcript=re.search(r'transcript_id "([^"]+)"', a).group(1),
                           biotype=re.search(r'transcript_biotype "([^"]+)"', a).group(1), start=int(f[3]), end=int(f[4]), strand=f[6],
                           start_NF="cds_start_NF" in tags or "mRNA_start_NF" in tags, any_NF=any(t.endswith("_NF") for t in tags)))
T = pd.DataFrame(tx)
G = pd.DataFrame(genes, index=["gs", "ge"]).T
T = T.join(G, on="gene", how="inner"); T["glen"] = T["ge"] - T["gs"]
T["rel5"] = np.where(T["strand"] == "+", (T["start"] - T["gs"]) / T["glen"], (T["ge"] - T["end"]) / T["glen"])
full = T[(T.biotype == "protein_coding") & ~T.any_NF].gene.unique()
frag = T[(T.biotype == "protein_coding") & T.start_NF & (T.rel5 > 0.5) & (T.glen > 50000) & T.gene.isin(full)]
tx2g = T.set_index("transcript").gene
cand_all = sorted(set(frag.transcript) | set(TARGET))

S = pd.read_csv(f"{D}/samples_all.tsv", sep="\t")
S = S[[os.path.exists(f"{D}/quant/{r}/quant.sf") for r in S.Run]].set_index("Run")
Q = {r: pd.read_csv(f"{D}/quant/{r}/quant.sf", sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads for r in S.index}
X = pd.DataFrame(Q); X.index = X.index.str.split(".").str[0]
X = X[X.index.isin(tx2g.index)]
print("samples quantified:", S.groupby("gse").size().to_dict())


def fractions(runs):
    x = X[runs]; gt = x.groupby(tx2g.reindex(x.index).values).sum()
    cand = [c for c in cand_all if c in x.index]
    g = gt.loc[tx2g[cand]].values
    F = x.loc[cand] / np.where(g > 0, g, np.nan)
    keep = (g.mean(axis=1) >= 100) & (x.loc[cand].mean(axis=1).values >= 10) & (F.mean(axis=1).values >= 0.02)
    keep |= F.index.isin(list(TARGET))
    return F[keep].T.fillna(0)


def tstat(Y, Xd, coef=1):
    Xd = np.asarray(Xd, float); XtX = np.linalg.pinv(Xd.T @ Xd); B = XtX @ Xd.T @ Y
    R = Y - Xd @ B; df = Xd.shape[0] - np.linalg.matrix_rank(Xd)
    return B[coef] / np.sqrt((R ** 2).sum(0) / df * XtX[coef, coef])


def dummies(d, cols):
    return pd.get_dummies(d[cols].astype(str), drop_first=True).astype(float).values if cols else np.empty((len(d), 0))


CON = []  # (dataset, contrast label, sample mask fn, effect column, treated value, covariate columns)
CON += [("GSE200820 hypothalamus", "CR vs ad lib", lambda s: (s.gse == "GSE200820") & s.treatment.isin(["calorie restriction", "control"]), "treatment", "calorie restriction", []),
        ("GSE200820 hypothalamus", "Calorie dilution vs ad lib", lambda s: (s.gse == "GSE200820") & s.treatment.isin(["calorie dilution", "control"]), "treatment", "calorie dilution", [])]
CON += [("GSE69952 hippocampus CA1", "CR vs ad lib (adj. age)", lambda s: s.gse == "GSE69952", "diet", "calorie-restricted", ["age"]),
        ("GSE69952 hippocampus CA1", "CR vs ad lib, 5 mo", lambda s: (s.gse == "GSE69952") & (s.age == "5 months"), "diet", "calorie-restricted", []),
        ("GSE69952 hippocampus CA1", "CR vs ad lib, 15 mo", lambda s: (s.gse == "GSE69952") & (s.age == "15 months"), "diet", "calorie-restricted", []),
        ("GSE69952 hippocampus CA1", "15 vs 5 mo (adj. diet)", lambda s: s.gse == "GSE69952", "age", "15 months", ["diet"]),
        ("GSE69952 hippocampus CA1", "15 vs 5 mo, ad lib", lambda s: (s.gse == "GSE69952") & (s.diet == "normal"), "age", "15 months", [])]
for tis in ["Hypothalamus", "Hippocampus (posterior)", "Motor cortex"]:
    CON.append(("GSE227689 19-mo female", f"aDR vs ad lib, {tis.lower()}", lambda s, t=tis: (s.gse == "GSE227689") & (s.tissue == t) & s.treatment.isin(["aDR", "AL"]), "treatment", "aDR", []))
for tis in ["hypothalamus", "hippocampus"]:
    CON.append(("GSE289833 8-wk male", f"Fasted 18 h vs fed, {tis}", lambda s, t=tis: (s.gse == "GSE289833") & (s.tissue == t), "treatment", "fasted, 18h", []))

REG36 = ["hypothalamus", "hippocampus", "prefrontal cortex", "superior colliculus", "inferior colliculus", "zona incerta"]
for dur in ("16 h", "24 h"):
    for tis in REG36:
        CON.append(("GSE236077 chow", f"Fasted {dur} vs chow, {tis}", lambda s, t=tis, du=dur: (s.gse == "GSE236077") & (s.tissue == t) & (s["experiment group"] == du), "treatment", "fasted", []))
    CON.append(("GSE236077 chow", f"Fasted {dur} vs chow, all regions (adj. region)", lambda s, du=dur: (s.gse == "GSE236077") & (s["experiment group"] == du), "treatment", "fasted", ["tissue"]))
for tis in ["hypothalamus", "hippocampus"]:
    CON.append(("GSE236077 chow", f"Fasted 16+24 h vs chow, {tis} (adj. study)", lambda s, t=tis: (s.gse == "GSE236077") & (s.tissue == t), "treatment", "fasted", ["experiment group"]))

for nuc in ["ARC", "PVN", "VMH", "DMH"]:
    CON.append(("GSE96627 chow nuclei", f"Fasted 24 h vs fed, {nuc}", lambda s, t=nuc: (s.gse == "GSE96627") & (s.tissue == t), "treatment", "fasted", []))
CON.append(("GSE96627 chow nuclei", "Fasted 24 h vs fed, all nuclei (adj. nucleus)", lambda s: s.gse == "GSE96627", "treatment", "fasted", ["tissue"]))

rows, allt, grows = [], [], []
SYM = {}
with gzip.open(gtf, "rt") as fh:
    for l in fh:
        if '\tgene\t' in l:
            m = re.search(r'gene_name "([^"]+)"', l)
            if m: SYM[m.group(1)] = re.search(r'gene_id "([^"]+)"', l).group(1)
GENES_CHECK = ["Flrt1", "Flrt2", "Flrt3", "Adgrl2", "Adgrl3"]
for ds, lab, sel, col, trt, cov in CON:
    d = S[sel(S)]
    if d[col].nunique() < 2 or len(d) < 5: print("skip", ds, lab, len(d)); continue
    F = fractions(list(d.index))
    Xd = np.column_stack([np.ones(len(d)), (d[col] == trt).astype(float), dummies(d, cov)])
    t = pd.Series(tstat(F.values, Xd), index=F.columns)
    null = t.drop([c for c in TARGET if c in t.index]).dropna()
    allt.append(pd.DataFrame({"dataset": ds, "contrast": lab, "transcript": t.index, "t": t.values}))
    x = X[list(d.index)]; gc = x.groupby(tx2g.reindex(x.index).values).sum(); gc = gc[gc.mean(axis=1) >= 20]
    Lg = np.log2(gc / gc.sum() * 1e6 + 1); tg = pd.Series(tstat(Lg.values.T, Xd), index=Lg.index)
    f209 = (x.loc["ENSMUST00000198139"] / gc.loc[SYM["Adgrl2"]]).values if SYM["Adgrl2"] in gc.index else None
    for gname in GENES_CHECK:
        e = SYM.get(gname)
        if e not in tg.index: continue
        r_ = stats.pearsonr(Lg.loc[e].values, f209) if f209 is not None else (np.nan, np.nan)
        grows.append(dict(dataset=ds, contrast=lab, n=len(d), gene=gname, t=tg[e], pct_genome=(tg < tg[e]).mean(),
                          log2fc=Lg.loc[e][(d[col] == trt).values].mean() - Lg.loc[e][(d[col] != trt).values].mean(),
                          r_with_Adgrl2_209=r_[0], r_p=r_[1]))
    for c, nm in TARGET.items():
        if c in t.index:
            fr = F[c]; tr = (d[col] == trt).values
            rows.append(dict(dataset=ds, contrast=lab, n=len(d), isoform=nm, t=t[c], null_n=len(null), null_median=null.median(),
                             pct=(null < t[c]).mean(), frac_ref=fr[~tr].mean(), frac_trt=fr[tr].mean()))
R = pd.DataFrame(rows); R.to_csv(out, sep="\t", index=False)
pd.DataFrame(grows).to_csv(out.replace(".tsv", "_genes.tsv"), sep="\t", index=False)
pd.concat(allt).to_csv(out.replace(".tsv", "_all_t.tsv"), sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

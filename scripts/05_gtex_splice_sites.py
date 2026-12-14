"""Splice-site-level PSI vs age in GTEx, using only full-length coding ADGRL isoforms
(excludes 5'/3'-truncated fragments, which are prone to RNA-degradation 3' bias).
Cassettes are derived automatically: protein segments (>=3 aa) present in some full-length isoforms but not others.
PSI(site) = sum TPM(full-length tx carrying segment) / sum TPM(all full-length tx of the gene).
Usage: python scripts/05_gtex_splice_sites.py <gtex_dir> <annotation.tsv> <out_dir>"""
import sys, difflib
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
gdir, annf, out = sys.argv[1:4]
ann = pd.read_csv(annf, sep="\t")
ann = ann[(ann.biotype == "protein_coding") & ann.seq.notna()]
ann = ann[~ann.seq.str.startswith("X") & (ann.aa_len > 1100)]  # full-length only
UNI = {"ADGRL1": [(25, 858, "ECD"), (859, 1096, "7TM"), (1097, 9999, "C-tail")],
       "ADGRL2": [(26, 851, "ECD"), (852, 1083, "7TM"), (1084, 9999, "C-tail")],
       "ADGRL3": [(20, 862, "ECD"), (863, 1104, "7TM"), (1105, 9999, "C-tail")]}
feats = []  # (gene, site_id, peptide, region)
for g, sub in ann.groupby("gene"):
    if g not in UNI: continue
    ref = sub.loc[sub.aa_len.idxmax()]
    segs = {}
    for _, r in sub.iterrows():
        sm = difflib.SequenceMatcher(None, ref.seq, r.seq, autojunk=False)
        for op, i1, i2, j1, j2 in sm.get_opcodes():
            if op == "equal": continue
            if i2 - i1 >= 3: segs.setdefault(ref.seq[i1:i2][:20], i1)  # segment of ref absent in r
            if j2 - j1 >= 3: segs.setdefault(r.seq[j1:j2][:20], i1)    # segment of r absent in ref
    for pep, pos in segs.items():
        reg = next(n for a, b, n in UNI[g] if pos <= b)
        feats.append((g, f"{g}:{pos+1}:{pep[:8]}", pep, reg, pos + 1))
    feats.append((g, f"{g}:Cterm_VTSL(PDZ)", "VTSL$", "C-term", int(ref.aa_len)))
F = pd.DataFrame(feats, columns=["gene", "site", "peptide", "region", "ref_pos"])
def has(seq, pep): return seq.endswith("VTSL") if pep == "VTSL$" else pep in seq
for _, f in F.iterrows():
    F.loc[_, "carriers"] = ",".join(ann[(ann.gene == f.gene) & ann.seq.apply(lambda s: has(s, f.peptide))].name)
    F.loc[_, "n_carriers"] = ((ann.gene == f.gene) & ann.seq.apply(lambda s: has(s, f.peptide))).sum()
F = F[(F.n_carriers > 0) & (F.n_carriers < F.gene.map(ann.gene.value_counts()))].drop_duplicates(["gene", "carriers"])
F.to_csv(f"{out}/adgrl_splice_site_definitions.tsv", sep="\t", index=False)
print(F.to_string())

# expression + metadata (reuse model from 01)
tx = pd.read_csv(f"{gdir}/tx_tpm.tsv", sep="\t").set_index("transcript_id").drop(columns="gene_id")
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
meta = sa.merge(sp, on="SUBJID").set_index("SAMPID")
meta["age"] = meta.AGE.str.slice(0, 2).astype(float).add(5) / 10
meta["sex"] = meta.SEX.astype(str); meta["hardy"] = meta.DTHHRDY.fillna(-1).astype(int).astype(str)
meta = meta.dropna(subset=["SMTSISCH", "SMRIN"]); meta = meta.loc[meta.index.intersection(tx.columns)]
rows = []
for g in F.gene.unique():
    fl = ann[ann.gene == g].transcript.tolist(); tot = tx.loc[fl].sum()
    for _, f in F[F.gene == g].iterrows():
        num = tx.loc[f.carriers_tx if False else ann[(ann.gene == g) & ann.name.isin(f.carriers.split(","))].transcript].sum()
        for tis, idx in meta.groupby("SMTSD").groups.items():
            if len(idx) < 70 or tot[idx].median() < 5: continue
            d = meta.loc[idx, ["age", "sex", "hardy", "SMTSISCH", "SMRIN"]].copy()
            d["y"] = (num[idx] / tot[idx]).values; d = d.dropna()
            terms = ["age", "SMTSISCH", "SMRIN"] + [f"C({c})" for c in ("sex", "hardy") if d[c].nunique() > 1]
            m = smf.ols("y ~ " + " + ".join(terms), data=d).fit()
            rows.append(dict(gene=g, site=f.site, region=f.region, tissue=tis, n=len(d), mean_full_length_tpm=tot[idx].mean(),
                             mean_psi=d.y.mean(), dpsi_per_decade=m.params["age"], se=m.bse["age"], p=m.pvalues["age"]))
R = pd.DataFrame(rows); R["fdr"] = multipletests(R.p, method="fdr_bh")[1]
R.sort_values("p").to_csv(f"{out}/gtex_splice_site_psi_age.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R.sort_values("p").head(30).to_string())

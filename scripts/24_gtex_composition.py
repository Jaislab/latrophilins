"""Does cell-type composition explain the age-related rise of ADGRL2-212 / ADGRL3-201 in GTEx brain?
Cell-type scores per sample = mean within-region z of log2(TPM+1) of marker genes (GTEx v8 gene TPM).
For every eligible 3'-fragment (same set and filters as scripts/09) refit
  base:     fraction ~ age + RIN + ischemic time + sex + Hardy
  adjusted: base + neuron + astrocyte + microglia + oligodendrocyte + OPC + endothelial scores
and rank ADGRL2-212 / ADGRL3-201 t(age) in the null of each model. Also reports t of each cell score for the two
short isoforms in the adjusted model (which cell-type signal tracks short-form use) and how each score changes with age.
Usage: python scripts/24_gtex_composition.py <gtex_dir> <null_transcripts.tsv> <out_dir>"""
import sys
import numpy as np, pandas as pd
gdir, ntf, out = sys.argv[1:4]
CELLS = {"neuron": ["SNAP25", "SYT1", "RBFOX3", "STMN2"], "astrocyte": ["GFAP", "AQP4", "SLC1A3", "ALDH1L1", "SLC1A2"],
         "microglia": ["CX3CR1", "P2RY12", "CSF1R", "C1QB", "TMEM119"], "oligodendrocyte": ["MBP", "PLP1", "MOG", "MOBP", "MAG"],
         "OPC": ["PDGFRA", "CSPG4", "OLIG1"], "endothelial": ["CLDN5", "FLT1", "PECAM1", "VWF"]}
SHORT = {"ADGRL2-212": "ENST00000402328", "ADGRL3-201": "ENST00000502815"}
X = pd.read_csv(f"{gdir}/tx_null_brain.tsv", sep="\t", index_col=0)
gene = X.pop("gene_id").str[:15]; X.index = X.index.str[:15]; gene.index = X.index
ann = pd.read_csv(ntf, sep="\t").set_index("transcript")
frags = [t for t in ann.index[ann.is_fragment] if t in X.index]
K = pd.read_csv(f"{gdir}/markers_tpm.tsv", sep="\t", skiprows=2, index_col=0)
K = K[~K.index.str.startswith("ENSG00000232995")].set_index("Description")     # drop RGS5 readthrough duplicate
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID").dropna(subset=["SMRIN", "SMTSISCH"])
m = m.loc[m.index.intersection(X.columns).intersection(K.columns)]
m["age"] = m.AGE.str[:2].astype(float).add(5) / 10
tot = X.groupby(gene).sum()

def fit(A, Y):
    inv = np.linalg.pinv(A.T @ A); B = Y @ A @ inv.T; R = Y - B @ A.T
    dof = A.shape[0] - np.linalg.matrix_rank(A)
    return B / np.sqrt(np.outer((R ** 2).sum(1) / dof, np.diag(inv)))

rows, srow, arow, summ = [], [], [], []
for tis, idx in m.groupby("SMTSD").groups.items():
    d = m.loc[idx]
    L = np.log2(K[idx].T + 1); Z = (L - L.mean()) / L.std()
    sc = pd.DataFrame({c: Z[g].mean(axis=1) for c, g in CELLS.items()})
    D = pd.get_dummies(d[["SEX", "DTHHRDY"]].fillna(-1).astype(int).astype(str), drop_first=True).astype(float)
    base = np.column_stack([np.ones(len(d)), d.age, d.SMRIN, d.SMTSISCH, D.values])
    adj = np.column_stack([base, sc.values])
    for c in CELLS:  # age trend of each composition score (same covariates)
        arow.append(dict(tissue=tis, cell=c, t_age=fit(base, sc[[c]].values.T)[0, 1]))
    gt = tot.loc[gene[frags].values, idx].values
    F = X.loc[frags, idx].values / np.where(gt > 0, gt, np.nan)
    ok = (np.nanmedian(gt, 1) >= 5) & (np.nanmean(F, 1) >= 0.05)
    tf, Y = np.array(frags)[ok], np.nan_to_num(F[ok])
    tb, ta = fit(base, Y), fit(adj, Y)
    R = pd.DataFrame({"tissue": tis, "transcript": tf, "t_age_base": tb[:, 1], "t_age_adj": ta[:, 1]})
    for j, c in enumerate(CELLS): R[f"t_{c}"] = ta[:, base.shape[1] + j]
    rows.append(R)
    s = dict(tissue=tis, n_donors=len(d), n_fragments=len(R), null_median_base=R.t_age_base.median(), null_median_adj=R.t_age_adj.median())
    for lab, t in SHORT.items():
        v = R[R.transcript == t]
        if len(v):
            v = v.iloc[0]
            s.update({f"{lab}_t_base": v.t_age_base, f"{lab}_pct_base": (R.t_age_base < v.t_age_base).mean(),
                      f"{lab}_t_adj": v.t_age_adj, f"{lab}_pct_adj": (R.t_age_adj < v.t_age_adj).mean()})
            srow += [dict(tissue=tis, isoform=lab, cell=c, t=v[f"t_{c}"], null_median=R[f"t_{c}"].median(),
                          pctile=(R[f"t_{c}"] < v[f"t_{c}"]).mean()) for c in CELLS]
    summ.append(s)
pd.concat(rows).to_csv(f"{out}/gtex_composition_fragment_null_all.tsv", sep="\t", index=False)
S = pd.DataFrame(summ); S.to_csv(f"{out}/gtex_composition_age_short_isoform.tsv", sep="\t", index=False)
C = pd.DataFrame(srow); C.to_csv(f"{out}/gtex_composition_short_isoform_celltype_t.tsv", sep="\t", index=False)
Aa = pd.DataFrame(arow).pivot(index="tissue", columns="cell", values="t_age"); Aa.to_csv(f"{out}/gtex_composition_score_age_t.tsv", sep="\t")
pd.set_option("display.width", 250, "display.max_columns", 20)
print(S.round(2).to_string()); print(C.pivot_table(index=["isoform", "cell"], values=["t", "pctile"], aggfunc="median").round(2))
print("age t of composition scores\n", Aa.round(1))

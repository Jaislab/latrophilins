"""Summary figures. Usage: python scripts/06_figures.py <data_dir> results"""
import sys, gzip, io
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D, R = sys.argv[1], sys.argv[2]
T = f"{R}/tables"
# Fig 1: GTEx age effects (gene level), heatmap of t-like (beta/se) with significance marks
g = pd.read_csv(f"{T}/gtex_gene_age.tsv", sep="\t"); g = g[g.label.str.startswith("ADGRL")]
g["z"] = g.beta_per_decade / g.se
piv = g.pivot(index="tissue", columns="label", values="z"); fdr = g.pivot(index="tissue", columns="label", values="fdr")
order = piv.index[piv.index.str.startswith("Brain")].tolist() + sorted(piv.index[~piv.index.str.startswith("Brain")])
piv, fdr = piv.loc[order], fdr.loc[order]
fig, ax = plt.subplots(figsize=(5.2, 13))
im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-6, vmax=6, aspect="auto")
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        if fdr.values[i, j] < 0.05: ax.text(j, i, "*", ha="center", va="center", fontsize=12)
ax.set_xticks(range(piv.shape[1]), piv.columns); ax.set_yticks(range(len(order)), order, fontsize=7)
ax.set_title("GTEx v8: age effect on expression\n(t-stat per decade; * FDR<0.05; grey = not expressed)", fontsize=9)
plt.colorbar(im, ax=ax, shrink=0.3, label="t (age)"); plt.tight_layout(); plt.savefig(f"{R}/figures/fig1_gtex_age_gene.png", dpi=150); plt.close()

# Fig 2: mouse brain atlas Adgrl1 vs age across 15 regions + TMS brain
b = pd.read_csv(f"{T}/brainatlas_adgrl_cpm.tsv", sep="\t", index_col=0)
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6))
for ax, gname in zip(axs, ["Adgrl1", "Adgrl2", "Adgrl3"]):
    for tis, d in b.groupby("tissue"):
        m = d.groupby((d.age * 10).round())[gname].apply(lambda x: np.log2(x + 1).mean())
        ax.plot(m.index, m - m.iloc[0], color="grey", alpha=0.5, lw=1)
    ax.axhline(0, color="k", lw=0.5); ax.set_title(f"{gname}: 15 mouse brain regions (GSE212336)", fontsize=9)
    ax.set_xlabel("age (months)"); ax.set_ylabel("log2 CPM, relative to 3 mo")
plt.tight_layout(); plt.savefig(f"{R}/figures/fig2_mouse_brain_age.png", dpi=150); plt.close()

# Fig 3: METSIM ADGRL2 vs BMI / Matsuda
with gzip.open(f"{D}/GSE70353/GSE70353_series_matrix.txt.gz", "rt") as fh: L = fh.read().split("\n")
ch = {}
for l in L:
    if l.startswith("!Sample_characteristics_ch1"):
        v = [x.strip('"') for x in l.split("\t")[1:]]; ch[v[0].split(": ")[0]] = [float(x.split(": ")[1]) if x.split(": ")[1] not in ("", "NA", "NULL") else np.nan for x in v] if v[0].split(": ")[0] not in ("tissue", "gender") else None
    if l.startswith('"11745273_a_at"'): y = np.array(l.split("\t")[1:], float)
fig, axs = plt.subplots(1, 2, figsize=(8, 3.6))
for ax, tr, lab in [(axs[0], "bmi", "BMI (kg/m²)"), (axs[1], "matsuda", "Matsuda index (log)")]:
    x = np.array(ch[tr], float); x = np.log(x) if tr == "matsuda" else x
    ok = ~np.isnan(x); ax.scatter(x[ok], y[ok], s=5, alpha=0.4)
    c = np.polyfit(x[ok], y[ok], 1); xs = np.linspace(x[ok].min(), x[ok].max(), 10); ax.plot(xs, np.polyval(c, xs), "r")
    ax.set_xlabel(lab); ax.set_ylabel("ADGRL2 (11745273_a_at, log2)"); ax.set_title(f"METSIM adipose, n=770 men  r={np.corrcoef(x[ok], y[ok])[0,1]:.2f}", fontsize=9)
plt.tight_layout(); plt.savefig(f"{R}/figures/fig3_metsim_adgrl2.png", dpi=150); plt.close()
print("ok")

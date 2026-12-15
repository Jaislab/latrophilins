"""24-h fast on chow, four laser-captured hypothalamic nuclei (GSE96627): Adgrl2-209 / Adgrl3-219 short isoform.

GSE96627: male C57BL/6 on chow, ad libitum fed vs 24-h fasted; ARC, PVN, VMH, DMH (n = 4-6 per group);
NuGEN Ovation RNA-Seq V2 (random + oligo-dT whole-transcript amplification), 50-bp single-end, 13-21M reads.
All reads quantified with salmon 1.10 (scripts/25a_cr_salmon_quant.sh; Ensembl 114 GRCm39). Full-length models as scripts/30.
  a     Adgrl2-209 % of Adgrl2 reads per nucleus, fed vs fasted (per mouse)
  b     per-mouse Adgrl2 log2(full-length / short), centred on the fed mean of the same nucleus
Adgrl3-219 is tabulated but not plotted: in these 50-bp single-end libraries salmon cannot resolve it from the other Adgrl3
models (reads swap between 219, 215, 218 and 221; several samples get 0), so it is not identifiable here.
Shift = OLS fasted vs fed per nucleus (95% CI); 'All nuclei' adjusts for nucleus. Ratio = log2((full + 0.5) / (short + 0.5)).
Usage: python scripts/32_fig_fasting_hypothalamic_nuclei.py <cr data dir> <Ensembl mouse GTF>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

D, mgtf = sys.argv[1:3]
T, F = "results/tables", "results/figures"
MAG, BLU = "#c2185b", "#1f5fa8"
TINT = {MAG: ["#f4c6d9", MAG], BLU: ["#c6d8ef", BLU]}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})

M = {"Adgrl2": dict(short="ENSMUST00000198139"), "Adgrl3": dict(short="ENSMUST00000124117")}
gid, rows = {}, []
with gzip.open(mgtf, "rt") as fh:
    for l in fh:
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[2] not in ("gene", "transcript") or not re.search(r'gene_name "Adgrl[23]"', f[8]): continue
        gn = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        if f[2] == "gene": gid[gn] = (int(f[3]), int(f[4]), f[6]); continue
        a = f[8]; tags = re.findall(r'tag "([^"]+)"', a)
        rows.append(dict(g=gn, tx=re.search(r'transcript_id "([^"]+)"', a).group(1), bt=re.search(r'transcript_biotype "([^"]+)"', a).group(1),
                         s=int(f[3]), e=int(f[4]), nf=any(t.endswith("_NF") for t in tags)))
A = pd.DataFrame(rows)
A["rel5"] = [((r.s - gid[r.g][0]) if gid[r.g][2] == "+" else (gid[r.g][1] - r.e)) / (gid[r.g][1] - gid[r.g][0]) for r in A.itertuples()]
for g in M:
    d = A[A.g == g]; M[g]["all"] = list(d.tx); M[g]["full"] = list(d[(d.bt == "protein_coding") & ~d.nf & (d.rel5 < 0.5)].tx)

S = pd.read_csv(f"{D}/samples_gse96627.tsv", sep="\t")
S = S[[os.path.exists(f"{D}/quant/{r}/quant.sf") for r in S.Run]].set_index("Run")
S["fasted"] = (S.state == "Fast").astype(float)
V = []
for r in S.index:
    q = pd.read_csv(f"{D}/quant/{r}/quant.sf", sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads
    q.index = q.index.str.split(".").str[0]; lib = q.sum()
    for g, h in M.items():
        tot, s, fl = q.reindex(h["all"]).sum(), q[h["short"]], q.reindex(h["full"]).sum()
        V.append(dict(Run=r, gene=g, lib_M=lib / 1e6, gene_reads=tot, short_reads=s, full_reads=fl, pct=100 * s / tot,
                      ratio=np.log2((fl + 0.5) / (s + 0.5)), cpm=1e6 * tot / lib))
V = pd.DataFrame(V).merge(S[["title", "nucleus", "state", "fasted"]], left_on="Run", right_index=True)
V.to_csv(f"{T}/gse96627_short_isoform_per_sample.tsv", sep="\t", index=False, float_format="%.4g")

NUC = [n for n in ["ARC", "PVN", "VMH", "DMH"] if V[V.nucleus == n].state.nunique() == 2]
V = V[V.nucleus.isin(NUC)]
NLAB = {"ARC": "Arcuate (ARC)", "PVN": "Paraventricular (PVN)", "VMH": "Ventromedial (VMH)", "DMH": "Dorsomedial (DMH)"}


def fit(d, y, cov):
    X = pd.concat([pd.Series(1.0, index=d.index), d.fasted] + ([pd.get_dummies(d[cov], drop_first=True).astype(float)] if cov else []), axis=1)
    r = sm.OLS(d[y].values, X.values).fit(); lo, hi = r.conf_int()[1]
    return dict(est=r.params[1], lo=lo, hi=hi, p=r.pvalues[1], n=len(d))


SH = []
for g in M:
    for n in NUC + ["All nuclei"]:
        d = V[V.gene == g] if n == "All nuclei" else V[(V.gene == g) & (V.nucleus == n)]
        if d.fasted.nunique() < 2: continue
        cov = ["nucleus"] if n == "All nuclei" else []
        fed, fa = d[d.fasted == 0], d[d.fasted == 1]
        SH.append(dict(gene=g, nucleus=n, n_fed=len(fed), n_fasted=len(fa), short_reads_median=d.short_reads.median(),
                       pct_fed=fed.pct.median(), pct_fasted=fa.pct.median(),
                       **{f"ratio_{k}": v for k, v in fit(d, "ratio", cov).items() if k != "n"},
                       **{f"pct_{k}": v for k, v in fit(d, "pct", cov).items() if k != "n"},
                       **{f"log2cpm_{k}": v for k, v in fit(d.assign(l=np.log2(d.cpm)), "l", cov).items() if k != "n"}))
SH = pd.DataFrame(SH); SH.to_csv(f"{T}/gse96627_fasting_short_isoform.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); print(SH.round(3).to_string())


def box(ax, data, pos, col, w):
    ax.boxplot(data, positions=pos, widths=w, showfliers=False, patch_artist=True, whis=(0, 100), orientation="horizontal",
               boxprops=dict(facecolor=col, edgecolor="#555555", lw=0.5), medianprops=dict(color="black", lw=0.8),
               whiskerprops=dict(color="#777777", lw=0.5), capprops=dict(color="#777777", lw=0.5))


def pct_panel(ax, g, col, labels):
    rng = np.random.default_rng(1)
    for i, n in enumerate(NUC):
        for k, (st, o) in enumerate((("Fed", -0.19), ("Fast", 0.19))):
            v = V[(V.gene == g) & (V.nucleus == n) & (V.state == st)].pct
            box(ax, [v], [i + o], TINT[col][k], 0.32)
            ax.scatter(v, i + o + rng.uniform(-0.07, 0.07, len(v)), s=8, color=col if st == "Fed" else "white", edgecolor="#333333", lw=0.3, zorder=3)
        r = SH[(SH.gene == g) & (SH.nucleus == n)].iloc[0]
        ax.text(1.0, i, f"P = {r.pct_p:.2g}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5, color="#444444")
    ax.set_yticks(range(len(NUC)), [NLAB[n] for n in NUC] if labels else []); ax.set_ylim(len(NUC) - 0.5, -0.6)
    ax.set_xlabel("Short isoform (%)"); ax.set_xlim(left=0)
    ax.set_title(f"{g}-{'209' if g == 'Adgrl2' else '219'}", fontsize=8, style="italic", color=col, loc="left", pad=2)


def ratio_panel(ax, g, col):
    rng = np.random.default_rng(2); ax.axvline(0, color="black", lw=0.5, zorder=0)
    for i, n in enumerate(NUC):
        d = V[(V.gene == g) & (V.nucleus == n)]; ref = d[d.state == "Fed"].ratio.mean()
        for k, (st, o) in enumerate((("Fed", -0.19), ("Fast", 0.19))):
            v = d[d.state == st].ratio - ref
            box(ax, [v], [i + o], TINT[col][k], 0.32)
            ax.scatter(v, i + o + rng.uniform(-0.07, 0.07, len(v)), s=8, color=col if st == "Fed" else "white", edgecolor="#333333", lw=0.3, zorder=3)
        r = SH[(SH.gene == g) & (SH.nucleus == n)].iloc[0]
        ax.text(1.0, i, f"P = {r.ratio_p:.2g}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5, color="#444444")
    ax.set_yticks(range(len(NUC)), []); ax.set_ylim(len(NUC) - 0.5, -0.6)
    ax.set_xlabel("log$_2$(full-length / short)\nrelative to fed mean")
    top = ax.secondary_xaxis("top", functions=(lambda x: 2 ** x, np.log2))
    top.set_xlabel("Fold change in full-length : short", fontsize=7, labelpad=3); top.tick_params(labelsize=7)
    top.set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])


fig = plt.figure(figsize=(5.6, 3.0))
gs = fig.add_gridspec(1, 2, wspace=0.12, left=0.25, right=0.97, top=0.76, bottom=0.2)
ax = [fig.add_subplot(gs[0, i]) for i in range(2)]
pct_panel(ax[0], "Adgrl2", MAG, True); ratio_panel(ax[1], "Adgrl2", MAG)
ax[0].text(-0.62, 1.0, "a", transform=ax[0].transAxes, fontsize=11, fontweight="bold", va="bottom")
ax[1].text(-0.03, 1.0, "b", transform=ax[1].transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
h = [Patch(facecolor=TINT[MAG][0], edgecolor="#555555", lw=0.5), Patch(facecolor=MAG, edgecolor="#555555", lw=0.5)]
fig.legend(h, ["Ad libitum fed (chow)", "Fasted 24 h"], ncol=2, loc="lower left", bbox_to_anchor=(0.25, 0.9), frameon=False, fontsize=7.5)
for e in ("png", "pdf"): fig.savefig(f"{F}/fig_fasting_hypothalamic_nuclei.{e}", dpi=300)

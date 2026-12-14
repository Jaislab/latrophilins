"""Companion to fig_short_isoform_age_diet: the short-isoform percentages and long:short ratios behind the t statistics.
  a,b  GTEx v8 brain: % ADGRL2-212 / ADGRL3-201 of gene expression by age group (20-49, 50-59, 60-79 y), 13 regions
  c    GTEx v8 brain: shift in log2(full-length / short), 60-79 vs 20-49 y, per region and pooled (OLS, 95% CI)
  d,e  Mouse hypothalamus (GSE358479): % Adgrl2-209 / Adgrl3-219 by diet x feeding state
  f    Mouse hypothalamus: per-mouse log2(full-length / short) by group, centred on the refed mean of the same diet
       (fasted vs refed OLS estimates per diet and pooled are written to the shift table)
% short = transcript / sum of all transcripts of the gene (GTEx TPM; GSE358479 counts), as in scripts 09 and 21.
Full-length = protein_coding models without any *_NF tag whose 5' end lies in the 5' half of the gene (complete receptor).
Ratio = log2((full-length + 0.5) / (short + 0.5)).
GTEx model per region: ratio ~ age group + RIN + ischaemic time + sex + Hardy (pooled: + region). Mouse: ratio ~ state + sex
(pooled: + diet). Mouse 375 (LFD fasted; 0 Adgrl2-209 counts at normal depth) is left out of the Adgrl2 ratio models.
Usage: python scripts/30_fig_short_isoform_percent_ratio.py <gtex dir> <GSE358479 dir> <Ensembl mouse GTF>
Writes results/figures/fig_short_isoform_percent_ratio.{png,pdf} and results/tables/short_isoform_percent_ratio_summary.tsv
"""
import sys, gzip, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

gdir, mdir, mgtf = sys.argv[1:4]
T, FIG = "results/tables", "results/figures"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
MAG, BLU = "#c2185b", "#1f5fa8"
TINT = {MAG: ["#f4c6d9", "#e27aa6", MAG], BLU: ["#c6d8ef", "#6f9fd6", BLU]}

# ---------------- GTEx
REG = [("Frontal Cortex (BA9)", "Frontal cortex (BA9)"), ("Cortex", "Cortex"), ("Anterior cingulate cortex (BA24)", "Anterior cingulate (BA24)"),
       ("Hippocampus", "Hippocampus"), ("Amygdala", "Amygdala"), ("Hypothalamus", "Hypothalamus"),
       ("Caudate (basal ganglia)", "Caudate"), ("Putamen (basal ganglia)", "Putamen"), ("Nucleus accumbens (basal ganglia)", "Nucleus accumbens"),
       ("Substantia nigra", "Substantia nigra"), ("Cerebellum", "Cerebellum"), ("Cerebellar Hemisphere", "Cerebellar hemisphere"),
       ("Spinal cord (cervical c-1)", "Spinal cord (C1)")]
H = {"ADGRL2": dict(gene="ENSG00000117114", short="ENST00000402328",
                    full=["ENST00000319517", "ENST00000359929", "ENST00000370713", "ENST00000370715", "ENST00000370717", "ENST00000370721",
                          "ENST00000370723", "ENST00000370725", "ENST00000370727", "ENST00000370728", "ENST00000370730", "ENST00000627151"]),
     "ADGRL3": dict(gene="ENSG00000150471", short="ENST00000502815",
                    full=["ENST00000504896", "ENST00000506700", "ENST00000506720", "ENST00000506746", "ENST00000507164", "ENST00000507625",
                          "ENST00000508693", "ENST00000508946", "ENST00000509896", "ENST00000511324", "ENST00000512091", "ENST00000514157",
                          "ENST00000514591", "ENST00000514996"])}
X = pd.read_csv(f"{gdir}/tx_null_brain.tsv", sep="\t", index_col=0)
gene = X.pop("gene_id").str[:15].values; X.index = X.index.str[:15]
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False, usecols=["SAMPID", "SMTSD", "SMRIN", "SMTSISCH"])
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID"); m = m.loc[m.index.intersection(X.columns)]
m["agegrp"] = pd.cut(m.AGE.str[:2].astype(int), [0, 49, 59, 99], labels=["20–49", "50–59", "60–79"])
AGES = ["20–49", "50–59", "60–79"]
G = {}
for g, h in H.items():
    sub = X[gene == h["gene"]]
    tot, s, f = sub.sum(), sub.loc[h["short"]], sub.loc[[t for t in h["full"] if t in sub.index]].sum()
    G[g] = pd.DataFrame({"pct": 100 * s / tot.where(tot > 0), "ratio": np.log2((f + 0.5) / (s + 0.5)), "tot": tot})

# ---------------- mouse GSE358479
M = {"Adgrl2": dict(short="ENSMUST00000198139"), "Adgrl3": dict(short="ENSMUST00000124117")}
gid = {}; rows = []
with gzip.open(mgtf, "rt") as fh:
    for l in fh:
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[2] not in ("gene", "transcript") or not re.search(r'gene_name "Adgrl[23]"', f[8]): continue
        gn = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        if f[2] == "gene": gid[gn] = (int(f[3]), int(f[4]), f[6]); continue
        a = f[8]; tags = re.findall(r'tag "([^"]+)"', a)
        rows.append(dict(g=gn, tx=re.search(r'transcript_id "([^"]+)"', a).group(1), name=re.search(r'transcript_name "([^"]+)"', a).group(1),
                         bt=re.search(r'transcript_biotype "([^"]+)"', a).group(1), s=int(f[3]), e=int(f[4]), nf=any(t.endswith("_NF") for t in tags)))
A = pd.DataFrame(rows)
A["rel5"] = [((r.s - gid[r.g][0]) if gid[r.g][2] == "+" else (gid[r.g][1] - r.e)) / (gid[r.g][1] - gid[r.g][0]) for r in A.itertuples()]
for g in M:
    d = A[A.g == g]; M[g]["all"] = list(d.tx)
    M[g]["full"] = list(d[(d.bt == "protein_coding") & ~d.nf & (d.rel5 < 0.5)].tx)
    print(g, "full-length models:", ", ".join(d[d.tx.isin(M[g]["full"])].name))
with gzip.open(f"{mdir}/GSE358479_series_matrix.txt.gz", "rt") as fh:
    t = [l for l in fh if l.startswith("!Sample_title")][0]
md = pd.DataFrame([x.strip('"\n').split("_") for x in t.split("\t")[1:]], columns=["mice", "id", "tissue", "sex", "diet", "state"])
md.index = md.id.str.replace("ID", "")
Y = pd.read_excel(f"{mdir}/GSE358479_Results_matrix.xlsx", sheet_name="Transcripts").set_index("transcript_id")
Y.index = Y.index.astype(str).str.split(".").str[0]; Y.columns = Y.columns.astype(str)
md = md.loc[[c for c in Y.columns if c in md.index]]; Y = Y[md.index].apply(pd.to_numeric, errors="coerce").fillna(0)
print("mouse groups:", md.groupby(["diet", "state"]).size().to_dict())
MG = {}
for g, h in M.items():
    tot = Y.loc[Y.index.intersection(h["all"])].sum(); s = Y.loc[h["short"]]; f = Y.loc[Y.index.intersection(h["full"])].sum()
    MG[g] = pd.DataFrame({"pct": 100 * s / tot, "ratio": np.log2((f + 0.5) / (s + 0.5))}).join(md)
GRP = [(d, s) for d in ("LFD", "HFD") for s in ("refed", "fasted")]
for d, s in GRP: assert ((md.diet == d) & (md.state == s)).any(), (d, s, md.diet.unique(), md.state.unique())

# ---------------- summary table
out = []
for g in G:
    for key, lab in REG:
        idx = m.index[m.SMTSD == f"Brain - {key}"]
        for a in AGES:
            v = G[g].loc[idx[m.loc[idx, "agegrp"] == a]]
            out.append(dict(dataset="GTEx v8", gene=g, group=lab, subgroup=a, n=len(v), pct_short_median=v.pct.median(),
                            pct_short_mean=v.pct.mean(), log2_full_short_median=v.ratio.median()))
for g in MG:
    for d, s in GRP:
        v = MG[g][(MG[g].diet == d) & (MG[g].state == s)]
        out.append(dict(dataset="GSE358479", gene=g, group=d, subgroup=s, n=len(v), pct_short_median=v.pct.median(),
                        pct_short_mean=v.pct.mean(), log2_full_short_median=v.ratio.median()))
S = pd.DataFrame(out); S.to_csv(f"{T}/short_isoform_percent_ratio_summary.tsv", sep="\t", index=False, float_format="%.4g")
print(S.groupby(["dataset", "gene", "subgroup"])[["pct_short_median", "log2_full_short_median"]].median().round(2).to_string())

# ---------------- ratio shifts
def ols(y, Xd, k):
    Xd = np.asarray(Xd, float); y = np.asarray(y, float); inv = np.linalg.pinv(Xd.T @ Xd); b = inv @ Xd.T @ y
    df = len(y) - Xd.shape[1]; se = np.sqrt(((y - Xd @ b) ** 2).sum() / df * inv[k, k]); q = stats.t.ppf(0.975, df)
    return dict(est=b[k], lo=b[k] - q * se, hi=b[k] + q * se, p=2 * stats.t.sf(abs(b[k] / se), df), n=len(y))


def dummies(d, cols):
    return pd.get_dummies(d[cols].fillna(-1).astype(str), drop_first=True).astype(float)


mm = m.dropna(subset=["SMRIN", "SMTSISCH"]).copy()
mm["reg"] = mm.SMTSD.str.replace("Brain - ", "")
SH = []
for g in G:
    d0 = mm.join(G[g].ratio)
    for key, lab in REG + [("__all__", "All regions")]:
        d = d0 if key == "__all__" else d0[d0.reg == key]
        cov = ["SEX", "DTHHRDY"] + (["reg"] if key == "__all__" else [])
        Z = pd.concat([pd.Series(1.0, index=d.index, name="int"), (d.agegrp == "50–59").astype(float).rename("a50"),
                       (d.agegrp == "60–79").astype(float).rename("a60"), d[["SMRIN", "SMTSISCH"]], dummies(d, cov)], axis=1)
        for k, a in ((1, "50–59"), (2, "60–79")):
            SH.append(dict(dataset="GTEx v8", gene=g, group=lab, contrast=f"{a} vs 20–49 y", **ols(d.ratio, Z, k)))
for g in MG:
    d0 = MG[g].drop(index=["375"]) if g == "Adgrl2" else MG[g]
    for lab, d in (("LFD", d0[d0.diet == "LFD"]), ("HFD", d0[d0.diet == "HFD"]), ("All", d0)):
        Z = pd.concat([pd.Series(1.0, index=d.index), (d.state == "fasted").astype(float), (d.sex == "male").astype(float)]
                      + ([(d.diet == "HFD").astype(float)] if lab == "All" else []), axis=1)
        SH.append(dict(dataset="GSE358479", gene=g, group=lab, contrast="fasted vs refed", **ols(d.ratio, Z, 1)))
SH = pd.DataFrame(SH); SH.to_csv(f"{T}/short_isoform_ratio_shift.tsv", sep="\t", index=False, float_format="%.4g")
print(SH.round(3).to_string())

# ---------------- plotting
def box(ax, data, pos, col, w):
    ax.boxplot(data, positions=pos, widths=w, showfliers=False, patch_artist=True, whis=(2.5, 97.5), orientation="horizontal",
               boxprops=dict(facecolor=col, edgecolor="#555555", lw=0.5), medianprops=dict(color="black", lw=0.8),
               whiskerprops=dict(color="#777777", lw=0.5), capprops=dict(color="#777777", lw=0.5))


def title(ax, g, col):
    ax.set_title(g, fontsize=8, style="italic", color=col, loc="left", pad=2)


def gtex_panel(ax, g, col, labels):
    for i, (key, lab) in enumerate(REG):
        idx = m.index[m.SMTSD == f"Brain - {key}"]
        for j, a in enumerate(AGES):
            box(ax, [G[g].loc[idx[m.loc[idx, "agegrp"] == a], "pct"].dropna()], [i + (j - 1) * 0.26], TINT[col][j], 0.22)
    for j, a in enumerate(AGES):
        box(ax, [G[g].loc[m.index[m.agegrp == a], "pct"].dropna()], [len(REG) + (j - 1) * 0.26], TINT[col][j], 0.22)
    ax.axhline(len(REG) - 0.5, color="#bbbbbb", lw=0.5)
    ax.set_yticks(range(len(REG) + 1), ([r[1] for r in REG] + ["All regions"]) if labels else [])
    ax.set_ylim(len(REG) + 0.55, -0.6); ax.set_xlabel("Short isoform (%)"); title(ax, g, col)


def mouse_panel(ax, g, col, labels):
    rng = np.random.default_rng(1)
    for i, (d, s) in enumerate(GRP):
        v = MG[g][(MG[g].diet == d) & (MG[g].state == s)]["pct"]
        box(ax, [v], [i], TINT[col][0] if s == "refed" else TINT[col][2], 0.55)
        ax.scatter(v, i + rng.uniform(-0.15, 0.15, len(v)), s=7, color="white" if s == "fasted" else col, edgecolor="#333333", lw=0.3, zorder=3)
    ax.set_yticks(range(len(GRP)), [f"{d} {s}" for d, s in GRP] if labels else [])
    ax.set_ylim(len(GRP) - 0.5, -0.6); ax.set_xlabel("Short isoform (%)"); title(ax, g, col)


def key(ax, names, loc, anchor):
    for n, c, mk in zip(names, (MAG, BLU), ("D", "o")): ax.scatter([], [], color=c, marker=mk, s=16, label=n)
    ax.legend(loc=loc, bbox_to_anchor=anchor, frameon=False, prop=dict(style="italic", size=7), handletextpad=0.1, borderaxespad=0.2, labelspacing=0.3)


def mouse_ratio_panel(ax):
    """Per-mouse log2(full-length / short), centred on the mean of refed mice of the same diet; both genes per group."""
    rng = np.random.default_rng(2); clip = 3.4
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    for g, col, off in (("Adgrl2", MAG, -0.19), ("Adgrl3", BLU, 0.19)):
        d0 = MG[g]
        for i, (dt, st) in enumerate(GRP):
            ref = d0[(d0.diet == dt) & (d0.state == "refed")].ratio
            if g == "Adgrl2": ref = ref.drop(index=["375"], errors="ignore")
            v = d0[(d0.diet == dt) & (d0.state == st)].ratio - ref.mean()
            bad = v.index.isin(["375"]) & (g == "Adgrl2")
            box(ax, [v[~bad]], [i + off], TINT[col][0] if st == "refed" else TINT[col][2], 0.32)
            y = i + off + rng.uniform(-0.08, 0.08, len(v))
            ax.scatter(np.minimum(v[~bad], clip), y[~bad], s=6, color="white" if st == "fasted" else col, edgecolor="#333333", lw=0.3, zorder=3)
            for x_, y_ in zip(v[bad], y[bad]):
                ax.annotate(f"{x_:.1f}", xy=(clip, i + off), xytext=(clip - 1.25, i + off), fontsize=6, va="center", color="#555555",
                            arrowprops=dict(arrowstyle="->", lw=0.5, color="#555555"))
    ax.set_xlim(-2.3, clip); ax.set_yticks(range(len(GRP)), []); ax.set_ylim(len(GRP) - 0.5, -0.6)
    ax.set_xlabel("log$_2$(full-length / short)\nrelative to refed mean")
    fold_axis(ax).set_xticks([0.25, 0.5, 1, 2, 4, 8], ["0.25", "0.5", "1", "2", "4", "8"])


def fold_axis(ax):
    top = ax.secondary_xaxis("top", functions=(lambda x: 2 ** x, np.log2))
    top.set_xlabel("Fold change in full-length : short", fontsize=7, labelpad=3); top.tick_params(labelsize=7)
    return top


def shift_panel(ax, rows, genes, contrast, dataset, xlabel, ylabels=None, ypos=None):
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    for gk, (g, col, mk, off) in enumerate(genes):
        for i, lab in enumerate(rows):
            r = SH[(SH.dataset == dataset) & (SH.gene == g) & (SH.group == lab) & (SH.contrast == contrast)].iloc[0]
            y = (ypos[i] if ypos else i) + off
            ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.0, solid_capstyle="butt")
            ax.scatter(r.est, y, color=col, marker=mk, s=26 if lab.startswith("All") else 16, zorder=3, edgecolor="white", lw=0.4)
    ax.set_xlabel(xlabel)
    if ylabels is not None: ax.set_yticks(ypos or range(len(rows)), ylabels)


fig = plt.figure(figsize=(7.2, 7.0))
gs = fig.add_gridspec(2, 3, height_ratios=[3.9, 1.25], hspace=0.5, wspace=0.2, left=0.17, right=0.99, top=0.93, bottom=0.07)
ax = {}
ax["a"] = fig.add_subplot(gs[0, 0]); gtex_panel(ax["a"], "ADGRL2", MAG, True)
ax["b"] = fig.add_subplot(gs[0, 1]); gtex_panel(ax["b"], "ADGRL3", BLU, False)
for k in "ab": ax[k].set_xlim(15, 95)
ax["c"] = fig.add_subplot(gs[0, 2])
shift_panel(ax["c"], [r[1] for r in REG] + ["All regions"], [("ADGRL2", MAG, "D", -0.13), ("ADGRL3", BLU, "o", 0.13)],
            "60–79 vs 20–49 y", "GTEx v8", "Δ log$_2$(full-length / short)\n60–79 vs 20–49 y")
ax["c"].set_yticks(range(len(REG) + 1), []); ax["c"].set_ylim(len(REG) + 0.55, -0.6)
ax["c"].axhline(len(REG) - 0.5, color="#bbbbbb", lw=0.5); fold_axis(ax["c"]).set_xticks([0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2])
ax["a"].get_yticklabels()[-1].set_fontweight("bold")

ax["d"] = fig.add_subplot(gs[1, 0]); mouse_panel(ax["d"], "Adgrl2", MAG, True)
ax["e"] = fig.add_subplot(gs[1, 1]); mouse_panel(ax["e"], "Adgrl3", BLU, False)
ax["f"] = fig.add_subplot(gs[1, 2])
mouse_ratio_panel(ax["f"])
for k in "ad": ax[k].text(-0.78, 1.0, k, transform=ax[k].transAxes, fontsize=11, fontweight="bold", va="bottom")
for k in "bcef": ax[k].text(-0.06 if k in "be" else -0.04, 1.0, k, transform=ax[k].transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
from matplotlib.legend_handler import HandlerTuple
h = [(Patch(facecolor=TINT[MAG][j], edgecolor="#555555", lw=0.5), Patch(facecolor=TINT[BLU][j], edgecolor="#555555", lw=0.5)) for j in range(3)]
fig.legend(h, [f"{a} y" for a in AGES], handler_map={tuple: HandlerTuple(ndivide=None, pad=0.1)}, ncol=3, loc="lower left",
           bbox_to_anchor=(0.17, 0.955), frameon=False, handlelength=2.2, handletextpad=0.4, columnspacing=1.4, fontsize=7.5)
mk = [plt.Line2D([], [], ls="", marker=m_, color=c, ms=4.5, mec="white", mew=0.4) for m_, c in (("D", MAG), ("o", BLU))]
fig.legend(mk, ["ADGRL2 / Adgrl2", "ADGRL3 / Adgrl3"], ncol=2, loc="lower left", bbox_to_anchor=(0.17, 0.985), frameon=False,
           prop=dict(style="italic", size=7.5), handletextpad=0.2, columnspacing=1.2)
for ext in ("png", "pdf"):
    fig.savefig(f"{FIG}/fig_short_isoform_percent_ratio.{ext}", dpi=300, bbox_inches="tight")
print("saved")

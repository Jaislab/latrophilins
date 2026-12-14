"""Chow-fed fasting: Adgrl2-209 / Adgrl3-219 percentage and full-length : short ratio in mouse brain.

  a, b  GSE236077 (Todorov et al. 2024 Sci Data): % short isoform per region, chow vs fasted, 16-h and 24-h studies
  c, d  Shift in log2(full-length / short), fasted vs chow (OLS, 95% CI) per region and duration; pooled 'All regions'
        adjusts for region with animal-clustered SEs. Comparison rows: GSE289833 (18-h fast, diet not stated) and
        GSE358479 LFD (purified low-fat diet, fasted vs refed; from results/tables/short_isoform_ratio_shift.tsv).
Salmon NumReads (scripts/25a_cr_salmon_quant.sh; first 8M read pairs). Full-length models as scripts/30.
Ratio = log2((full-length + 0.5) / (short + 0.5)).
Usage: python scripts/31_fig_chow_fasting_short_isoform.py <cr data dir> <Ensembl mouse GTF>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

D, mgtf = sys.argv[1:3]
T, F = "results/tables", "results/figures"
MAG, BLU = "#c2185b", "#1f5fa8"
TINT = {MAG: ["#f4c6d9", "#e27aa6", MAG], BLU: ["#c6d8ef", "#6f9fd6", BLU]}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})

# ---------------- transcript models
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

# ---------------- samples
S = pd.read_csv(f"{D}/samples_all.tsv", sep="\t")
S = S[S.gse.isin(["GSE236077", "GSE289833"])].copy()
S = S[[os.path.exists(f"{D}/quant/{r}/quant.sf") for r in S.Run]].set_index("Run")
S["tissue"] = S.tissue.str.lower()
S["fasted"] = S.treatment.str.startswith("fasted").astype(float)
S["dur"] = np.where(S.gse == "GSE236077", S["experiment group"].astype(str), "18 h")
S["animal"] = S.gse + "_" + S.dur + "_" + S["mouse id_number"].astype(str)
print(S.groupby(["gse", "dur", "tissue", "fasted"]).size().to_string())
V = []
for r in S.index:
    q = pd.read_csv(f"{D}/quant/{r}/quant.sf", sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads
    q.index = q.index.str.split(".").str[0]
    for g, h in M.items():
        tot, s, fl = q.reindex(h["all"]).sum(), q[h["short"]], q.reindex(h["full"]).sum()
        V.append(dict(Run=r, gene=g, tot=tot, pct=100 * s / tot, ratio=np.log2((fl + 0.5) / (s + 0.5))))
V = pd.DataFrame(V).merge(S[["gse", "tissue", "dur", "fasted", "animal"]], left_on="Run", right_index=True)

# ---------------- shifts
def fit(d, cov, cluster=False):
    X = pd.concat([pd.Series(1.0, index=d.index, name="int"), d.fasted] +
                  ([pd.get_dummies(d[cov].astype(str), drop_first=True).astype(float)] if cov else []), axis=1)
    m = sm.OLS(d.ratio.values, X.values)
    r = m.fit(cov_type="cluster", cov_kwds=dict(groups=pd.factorize(d.animal)[0])) if cluster else m.fit()
    lo, hi = r.conf_int()[1]
    return dict(est=r.params[1], lo=lo, hi=hi, p=r.pvalues[1], n=len(d))


REG = ["hypothalamus", "hippocampus", "prefrontal cortex", "superior colliculus", "inferior colliculus", "zona incerta"]
SH, SUM = [], []
for g in M:
    v0 = V[V.gene == g]
    for dur in ("16 h", "24 h"):
        vg = v0[(v0.gse == "GSE236077") & (v0.dur == dur)]
        for t in REG:
            d = vg[vg.tissue == t]
            if d.fasted.nunique() == 2 and len(d) >= 5: SH.append(dict(gene=g, dataset="GSE236077", dur=dur, group=t, **fit(d, [])))
        if len(vg): SH.append(dict(gene=g, dataset="GSE236077", dur=dur, group="All regions", **fit(vg, ["tissue"], True)))
    vg = v0[v0.gse == "GSE236077"]
    for t in ["hypothalamus", "hippocampus"] + ["All regions"]:
        d = vg if t == "All regions" else vg[vg.tissue == t]
        SH.append(dict(gene=g, dataset="GSE236077", dur="16+24 h", group=t,
                       **fit(d, ["dur", "tissue"] if t == "All regions" else ["dur"], t == "All regions")))
    for t in ["hypothalamus", "hippocampus"]:
        d = v0[(v0.gse == "GSE289833") & (v0.tissue == t)]
        SH.append(dict(gene=g, dataset="GSE289833", dur="18 h", group=t, **fit(d, [])))
    for (gse, dur, t, fa), d in v0.groupby(["gse", "dur", "tissue", "fasted"]):
        SUM.append(dict(gene=g, dataset=gse, dur=dur, tissue=t, state="fasted" if fa else "fed", n=len(d), pct_short_median=d.pct.median(),
                        pct_short_mean=d.pct.mean(), log2_full_short_median=d.ratio.median(), gene_reads_median=d.tot.median()))
SH = pd.DataFrame(SH)
ref = pd.read_csv(f"{T}/short_isoform_ratio_shift.tsv", sep="\t")
ref = ref[(ref.dataset == "GSE358479") & (ref.group == "LFD")].assign(dur="overnight", group="hypothalamus (LFD)")
SH = pd.concat([SH, ref[["gene", "dataset", "dur", "group", "est", "lo", "hi", "p", "n"]]], ignore_index=True)
SH.to_csv(f"{T}/chow_fasting_ratio_shift.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(SUM).to_csv(f"{T}/chow_fasting_percent_summary.tsv", sep="\t", index=False, float_format="%.4g")
print(SH.round(3).to_string())
print(pd.DataFrame(SUM).round(2).to_string())

# ---------------- figure
def box(ax, data, pos, col, w):
    ax.boxplot(data, positions=pos, widths=w, showfliers=False, patch_artist=True, whis=(2.5, 97.5), orientation="horizontal",
               boxprops=dict(facecolor=col, edgecolor="#555555", lw=0.5), medianprops=dict(color="black", lw=0.8),
               whiskerprops=dict(color="#777777", lw=0.5), capprops=dict(color="#777777", lw=0.5))


LAB = {"hypothalamus": "Hypothalamus", "hippocampus": "Hippocampus", "prefrontal cortex": "Prefrontal cortex",
       "superior colliculus": "Sup. colliculus", "inferior colliculus": "Inf. colliculus", "zona incerta": "Zona incerta"}
GRP = [("16 h", 0.0), ("16 h", 1.0), ("24 h", 0.0), ("24 h", 1.0)]
OFF = [-0.33, -0.11, 0.11, 0.33]


def pct_panel(ax, g, col, labels):
    rng = np.random.default_rng(1); v0 = V[(V.gene == g) & (V.gse == "GSE236077")]
    for i, t in enumerate(REG):
        for (dur, fa), o in zip(GRP, OFF):
            v = v0[(v0.tissue == t) & (v0.dur == dur) & (v0.fasted == fa)].pct
            if not len(v): continue
            c = TINT[col][0 if dur == "16 h" else 1] if not fa else TINT[col][1 if dur == "16 h" else 2]
            box(ax, [v], [i + o], c, 0.18)
            ax.scatter(v, i + o + rng.uniform(-0.05, 0.05, len(v)), s=4, color="white" if fa else col, edgecolor="#333333", lw=0.3, zorder=3)
    ax.set_yticks(range(len(REG)), [LAB[t] for t in REG] if labels else [])
    ax.set_ylim(len(REG) - 0.5, -0.6); ax.set_xlabel("Short isoform (%)")
    ax.set_title(g, fontsize=8, style="italic", color=col, loc="left", pad=2)


ROWS = [("GSE236077", t) for t in REG] + [("GSE236077", "All regions"), None,
        ("GSE289833", "hypothalamus"), ("GSE289833", "hippocampus"), ("GSE358479", "hypothalamus (LFD)")]
RLAB = [LAB[t] for t in REG] + ["All regions", "", "Hypothalamus, 18 h", "Hippocampus, 18 h", "Hypothalamus, LFD"]


def shift_panel(ax, g, col, labels):
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    for i, rw in enumerate(ROWS):
        if rw is None: continue
        ds, grp = rw
        for dur, off, c, mk in (("16 h", -0.15, TINT[col][1], "o"), ("24 h", 0.15, col, "o"), ("18 h", 0, "#555555", "s"),
                                ("overnight", 0, "#555555", "^")):
            r = SH[(SH.gene == g) & (SH.dataset == ds) & (SH.group == grp) & (SH.dur == dur)]
            if not len(r): continue
            r = r.iloc[0]
            ax.plot([r.lo, r.hi], [i + off] * 2, color=c, lw=1.0, solid_capstyle="butt")
            ax.scatter(r.est, i + off, color=c, marker=mk, s=24 if grp == "All regions" else 14, zorder=3, edgecolor="white", lw=0.4)
            if r.p < 0.05: ax.text(r.hi + 0.05, i + off, "*", va="center", fontsize=8)
    ax.axhline(len(REG) + 1, color="#bbbbbb", lw=0.5)
    ax.set_yticks(range(len(ROWS)), RLAB if labels else []); ax.set_ylim(len(ROWS) - 0.5, -0.6)
    if labels: ax.get_yticklabels()[len(REG)].set_fontweight("bold")
    ax.set_xlabel("Δ log$_2$(full-length / short), fasted vs fed")
    top = ax.secondary_xaxis("top", functions=(lambda x: 2 ** x, np.log2))
    top.set_xlabel("Fold change in full-length : short", fontsize=7, labelpad=3); top.tick_params(labelsize=7)
    top.set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    ax.set_title(g, fontsize=8, style="italic", color=col, loc="left", pad=16)


fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.42, wspace=0.08, left=0.17, right=0.98, top=0.92, bottom=0.08)
ax = {k: fig.add_subplot(gs[i, j]) for k, i, j in (("a", 0, 0), ("b", 0, 1), ("c", 1, 0), ("d", 1, 1))}
pct_panel(ax["a"], "Adgrl2", MAG, True); pct_panel(ax["b"], "Adgrl3", BLU, False)
shift_panel(ax["c"], "Adgrl2", MAG, True); shift_panel(ax["d"], "Adgrl3", BLU, False)
xl = [min(ax[k].get_xlim()[0] for k in "cd"), max(ax[k].get_xlim()[1] for k in "cd")]
for k in "cd": ax[k].set_xlim(*xl)
for k in "ac": ax[k].text(-0.36, 1.0, k, transform=ax[k].transAxes, fontsize=11, fontweight="bold", va="bottom")
for k in "bd": ax[k].text(-0.03, 1.0, k, transform=ax[k].transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")
h = [Patch(facecolor="#dddddd", edgecolor="#555555", lw=0.5), Patch(facecolor="#9a9a9a", edgecolor="#555555", lw=0.5),
     Patch(facecolor="#bbbbbb", edgecolor="#555555", lw=0.5), Patch(facecolor="#555555", edgecolor="#555555", lw=0.5)]
fig.legend(h, ["Chow, 16-h study", "Fasted 16 h", "Chow, 24-h study", "Fasted 24 h"], ncol=4, loc="lower left",
           bbox_to_anchor=(0.17, 0.95), frameon=False, fontsize=7, handlelength=1.4, columnspacing=1.2)
from matplotlib.lines import Line2D
h2 = [Line2D([], [], marker="o", color="#9a9a9a", lw=1, ms=4), Line2D([], [], marker="o", color="#333333", lw=1, ms=4),
      Line2D([], [], marker="s", color="#555555", lw=1, ms=4), Line2D([], [], marker="^", color="#555555", lw=1, ms=4)]
ax["d"].legend(h2, ["16 h (GSE236077)", "24 h (GSE236077)", "18 h (GSE289833)", "LFD (GSE358479)"], loc="lower right",
               frameon=False, fontsize=6.5, handlelength=1.6, borderaxespad=0.2)
for e in ("png", "pdf"): fig.savefig(f"{F}/fig_chow_fasting_short_isoform.{e}", dpi=300)

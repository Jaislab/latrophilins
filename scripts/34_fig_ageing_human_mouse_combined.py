"""Human and mouse hypothalamus ageing on one axis: shift toward the ADGRL2 short isoform with age.

Reads the table written by 33_fig_mouse_ageing_hypothalamus.py (pooled-read fold changes, bootstrap CIs).
x = log2 fold change in short : full-length vs the youngest group (positive = more short isoform).
usage: python scripts/34_fig_ageing_human_mouse_combined.py
"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
MAG, BLU = "#c2185b", "#1f5fa8"
R = pd.read_csv("results/tables/ageing_hypothalamus_adgrl2_human_mouse.tsv", sep="\t").dropna(subset=["pooled_log2fc"])
R["fc"], R["lo"], R["hi"] = -R.pooled_log2fc, -R.pooled_hi, -R.pooled_lo  # short : full-length

rows, y = [], 0
for sp, c, mk, ttl in (("human", MAG, "D", r"Human $\it{ADGRL2}$-212"), ("mouse", BLU, "o", r"Mouse $\it{Adgrl2}$-209")):
    rows.append(("head", y, ttl, c)); y += 1
    for _, r in R[R.species == sp].iterrows():
        rows.append(("row", y, r, (c, mk))); y += 1
    y += 0.4

fig, ax = plt.subplots(figsize=(4.4, 3.3)); fig.subplots_adjust(left=0.30, right=0.78, top=0.84, bottom=0.25)
ax.axvline(0, color="black", lw=0.6, zorder=0)
for kind, yy, r, st in rows:
    if kind == "head":
        ax.text(-0.04, yy, r, transform=ax.get_yaxis_transform(), ha="right", va="center", fontweight="bold", color=st); continue
    c, mk = st
    ax.plot([r.lo, r.hi], [yy, yy], color=c, lw=1.4, solid_capstyle="butt", zorder=2)
    ax.scatter(r.fc, yy, color=c, marker=mk, s=34, edgecolor="white", linewidth=0.5, zorder=3)
    ax.text(1.02, yy, f"×{2 ** r.fc:.1f}   P = {max(r.pooled_p_boot, 1 / 2000):.2g}", transform=ax.get_yaxis_transform(),
            ha="left", va="center", fontsize=7, color="0.25")
lab = {r[1]: r[2].contrast.replace(" vs ", " vs\u2009").replace("per month (trend)", "") for r in rows if r[0] == "row"}
ax.set_yticks(list(lab)); ax.set_yticklabels([lab[k].split(" vs")[0] for k in lab])
ax.set_ylim(y - 0.4 - 0.4, -0.6); ax.set_xlim(-0.5, 4.5)
ax.spines[["top", "right"]].set_visible(False)
ax.set_xlabel("Shift toward short isoform with age\nlog$_2$ fold change in short : full-length vs youngest\n(20–49 y or 3 mo; 95% CI)")
top = ax.secondary_xaxis("top", functions=(lambda v: v, lambda v: v)); top.set_xticks([0, 1, 2, 3, 4])
top.set_xticklabels(["1", "2", "4", "8", "16"]); top.set_xlabel("Fold change", labelpad=3)
for e in ("png", "pdf"): fig.savefig(f"results/figures/fig_ageing_hypothalamus_combined.{e}", dpi=300)

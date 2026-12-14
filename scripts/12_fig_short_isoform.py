"""Figure: ADGRL2-212 / ADGRL3-201 age effect vs genome-wide 3'-fragment null, per brain region."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = pd.read_csv("results/tables/fragment_null_brain_age.tsv", sep="\t")
regs = sorted(R.tissue.unique()); fig, ax = plt.subplots(figsize=(8, 5.5))
for i, t in enumerate(regs):
    d = R[R.tissue == t]
    ax.boxplot(d.t_age, positions=[i], orientation="horizontal", widths=0.6, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor="#dddddd", color="grey"), medianprops=dict(color="grey"), whiskerprops=dict(color="grey"), capprops=dict(color="grey"))
    for tx, c, mk, lab in [("ENST00000402328", "#c0392b", "D", "ADGRL2-212"), ("ENST00000502815", "#2471a3", "o", "ADGRL3-201")]:
        v = d[d.transcript == tx]
        if len(v): ax.scatter(v.t_age, i, color=c, marker=mk, s=40, zorder=3, label=lab if i == 0 or (i == 2 and tx == "ENST00000402328") else None)
ax.axvline(0, color="k", lw=0.5); ax.set_yticks(range(len(regs)), [r.replace("Brain - ", "") for r in regs], fontsize=8)
ax.set_xlabel("age effect on fragment fraction (t, adj. RIN, ischemic time, sex, Hardy)")
ax.set_title("GTEx brain: short ADGRL isoforms vs ~450 matched 3'-fragment transcripts per region", fontsize=9)
h, l = ax.get_legend_handles_labels(); u = dict(zip(l, h)); ax.legend(u.values(), u.keys(), fontsize=8, loc="lower right")
plt.tight_layout(); plt.savefig("results/figures/fig4_short_isoform_vs_null.png", dpi=150)

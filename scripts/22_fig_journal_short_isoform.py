"""Journal versions of the short-isoform figures (no titles, concise labels, matched styling, PNG + PDF).
  a  GTEx v8 brain: age effect on the isoform fraction of ADGRL2-212 / ADGRL3-201 vs matched 3'-fragment null (script 09)
  b  Mouse hypothalamus (GSE358479): diet / feeding-state effect on Adgrl2-209 / Adgrl3-219 vs matched null (script 21)
Writes fig4_journal, fig6_journal (single panels) and fig_short_isoform_age_diet (a + b), each as .png and .pdf.
Usage: python scripts/22_fig_journal_short_isoform.py
"""
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

T, FIG = "results/tables", "results/figures"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
BOX = dict(widths=0.62, showfliers=False, patch_artist=True, whis=(2.5, 97.5), orientation="horizontal",
           boxprops=dict(facecolor="#e3e3e3", edgecolor="#8c8c8c", lw=0.6), medianprops=dict(color="#5a5a5a", lw=0.9),
           whiskerprops=dict(color="#8c8c8c", lw=0.6), capprops=dict(color="#8c8c8c", lw=0.6))
RED, BLUE = "#c2185b", "#1f5fa8"  # magenta (ADGRL2), blue (ADGRL3)

# ---- a: GTEx
R = pd.read_csv(f"{T}/fragment_null_brain_age.tsv", sep="\t")
REG = [("Frontal Cortex (BA9)", "Frontal cortex (BA9)"), ("Cortex", "Cortex"), ("Anterior cingulate cortex (BA24)", "Anterior cingulate (BA24)"),
       ("Hippocampus", "Hippocampus"), ("Amygdala", "Amygdala"), ("Hypothalamus", "Hypothalamus"),
       ("Caudate (basal ganglia)", "Caudate"), ("Putamen (basal ganglia)", "Putamen"), ("Nucleus accumbens (basal ganglia)", "Nucleus accumbens"),
       ("Substantia nigra", "Substantia nigra"), ("Cerebellum", "Cerebellum"), ("Cerebellar Hemisphere", "Cerebellar hemisphere"),
       ("Spinal cord (cervical c-1)", "Spinal cord (C1)")]
H2, H3 = "ENST00000402328", "ENST00000502815"


def panel_a(ax):
    for i, (key, lab) in enumerate(REG):
        d = R[R.tissue == f"Brain - {key}"]
        ax.boxplot(d[~d.transcript.isin([H2, H3])].t_age, positions=[i], **BOX)
        for tx, c, mk in ((H2, RED, "D"), (H3, BLUE, "o")):
            v = d[d.transcript == tx]
            if len(v): ax.scatter(v.t_age, i, color=c, marker=mk, s=22, zorder=3, edgecolor="white", linewidth=0.4)
    ax.set_yticks(range(len(REG)), [r[1] for r in REG]); ax.set_ylim(len(REG) - 0.4, -0.6)
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    ax.set_xlabel("Age effect on isoform fraction ($t$)")
    ax.scatter([], [], color=RED, marker="D", s=22, label="ADGRL2-212"); ax.scatter([], [], color=BLUE, marker="o", s=22, label="ADGRL3-201")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, prop=dict(style="italic", size=7.5), handletextpad=0.2, columnspacing=1.0, borderaxespad=0.1)


# ---- b: mouse diet / feeding state
M = pd.read_csv(f"{T}/hfd_hypothalamus_short_isoform_vs_fragment_null_all_t.tsv", sep="\t")
M2, M3 = "ENSMUST00000198139", "ENSMUST00000124117"
CON = [("HFD vs LFD (all", "HFD vs LFD"), ("HFD vs LFD, female", "HFD vs LFD (F)"), ("HFD vs LFD, male", "HFD vs LFD (M)"),
       ("fasted vs refed (all", "Fasted vs refed"), ("fasted vs refed, LFD", "Fasted vs refed (LFD)"), ("fasted vs refed, HFD", "Fasted vs refed (HFD)")]


def panel_b(ax):
    for i, (key, lab) in enumerate(CON):
        d = M[M.contrast.str.startswith(key)]
        ax.boxplot(d[~d.transcript.isin([M2, M3])].t, positions=[i], **BOX)
        for tx, c, mk in ((M2, RED, "D"), (M3, BLUE, "o")):
            v = d[d.transcript == tx]
            if len(v): ax.scatter(v.t, i, color=c, marker=mk, s=22, zorder=3, edgecolor="white", linewidth=0.4)
    ax.set_yticks(range(len(CON)), [c[1] for c in CON]); ax.set_ylim(len(CON) - 0.4, -0.6)
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    ax.set_xlabel("Effect on isoform fraction ($t$)")
    ax.scatter([], [], color=RED, marker="D", s=22, label="Adgrl2-209"); ax.scatter([], [], color=BLUE, marker="o", s=22, label="Adgrl3-219")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, prop=dict(style="italic", size=7.5), handletextpad=0.2, columnspacing=1.0, borderaxespad=0.1)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(f"{FIG}/{name}.{ext}", dpi=300, bbox_inches="tight")


fig, ax = plt.subplots(figsize=(3.6, 3.6)); panel_a(ax); fig.tight_layout(); save(fig, "fig4_journal")
fig, ax = plt.subplots(figsize=(3.6, 2.2)); panel_b(ax); fig.tight_layout(); save(fig, "fig6_journal")

fig = plt.figure(figsize=(7.2, 3.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], height_ratios=[1, 0.62], wspace=0.75, hspace=0.1)
a = fig.add_subplot(gs[:, 0]); b = fig.add_subplot(gs[0, 1])
panel_a(a); panel_b(b)
for axx, l in ((a, "a"), (b, "b")):
    axx.text(-0.62 if axx is a else -0.68, 1.0, l, transform=axx.transAxes, fontsize=11, fontweight="bold", va="bottom")
save(fig, "fig_short_isoform_age_diet")
print("saved")

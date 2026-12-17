"""Mouse hypothalamus ageing (GSE212336) in the style of Figure 4: age effect on the isoform fraction of
Adgrl2-209 / Adgrl3-219 vs the matched 3'-fragment null; human GTEx panel (Figure 4) unchanged alongside.

Reads: all reads per sample streamed from SRA into salmon 1.10 against every transcript (Ensembl 114 GRCm39) of the
848 genes that carry a null fragment, plus Adgrl1-3. Null and filters as scripts/21 and 25 (cds_start_NF / mRNA_start_NF
protein-coding transcripts with 5' end in the 3' half of genes > 50 kb that also have a complete model; gene mean >= 100
reads, transcript mean >= 10, mean fraction >= 0.02). t = OLS on the isoform fraction, adjusted for sex.
Usage: python scripts/35_fig_mouse_ageing_fragment_null.py <Ensembl mouse GTF> <cr data dir>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

gtf, D = sys.argv[1:3]
T_, FIG = "results/tables", "results/figures"
M2, M3 = "ENSMUST00000198139", "ENSMUST00000124117"
TARGET = {M2: "Adgrl2-209", M3: "Adgrl3-219"}

# ---- annotation and null set (as script 25)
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
T = pd.DataFrame(tx); G = pd.DataFrame(genes, index=["g0", "g1"]).T
T = T.join(G, on="gene", how="inner"); T["glen"] = T["g1"] - T["g0"]
T["rel5"] = np.where(T["strand"] == "+", (T["start"] - T["g0"]) / T["glen"], (T["g1"] - T["end"]) / T["glen"])
full = T[(T.biotype == "protein_coding") & ~T.any_NF].gene.unique()
frag = T[(T.biotype == "protein_coding") & T.start_NF & (T.rel5 > 0.5) & (T.glen > 50000) & T.gene.isin(full)]
tx2g = T.set_index("transcript").gene
cand_all = sorted(set(frag.transcript) | set(TARGET))

# ---- samples and quantification
S = pd.read_csv(f"{D}/samples_gse212336_hyp.tsv", sep="\t")
S = S[[os.path.getsize(f"{D}/quant_null/{r}/spots.txt") > 0 if os.path.exists(f"{D}/quant_null/{r}/spots.txt") else False for r in S.Run]].set_index("Run")
X = pd.DataFrame({r: pd.read_csv(f"{D}/quant_null/{r}/quant.sf", sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads for r in S.index})
X.index = X.index.str.split(".").str[0]; X = X[X.index.isin(tx2g.index)]
S["grp"] = S.age.map({3: "3 mo", 12: "12–15 mo", 15: "12–15 mo", 18: "18–21 mo", 21: "18–21 mo", 26: "26–28 mo", 28: "26–28 mo"})
print("samples:", len(S), S.grp.value_counts().to_dict())

gt = X.groupby(tx2g.reindex(X.index).values).sum()
cand = [c for c in cand_all if c in X.index]
g = gt.loc[tx2g[cand]].values
F = X.loc[cand] / np.where(g > 0, g, np.nan)
keep = ((g.mean(axis=1) >= 100) & (X.loc[cand].mean(axis=1).values >= 10) & (F.mean(axis=1).values >= 0.02)) | F.index.isin(list(TARGET))
F = F[keep].T.fillna(0)


def tstat(Y, Xd, coef=1):
    Xd = np.asarray(Xd, float); XtX = np.linalg.pinv(Xd.T @ Xd); B = XtX @ Xd.T @ Y
    R = Y - Xd @ B; df = Xd.shape[0] - np.linalg.matrix_rank(Xd)
    return B[coef] / np.sqrt((R ** 2).sum(0) / df * XtX[coef, coef])


sex = (S.Sex == "Male").astype(float).values
CON = [("Age (months)", S.index, S.age.astype(float).values)]
for gname in ["12–15 mo", "18–21 mo", "26–28 mo"]:
    m = S.grp.isin(["3 mo", gname]).values
    CON.append((f"{gname} vs 3 mo", S.index[m], (S.grp[m] == gname).astype(float).values))
rows = []
for lab, runs, eff in CON:
    s = sex[S.index.get_indexer(runs)]
    Xd = np.column_stack([np.ones(len(runs)), eff] + ([s] if s.std() > 0 else []))
    t = tstat(F.loc[runs].values, Xd)
    for tr, tv in zip(F.columns, t):
        rows.append(dict(contrast=lab, transcript=tr, t=tv, n=len(runs)))
Rm = pd.DataFrame(rows).dropna()
Rm.to_csv(f"{T_}/gse212336_hypothalamus_age_fragment_null_all_t.tsv", sep="\t", index=False, float_format="%.4g")
summ = []
for lab, d in Rm.groupby("contrast", sort=False):
    nul = d[~d.transcript.isin(TARGET)].t
    for tr, nm in TARGET.items():
        v = d[d.transcript == tr].t
        if len(v): summ.append(dict(contrast=lab, isoform=nm, t=v.iloc[0], n_null=len(nul), null_median=nul.median(),
                                    pct_null_ge=100 * (nul >= v.iloc[0]).mean(), n=d.n.iloc[0]))
summ = pd.DataFrame(summ); print(summ.to_string()); summ.to_csv(f"{T_}/gse212336_hypothalamus_age_fragment_null_summary.tsv", sep="\t", index=False, float_format="%.4g")

# ---- figure: same styling as Figure 4 (script 22)
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
BOX = dict(widths=0.62, showfliers=False, patch_artist=True, whis=(2.5, 97.5), orientation="horizontal",
           boxprops=dict(facecolor="#e3e3e3", edgecolor="#8c8c8c", lw=0.6), medianprops=dict(color="#5a5a5a", lw=0.9),
           whiskerprops=dict(color="#8c8c8c", lw=0.6), capprops=dict(color="#8c8c8c", lw=0.6))
RED, BLUE = "#c2185b", "#1f5fa8"

R = pd.read_csv(f"{T_}/fragment_null_brain_age.tsv", sep="\t")
REG = [("Frontal Cortex (BA9)", "Frontal cortex (BA9)"), ("Cortex", "Cortex"), ("Anterior cingulate cortex (BA24)", "Anterior cingulate (BA24)"),
       ("Hippocampus", "Hippocampus"), ("Amygdala", "Amygdala"), ("Hypothalamus", "Hypothalamus"),
       ("Caudate (basal ganglia)", "Caudate"), ("Putamen (basal ganglia)", "Putamen"), ("Nucleus accumbens (basal ganglia)", "Nucleus accumbens"),
       ("Substantia nigra", "Substantia nigra"), ("Cerebellum", "Cerebellum"), ("Cerebellar Hemisphere", "Cerebellar hemisphere"),
       ("Spinal cord (cervical c-1)", "Spinal cord (C1)")]
H2, H3 = "ENST00000402328", "ENST00000502815"


def legend(ax, l2, l3):
    ax.scatter([], [], color=RED, marker="D", s=22, label=l2); ax.scatter([], [], color=BLUE, marker="o", s=22, label=l3)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False, prop=dict(style="italic", size=7.5),
              handletextpad=0.2, columnspacing=1.0, borderaxespad=0.1)


def panel_human(ax):  # identical to script 22 panel a
    for i, (key, lab) in enumerate(REG):
        d = R[R.tissue == f"Brain - {key}"]
        ax.boxplot(d[~d.transcript.isin([H2, H3])].t_age, positions=[i], **BOX)
        for tx_, c, mk in ((H2, RED, "D"), (H3, BLUE, "o")):
            v = d[d.transcript == tx_]
            if len(v): ax.scatter(v.t_age, i, color=c, marker=mk, s=22, zorder=3, edgecolor="white", linewidth=0.4)
    ax.set_yticks(range(len(REG)), [r[1] for r in REG]); ax.set_ylim(len(REG) - 0.4, -0.6)
    ax.axvline(0, color="black", lw=0.5, zorder=0); ax.set_xlabel("Age effect on isoform fraction ($t$)")
    legend(ax, "ADGRL2-212", "ADGRL3-201")


MLAB = {"Age (months)": "Hypothalamus (age)", "12–15 mo vs 3 mo": "12–15 vs 3 mo", "18–21 mo vs 3 mo": "18–21 vs 3 mo", "26–28 mo vs 3 mo": "26–28 vs 3 mo"}


def panel_mouse(ax):
    for i, (key, lab) in enumerate(MLAB.items()):
        d = Rm[Rm.contrast == key]
        ax.boxplot(d[~d.transcript.isin([M2, M3])].t, positions=[i], **BOX)
        for tx_, c, mk in ((M2, RED, "D"), (M3, BLUE, "o")):
            v = d[d.transcript == tx_]
            if len(v): ax.scatter(v.t, i, color=c, marker=mk, s=22, zorder=3, edgecolor="white", linewidth=0.4)
    ax.set_yticks(range(len(MLAB)), list(MLAB.values())); ax.set_ylim(len(MLAB) - 0.4, -0.6)
    ax.axvline(0, color="black", lw=0.5, zorder=0); ax.set_xlabel("Age effect on isoform fraction ($t$)")
    legend(ax, "Adgrl2-209", "Adgrl3-219")


def save(fig, name):
    for e in ("png", "pdf"): fig.savefig(f"{FIG}/{name}.{e}", dpi=300, bbox_inches="tight")


fig, ax = plt.subplots(figsize=(3.6, 1.9)); panel_mouse(ax); fig.tight_layout(); save(fig, "fig4_mouse_hypothalamus_journal")
fig = plt.figure(figsize=(7.2, 3.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 0.42], wspace=0.75, hspace=0.1)
a = fig.add_subplot(gs[:, 0]); b = fig.add_subplot(gs[0, 1])
panel_human(a); panel_mouse(b)
for axx, l, x in ((a, "a", -0.62), (b, "b", -0.62)):
    axx.text(x, 1.0, l, transform=axx.transAxes, fontsize=11, fontweight="bold", va="bottom")
save(fig, "fig4_human_mouse_age")

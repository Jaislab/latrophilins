"""Mouse validation of the human ageing result: ADGRL2 short isoform in the hypothalamus, GTEx v8 vs mouse ageing atlas.

  a, b  Human hypothalamus (GTEx v8): % ADGRL2-212 and per-person log2(full-length / short), centred on the 20-49 y mean
  c, d  Mouse hypothalamus (GSE212336; Hahn et al. 2023 Nature): % Adgrl2-209 and per-mouse log2(full-length / short),
        centred on the 3-month mean; 3, 12-15, 18-21 and 26-28 months (male and female C57BL/6JN; 26-28 mo males only)
Mouse libraries: Smart-seq2 (full-length), 150-bp paired-end. All reads per sample (fasterq-dump) quantified with salmon 1.10
against an index of the Adgrl1-3 transcripts only (Ensembl 114 GRCm39; selective alignment). Because % short and the ratio are
within-gene, this gives the same Adgrl2 counts as the whole-transcriptome index (checked on SRR21355608: 263 Adgrl2 reads and
0 Adgrl2-209 reads with either index) at a fraction of the run time. % short and full-length models as scripts/30.
Ratio = log2((full-length + 0.5) / (short + 0.5)). P values: OLS of ratio on age group vs youngest, adjusted for sex
(human also RIN, ischaemic time, Hardy scale); trend P = age in months (mouse) as a continuous term.
Usage: python scripts/33_fig_mouse_ageing_hypothalamus.py <gtex dir> <cr data dir> <Ensembl mouse GTF>
"""
import sys, os, gzip, re
import numpy as np, pandas as pd
import statsmodels.api as sm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

gdir, D, mgtf = sys.argv[1:4]
T, F = "results/tables", "results/figures"
MAG = "#c2185b"
SHADE = ["#f4c6d9", "#e27aa6", "#c2185b", "#7a0f3a"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})

# ---------------- human (GTEx v8 hypothalamus)
SHORT_H = "ENST00000402328"
FULL_H = ["ENST00000319517", "ENST00000359929", "ENST00000370713", "ENST00000370715", "ENST00000370717", "ENST00000370721",
          "ENST00000370723", "ENST00000370725", "ENST00000370727", "ENST00000370728", "ENST00000370730", "ENST00000627151"]
X = pd.read_csv(f"{gdir}/tx_null_brain.tsv", sep="\t", index_col=0)
gene = X.pop("gene_id").str[:15].values; X.index = X.index.str[:15]
sa = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False, usecols=["SAMPID", "SMTSD", "SMRIN", "SMTSISCH"])
sp = pd.read_csv(f"{gdir}/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.extract(r"^(GTEX-[^-]+)")[0]
m = sa.merge(sp, on="SUBJID").set_index("SAMPID")
m = m[(m.SMTSD == "Brain - Hypothalamus") & m.index.isin(X.columns)].dropna(subset=["SMRIN", "SMTSISCH"])
sub = X.loc[gene == "ENSG00000117114", m.index]
tot, s, fl = sub.sum(), sub.loc[SHORT_H], sub.loc[[t for t in FULL_H if t in sub.index]].sum()
Hh = m.assign(pct=100 * s / tot, ratio=np.log2((fl + 0.5) / (s + 0.5)), full_n=fl, short_n=s,
              grp=pd.cut(m.AGE.str[:2].astype(int), [0, 49, 59, 99], labels=["20–49 y", "50–59 y", "60–79 y"]).astype(str))
HG = ["20–49 y", "50–59 y", "60–79 y"]

# ---------------- mouse (GSE212336 hypothalamus)
gid, rows = {}, []
with gzip.open(mgtf, "rt") as fh:
    for l in fh:
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[2] not in ("gene", "transcript") or 'gene_name "Adgrl2"' not in f[8]: continue
        if f[2] == "gene": gid = (int(f[3]), int(f[4]), f[6]); continue
        a = f[8]; tags = re.findall(r'tag "([^"]+)"', a)
        rows.append(dict(tx=re.search(r'transcript_id "([^"]+)"', a).group(1), bt=re.search(r'transcript_biotype "([^"]+)"', a).group(1),
                         s=int(f[3]), e=int(f[4]), nf=any(t.endswith("_NF") for t in tags)))
A = pd.DataFrame(rows)
A["rel5"] = ((A.s - gid[0]) if gid[2] == "+" else (gid[1] - A.e)) / (gid[1] - gid[0])
SHORT_M, ALL_M = "ENSMUST00000198139", list(A.tx)
FULL_M = list(A[(A.bt == "protein_coding") & ~A.nf & (A.rel5 < 0.5)].tx)
S = pd.read_csv(f"{D}/samples_gse212336_hyp.tsv", sep="\t")
S = S[[os.path.exists(f"{D}/quant_adgrl/{r}/quant.sf") for r in S.Run]].set_index("Run")
V = []
for r in S.index:
    q = pd.read_csv(f"{D}/quant_adgrl/{r}/quant.sf", sep="\t", index_col=0, usecols=["Name", "NumReads"]).NumReads
    q.index = q.index.str.split(".").str[0]
    tot, s, fl = q.reindex(ALL_M).sum(), q[SHORT_M], q.reindex(FULL_M).sum()
    V.append(dict(Run=r, gene_reads=tot, short_reads=s, full_reads=fl, pct=100 * s / tot, ratio=np.log2((fl + 0.5) / (s + 0.5))))
Mm = pd.DataFrame(V).set_index("Run").join(S[["GSM", "Sex", "age", "mouse id number"]])
Mm["grp"] = Mm.age.map({3: "3 mo", 12: "12–15 mo", 15: "12–15 mo", 18: "18–21 mo", 21: "18–21 mo", 26: "26–28 mo", 28: "26–28 mo"})
MG = [g for g in ["3 mo", "12–15 mo", "18–21 mo", "26–28 mo"] if g in set(Mm.grp)]
Mm.to_csv(f"{T}/gse212336_hypothalamus_adgrl2_per_sample.tsv", sep="\t", float_format="%.4g")


# ---------------- statistics
from scipy.stats import mannwhitneyu


def ols(d, y, X, k):
    r = sm.OLS(d[y].values, np.column_stack([np.ones(len(d))] + X)).fit(); lo, hi = r.conf_int()[k]
    return dict(est=r.params[k], lo=lo, hi=hi, p=r.pvalues[k])


def dm(d, col):
    return [x for x in pd.get_dummies(d[col].astype(str), drop_first=True).astype(float).values.T]


def pooled_fc(d, groups, full, short, B=2000):
    """Fold change in pooled full-length : short (sum over individuals) vs the youngest group; bootstrap over individuals."""
    rng = np.random.default_rng(7); out = {}
    ref = d[d.grp == groups[0]]
    for g in groups:
        x = d[d.grp == g]
        est = (x[full].sum() / x[short].sum()) / (ref[full].sum() / ref[short].sum())
        bs = []
        for _ in range(B):
            a = x.iloc[rng.integers(0, len(x), len(x))]; b = ref.iloc[rng.integers(0, len(ref), len(ref))]
            bs.append(np.log2((a[full].sum() / max(a[short].sum(), 0.5)) / (b[full].sum() / max(b[short].sum(), 0.5))))
        bs = np.array(bs)
        out[g] = dict(log2fc=np.log2(est), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p_boot=2 * min((bs <= 0).mean(), (bs >= 0).mean()),
                      pooled_pct_short=100 * x[short].sum() / (x[short].sum() + x[full].sum()))
    return out


Mm["full_n"], Mm["short_n"] = Mm.full_reads, Mm.short_reads
R = []
hc = [Hh.SMRIN.values, Hh.SMTSISCH.values] + dm(Hh, "SEX") + dm(Hh, "DTHHRDY")
sc = dm(Mm, "Sex")
for species, d, G, cov in (("human", Hh, HG, hc), ("mouse", Mm, MG, sc)):
    fc = pooled_fc(d, G, "full_n", "short_n")
    for k, g in enumerate(G[1:], 1):
        X = [(d.grp == x).astype(float).values for x in G[1:]] + cov
        a, b = d[d.grp == g].pct, d[d.grp == G[0]].pct
        R.append(dict(species=species, contrast=f"{g} vs {G[0]}", n_ref=len(b), n=len(a), pct_ref_median=b.median(), pct_median=a.median(),
                      **{f"pct_{k_}": v for k_, v in ols(d, "pct", X, k).items()}, pct_mwu_p=mannwhitneyu(a, b).pvalue,
                      **{f"ratio_{k_}": v for k_, v in ols(d, "ratio", X, k).items()}, **{f"pooled_{k_}": v for k_, v in fc[g].items()}))
    if species == "mouse":
        R.append(dict(species=species, contrast="per month (trend)", n=len(d), **{f"pct_{k_}": v for k_, v in ols(d, "pct", [d.age.values.astype(float)] + cov, 1).items()},
                      **{f"ratio_{k_}": v for k_, v in ols(d, "ratio", [d.age.values.astype(float)] + cov, 1).items()}))
R = pd.DataFrame(R); R.to_csv(f"{T}/ageing_hypothalamus_adgrl2_human_mouse.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); print(R.round(4).T.to_string())
zero = Mm.assign(z=Mm.short_reads < 1).groupby("grp").z.agg(["sum", "size"]); print("mouse samples with 0 short reads:\n", zero)


# ---------------- figure
def box(ax, v, pos, col):
    ax.boxplot([v], positions=[pos], widths=0.6, showfliers=False, patch_artist=True, whis=(0, 100), orientation="horizontal",
               boxprops=dict(facecolor=col, edgecolor="#555555", lw=0.5), medianprops=dict(color="black", lw=0.8),
               whiskerprops=dict(color="#777777", lw=0.5), capprops=dict(color="#777777", lw=0.5))


def shades(n):
    return SHADE if n == 4 else [SHADE[0], SHADE[1], SHADE[3]]


def pct_panel(ax, d, groups, species):
    rng = np.random.default_rng(1); many = len(d) > 100
    for i, g in enumerate(groups):
        v = d[d.grp == g].pct
        box(ax, v, i, shades(len(groups))[i])
        ax.scatter(v, i + rng.uniform(-0.2, 0.2, len(v)), s=2 if many else 9, color="#333333" if many else (MAG if i < 2 else "white"),
                   edgecolor="none" if many else "#333333", lw=0.3, alpha=0.45 if many else 1, zorder=3)
        lab = f"n = {len(v)}"
        if i:
            r = R[(R.species == species) & (R.contrast == f"{g} vs {groups[0]}")].iloc[0]
            lab = f"P = {r.pct_p:.2g}\n" + lab
        ax.text(1.02, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.2, color="#444444", clip_on=False, linespacing=1.3)
    ax.set_yticks(range(len(groups)), groups); ax.set_ylim(len(groups) - 0.4, -0.6)
    ax.set_xlabel("Short isoform (% of gene)"); ax.set_xlim(0, d.pct.max() * 1.12)


def fc_panel(ax, d, groups, species):
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    for i, g in enumerate(groups):
        r = R[(R.species == species) & (R.contrast == f"{g} vs {groups[0]}")]
        if not len(r): ax.scatter(0, i, marker="|", color="#777777", s=40); continue
        r = r.iloc[0]
        lo, hi = max(r.pooled_lo, XL[0]), min(r.pooled_hi, XL[1])
        ax.plot([lo, hi], [i, i], color=shades(len(groups))[i], lw=2.2, solid_capstyle="butt")
        if r.pooled_hi > XL[1]: ax.annotate("", xy=(XL[1], i), xytext=(XL[1] - 0.35, i), arrowprops=dict(arrowstyle="->", lw=0.8, color=shades(len(groups))[i]))
        ax.scatter(r.pooled_log2fc, i, color=MAG, edgecolor="white", s=30, zorder=3, lw=0.5)
        ax.text(1.02, i, f"×{2 ** r.pooled_log2fc:.2f}\nP = {max(r.pooled_p_boot, 1 / 2000):.2g}", transform=ax.get_yaxis_transform(), ha="left", va="center",
                fontsize=6.2, color="#444444", clip_on=False, linespacing=1.3)
    ax.set_yticks(range(len(groups)), []); ax.set_ylim(len(groups) - 0.4, -0.6); ax.set_xlim(*XL)
    ax.set_xlabel(f"log$_2$ fold change in full-length : short\nvs {groups[0]} (pooled reads, 95% CI)")
    top = ax.secondary_xaxis("top", functions=(lambda x: 2 ** x, np.log2)); top.tick_params(labelsize=7)
    top.set_xticks([1 / 16, 0.25, 1, 4], ["1/16", "1/4", "1", "4"]); top.set_xlabel("Fold change", fontsize=7, labelpad=2)


XL = (-4.5, 2.5)
fig = plt.figure(figsize=(6.4, 5.4))
gs = fig.add_gridspec(2, 2, height_ratios=[3, 4], hspace=0.8, wspace=0.32, left=0.13, right=0.9, top=0.87, bottom=0.11)
ax = {k: fig.add_subplot(gs[i, j]) for k, i, j in (("a", 0, 0), ("b", 0, 1), ("c", 1, 0), ("d", 1, 1))}
pct_panel(ax["a"], Hh, HG, "human"); fc_panel(ax["b"], Hh, HG, "human")
pct_panel(ax["c"], Mm, MG, "mouse"); fc_panel(ax["d"], Mm, MG, "mouse")
for k, sp in (("a", "Human hypothalamus (GTEx v8): $ADGRL2$-212"), ("c", "Mouse hypothalamus (GSE212336): $Adgrl2$-209")):
    y = ax[k].get_position().y1
    fig.text(0.02, y + 0.075, sp, fontsize=8.5, color=MAG, fontweight="bold")
    fig.text(0.02, y + 0.015, k, fontsize=11, fontweight="bold")
for k in "bd": fig.text(ax[k].get_position().x0 - 0.03, ax[k].get_position().y1 + 0.015, k, fontsize=11, fontweight="bold")
for e in ("png", "pdf"): fig.savefig(f"{F}/fig_ageing_hypothalamus_human_mouse.{e}", dpi=300)

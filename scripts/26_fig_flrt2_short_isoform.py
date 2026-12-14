"""Fasting, Flrt2 and the short Adgrl2 isoform in mouse hypothalamus (GSE358479, low-fat-diet mice only; HFD excluded).
  a  GTEx brain: age effect (t) on FLRT2 expression and on the ADGRL2-212 / ADGRL3-201 fraction (scripts/27, 09)
  b  GTEx brain: per-region r between FLRT2 and the short-isoform fraction (technical covariates removed)
  c  Flrt2 expression (log2 CPM), refed vs fasted
  d  Adgrl2-209 isoform fraction, refed vs fasted
  e  Flrt2 vs Adgrl2-209 fraction per mouse
Statistics: OLS y ~ feeding state + sex; per-mouse Pearson r, raw and partial (residuals after state + sex).
Adgrl3-219 is reported in the table only. Gene counts = sum of transcript counts (Ensembl 114 gene ids); genes with mean >= 20 counts.
Usage: python scripts/26_fig_flrt2_short_isoform.py <Ensembl mouse GTF> <GSE358479 dir>
"""
import sys, gzip, re
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

gtf, D = sys.argv[1:3]
T, FIG = "results/tables", "results/figures"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
FED, FAST = "#7f8c8d", "#c0392b"

with gzip.open(f"{D}/GSE358479_series_matrix.txt.gz", "rt") as fh:
    t = [l for l in fh if l.startswith("!Sample_title")][0]
md = pd.DataFrame([x.strip('"\n').split("_") for x in t.split("\t")[1:]], columns=["mice", "id", "tissue", "sex", "diet", "state"])
md.index = md.id.str.replace("ID", ""); md = md[["sex", "diet", "state"]]
X = pd.read_excel(f"{D}/GSE358479_Results_matrix.xlsx", sheet_name="Transcripts").set_index("transcript_id")
X.index = X.index.astype(str).str.split(".").str[0]; X.columns = X.columns.astype(str)
md = md.loc[[c for c in X.columns if c in md.index]]
md = md[md.diet == "LFD"]
X = X[md.index].apply(pd.to_numeric, errors="coerce").fillna(0)

tx2g, sym = {}, {}
with gzip.open(gtf, "rt") as fh:
    for l in fh:
        if l[0] == "#": continue
        f = l.split("\t")
        if f[2] != "transcript": continue
        tid = re.search(r'transcript_id "([^"]+)', f[8]).group(1); gid = re.search(r'gene_id "([^"]+)', f[8]).group(1)
        tx2g[tid] = gid; m = re.search(r'gene_name "([^"]+)', f[8])
        if m: sym[m.group(1)] = gid
X = X[X.index.isin(list(tx2g))]
Gc = X.groupby(pd.Series(tx2g).reindex(X.index).values).sum()
Gc = Gc[Gc.mean(axis=1) >= 20]
L = np.log2(Gc / Gc.sum() * 1e6 + 1)

d = md.copy()
d["Flrt2"] = L.loc[sym["Flrt2"]]
d["Adgrl2-209"] = X.loc["ENSMUST00000198139"] / Gc.loc[sym["Adgrl2"]]
d["Adgrl3-219"] = X.loc["ENSMUST00000124117"] / Gc.loc[sym["Adgrl3"]]
fast = [s for s in d.state.unique() if s.lower().startswith("fast")][0]
fed = [s for s in d.state.unique() if s != fast][0]
Xd = np.column_stack([np.ones(len(d)), (d.state == fast), (d.sex == d.sex.iloc[0])]).astype(float)


def ols(y, coef):
    XtX = np.linalg.pinv(Xd.T @ Xd); b = XtX @ Xd.T @ y; r = y - Xd @ b; df = len(y) - Xd.shape[1]
    tv = b[coef] / np.sqrt(r @ r / df * XtX[coef, coef]); return b[coef], tv, 2 * stats.t.sf(abs(tv), df)


res = lambda y: y - Xd @ np.linalg.lstsq(Xd, y, rcond=None)[0]
rows = []
for v in ["Flrt2", "Adgrl2-209", "Adgrl3-219"]:
    for lab, c in [("fasted vs refed", 1)]:
        b, tv, p = ols(d[v].values.astype(float), c); rows.append(dict(variable=v, contrast=lab, estimate=b, t=tv, p=p))
for v in ["Adgrl2-209", "Adgrl3-219"]:
    r0, p0 = stats.pearsonr(d.Flrt2, d[v]); r1, p1 = stats.pearsonr(res(d.Flrt2.values), res(d[v].values.astype(float)))
    rows.append(dict(variable=f"Flrt2 ~ {v}", contrast="per-mouse r (raw)", estimate=r0, p=p0))
    rows.append(dict(variable=f"Flrt2 ~ {v}", contrast="per-mouse r (adj. sex, state)", estimate=r1, p=p1))
S = pd.DataFrame(rows); S.to_csv(f"{T}/flrt2_short_isoform_hypothalamus.tsv", sep="\t", index=False)
print(S.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
st = {(r.variable, r.contrast): r for r in S.itertuples()}

GROUPS = [("LFD", fed), ("LFD", fast)]
rng = np.random.default_rng(1)


def fmt(p):
    if p >= 1e-3: return f"{p:.2g}"
    m, e = f"{p:.1e}".split("e"); return f"{m} \\times 10^{{{int(e)}}}".join("$$")


def strip(ax, v, ylab):
    for i, (di, s) in enumerate(GROUPS):
        y = d[(d.diet == di) & (d.state == s)][v].values; c = FAST if s == fast else FED
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(y)), y, s=14, color=c, alpha=0.85, edgecolor="white", linewidth=0.3, zorder=3)
        ax.hlines(y.mean(), i - 0.25, i + 0.25, color="black", lw=0.9, zorder=4)
    ax.set_xticks(range(2), [s.capitalize() for di, s in GROUPS])
    ax.set_xlim(-0.6, 1.6); ax.set_ylabel(ylab)
    p = st[(v, "fasted vs refed")].p
    ax.text(0.02, 1.0, f"Fasting: $P$ = {fmt(p)}", transform=ax.transAxes, va="bottom", fontsize=7)


def scat(ax, v, ylab):
    for s, c in [(fed, FED), (fast, FAST)]:
        m = d.state == s
        ax.scatter(d.Flrt2[m], d[v][m], s=14, color=c, alpha=0.85, edgecolor="white", linewidth=0.3, label=s.capitalize(), zorder=3)
    b = np.polyfit(d.Flrt2, d[v].astype(float), 1); xx = np.linspace(d.Flrt2.min(), d.Flrt2.max(), 10)
    ax.plot(xx, np.polyval(b, xx), color="black", lw=0.7, zorder=2)
    r0 = st[(f"Flrt2 ~ {v}", "per-mouse r (raw)")]; r1 = st[(f"Flrt2 ~ {v}", "per-mouse r (adj. sex, state)")]
    ax.text(0.02, 1.0, f"$r$ = {r0.estimate:.2f} ($P$ = {fmt(r0.p)})\npartial $r$ = {r1.estimate:.2f} ($P$ = {fmt(r1.p)})",
            transform=ax.transAxes, va="bottom", fontsize=7)
    ax.set_xlabel("$Flrt2$ (log$_2$ CPM)"); ax.set_ylabel(ylab)


# ---- ageing (human GTEx brain; scripts/27)
A = pd.read_csv(f"{T}/gtex_flrt2_age_short_isoform.tsv", sep="\t").set_index("tissue")
REG = [("Frontal Cortex (BA9)", "Frontal cortex (BA9)"), ("Cortex", "Cortex"), ("Anterior cingulate cortex (BA24)", "Anterior cingulate (BA24)"),
       ("Hippocampus", "Hippocampus"), ("Amygdala", "Amygdala"), ("Hypothalamus", "Hypothalamus"),
       ("Caudate (basal ganglia)", "Caudate"), ("Putamen (basal ganglia)", "Putamen"), ("Nucleus accumbens (basal ganglia)", "Nucleus accumbens"),
       ("Substantia nigra", "Substantia nigra"), ("Cerebellum", "Cerebellum"), ("Cerebellar Hemisphere", "Cerebellar hemisphere"),
       ("Spinal cord (cervical c-1)", "Spinal cord (C1)")]
RED, BLUE, GREY = "#c0392b", "#2471a3", "#4d4d4d"
SER = [("ADGRL2-212", RED, "D", 0.0), ("ADGRL3-201", BLUE, "o", 0.0)]


def age_panel(ax):
    y = np.arange(len(REG))
    ax.scatter(A.loc[[r[0] for r in REG], "FLRT2_age_t"], y, marker="s", s=18, color=GREY, zorder=3, label="FLRT2", edgecolor="white", linewidth=0.4)
    for lab, c, mk, _ in SER:
        ax.scatter(A.loc[[r[0] for r in REG], f"{lab}_age_t"], y, marker=mk, s=18, color=c, zorder=3, label=lab, edgecolor="white", linewidth=0.4)
    ax.axvline(0, color="black", lw=0.5, zorder=0); ax.axvspan(-1.96, 1.96, color="#f2f2f2", zorder=-1, lw=0)
    ax.set_yticks(y, [r[1] for r in REG]); ax.set_ylim(len(REG) - 0.4, -0.6)
    ax.set_xlabel("Age effect ($t$)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, frameon=False, prop=dict(style="italic", size=7), handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)


def corr_panel(ax):
    y = np.arange(len(REG))
    for lab, c, mk, _ in SER:
        ax.scatter(A.loc[[r[0] for r in REG], f"{lab}_r_FLRT2"], y, marker=mk, s=18, color=c, zorder=3, edgecolor="white", linewidth=0.4)
    ax.axvline(0, color="black", lw=0.5, zorder=0)
    ax.set_yticks(y, []); ax.set_ylim(len(REG) - 0.4, -0.6)
    ax.set_xlabel("$r$ (FLRT2 vs isoform fraction)")


fig = plt.figure(figsize=(7.0, 6.0))
gt = fig.add_gridspec(1, 2, left=0.25, right=0.98, top=0.95, bottom=0.53, width_ratios=[1.25, 0.75], wspace=0.06)
gb = fig.add_gridspec(1, 3, left=0.08, right=0.98, top=0.36, bottom=0.07, width_ratios=[0.7, 0.7, 1.3], wspace=0.55)
a1, a2 = fig.add_subplot(gt[0]), fig.add_subplot(gt[1])
age_panel(a1); corr_panel(a2)
c1, c2, c3 = fig.add_subplot(gb[0]), fig.add_subplot(gb[1]), fig.add_subplot(gb[2])
strip(c1, "Flrt2", "$Flrt2$ (log$_2$ CPM)")
strip(c2, "Adgrl2-209", "$Adgrl2$-209 fraction")
scat(c3, "Adgrl2-209", "$Adgrl2$-209 fraction")
c3.legend(loc="lower right", frameon=False, fontsize=7, handletextpad=0.1)
for ax, l in [(a1, "a"), (a2, "b"), (c1, "c"), (c2, "d"), (c3, "e")]:
    x0 = ax.get_position().x0
    fig.text(0.005 if l in "ac" else x0 - (0.03 if l == "b" else 0.07), ax.get_position().y1 + (0.045 if l in "ab" else 0.05),
             l, fontsize=11, fontweight="bold", va="bottom")
for ext in ("png", "pdf"):
    fig.savefig(f"{FIG}/fig7_flrt2_short_isoform.{ext}", dpi=300, bbox_inches="tight")
print("saved")

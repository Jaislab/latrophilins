"""Figure: ADGRL QTLs and GWAS colocalisation (data from scripts/23 and 28; Open Targets Platform).
  a  ADGRL2 C-terminal locus (hg38): transcript models (GENCODE v26 / Ensembl 88) and fine-mapped credible sets of the
     internal-exon sQTL (GTEx v10 skin, leafcutter 81988426-81990391) mirrored against HDL cholesterol (GCST90662894).
  b  GWAS colocalisation (COLOC H4 >= 0.5) of all Open Targets QTL credible sets for ADGRL1-3, grouped by QTL feature.
Usage: python scripts/29_fig_adgrl_qtl.py <Ensembl 88 human GTF> <qtl work dir>
"""
import sys, gzip, re, json, urllib.request
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

gtf, work = sys.argv[1:3]
T, FIG = "results/tables", "results/figures"
plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "svg.fonttype": "none"})
OT = "https://api.platform.opentargets.org/api/v4/graphql"
QTL_SET, HDL_SET = "52d8cd9af8ba21336d074862d96cdea1", "72e60ecac8a52a755d2865fb2b0094ad"
X0, X1 = 81_885_000, 82_055_000
ORANGE, GREY, DARK = "#c0392b", "#8c8c8c", "#333333"


def members(sid):
    q = 'query($id:String!){credibleSet(studyLocusId:$id){study{traitFromSource} locus(page:{index:0,size:500}){rows{variant{id rsIds} posteriorProbability}}}}'
    r = urllib.request.Request(OT, data=json.dumps({"query": q, "variables": {"id": sid}}).encode(), headers={"Content-Type": "application/json"})
    d = json.load(urllib.request.urlopen(r, timeout=120))["data"]["credibleSet"]["locus"]["rows"]
    return pd.DataFrame([dict(pos=int(x["variant"]["id"].split("_")[1]), rsid=(x["variant"]["rsIds"] or [""])[0], pp=x["posteriorProbability"]) for x in d])


A, B = members(QTL_SET), members(HDL_SET)
pd.concat([A.assign(set="sQTL skin (GTEx v10) 81988426-81990391"), B.assign(set="HDL cholesterol GCST90662894")]).to_csv(
    f"{T}/adgrl2_ctail_sqtl_hdl_credible_sets.tsv", sep="\t", index=False)

# transcript models in the window
tx = {}
with gzip.open(gtf, "rt") as fh:
    for l in fh:
        if 'gene_name "ADGRL2"' not in l: continue
        f = l.split("\t")
        if f[2] != "exon": continue
        tid = re.search(r'transcript_id "([^"]+)', f[8]).group(1)
        tx.setdefault(tid, []).append((int(f[3]), int(f[4])))
SHOW = [("ENST00000370717", "Full length"), ("ENST00000402328", "ADGRL2-212"), (None, "Internal-exon transcript")]
inner = [t for t, ex in tx.items() if any(a == 81988392 for a, b in ex)]
SHOW[2] = (inner[0] if inner else None, SHOW[2][1])
if SHOW[0][0] not in tx:  # fall back to the transcript with most exons
    SHOW[0] = (max(tx, key=lambda t: len(tx[t])), "Full length")

fig = plt.figure(figsize=(7.2, 6.4))
g = fig.add_gridspec(3, 1, left=0.24, right=0.97, top=0.97, bottom=0.62, height_ratios=[0.9, 1, 1], hspace=0.22)
at, aq, ah = fig.add_subplot(g[0]), fig.add_subplot(g[1]), fig.add_subplot(g[2])
for i, (t, lab) in enumerate(SHOW):
    ex = sorted(e for e in tx.get(t, []) if e[1] >= X0 and e[0] <= X1)
    if not ex: continue
    y = 2 - i
    at.plot([max(ex[0][0], X0), min(ex[-1][1], X1)], [y, y], color=DARK, lw=0.6)
    for a, b in ex:
        at.add_patch(Rectangle((a, y - 0.22), max(b - a, 150), 0.44, color=ORANGE if (a, b) == (81988392, 81988426) else DARK, lw=0))
    at.text(X0 - 2000, y, lab, ha="right", va="center", fontsize=7, style="italic" if lab.startswith("ADGRL") else "normal")
at.set_xlim(X0, X1); at.set_ylim(-0.6, 2.6); at.axis("off")
at.annotate("internal exon", xy=(81988409, -0.25), xytext=(82012000, -0.45), fontsize=6.5, color=ORANGE, va="center",
            arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.6))
for ax, D, lab, c in ((aq, A, "sQTL, internal exon (GTEx skin)", ORANGE), (ah, B, "HDL cholesterol GWAS", "#2471a3")):
    D = D[(D.pos >= X0) & (D.pos <= X1)]
    ax.vlines(D.pos, 0, D.pp, color=c, lw=0.8)
    ax.scatter(D.pos, D.pp, s=9, color=c, zorder=3, lw=0)
    shared = set(A.rsid) & set(B.rsid) - {""}
    sh = D[D.rsid.isin(shared)]
    ax.scatter(sh.pos, sh.pp, s=24, facecolor="none", edgecolor="black", lw=0.6, zorder=4)
    top = D.sort_values("pp").iloc[-1]
    ax.text(top.pos + 1500, top.pp, top.rsid, fontsize=6.5, va="center")
    ax.set_xlim(X0, X1); ax.set_ylim(0, D.pp.max() * 1.25); ax.set_ylabel("PIP", fontsize=7)
    ax.text(0.01, 0.92 if ax is aq else 0.08, lab, transform=ax.transAxes, va="top" if ax is aq else "bottom", fontsize=7)
aq.set_xticks([]); aq.spines["bottom"].set_visible(False)
ah.set_xticks(np.arange(81_900_000, X1, 25_000), [f"{x / 1e6:.3f}" for x in np.arange(81_900_000, X1, 25_000)])
ah.set_xlabel("chr1 position (Mb, hg38)")
ah.invert_yaxis()

# ---- b: colocalisation matrix
M = pd.read_csv(f"{T}/ot_adgrl_qtl_gwas_coloc.tsv", sep="\t")
M = M[M.h4 >= 0.5].copy()


def feat(r):
    if r.gene != "ADGRL2": return f"{r.gene} expression / splicing"
    pos = [int(x) for x in re.findall(r"(?<=[:_-])(\d{7,})", str(r.feature))]
    if any(p < 81_500_000 for p in pos): return "ADGRL2 5′ exon 2 splicing"
    if any(p > 81_900_000 for p in pos): return "ADGRL2 C-tail internal exon"
    return "ADGRL2 expression"


def trait(t):
    tl = t.lower()
    for k, v in [("phospholipids", "HDL phospholipids"), ("hdl", "HDL cholesterol"), ("high-density", "HDL cholesterol"),
                 ("triglyceride", "Triglycerides"), ("glutamyl", "Liver enzymes (GGT, ALT)"), ("aminotransferase", "Liver enzymes (GGT, ALT)"),
                 ("liver enzyme", "Liver enzymes (GGT, ALT)"), ("glucose", "Glucose"), ("flrt2", "Plasma FLRT2"), ("latrophilin-3", "Plasma latrophilin-3"),
                 ("prostate", "PSA"), ("glaucoma", "Glaucoma"), ("sitting height", "Height"), ("height", "Height"), ("white blood", "White cell count"),
                 ("retinal", "Retinal thickness"), ("executive", "Executive function")]:
        if k in tl: return v
    return None


M["feat"] = M.apply(feat, axis=1); M["trait"] = M.gwas_trait.map(trait)
M = M.dropna(subset=["trait"])
P = M.groupby(["feat", "trait"]).agg(h4=("h4", "max"), n=("studyLocusId", "nunique")).reset_index()
P.to_csv(f"{T}/ot_adgrl_coloc_summary.tsv", sep="\t", index=False)
ROWS = ["ADGRL2 C-tail internal exon", "ADGRL2 expression", "ADGRL2 5′ exon 2 splicing", "ADGRL3 expression / splicing", "ADGRL1 expression / splicing"]
COLS = ["HDL cholesterol", "HDL phospholipids", "Triglycerides", "Glucose", "Liver enzymes (GGT, ALT)", "Plasma FLRT2", "Plasma latrophilin-3",
        "PSA", "Height", "Glaucoma", "White cell count", "Retinal thickness", "Executive function"]
COLS = [c for c in COLS if c in set(P.trait)]; ROWS = [r for r in ROWS if r in set(P.feat)]
METAB = {"HDL cholesterol", "HDL phospholipids", "Triglycerides", "Glucose", "Liver enzymes (GGT, ALT)"}
ab = fig.add_axes([0.30, 0.10, 0.67, 0.36])
for _, r in P.iterrows():
    x, y = COLS.index(r.trait), ROWS.index(r.feat)
    ab.scatter(x, y, s=20 + 160 * (r.h4 - 0.5) / 0.5, color="#2471a3" if r.trait in METAB else ("#c0392b" if r.trait.startswith("Plasma") else GREY),
               edgecolor="white", lw=0.4, zorder=3)
ab.set_xticks(range(len(COLS)), COLS, rotation=45, ha="right")
ab.set_yticks(range(len(ROWS)), ROWS); ab.set_ylim(len(ROWS) - 0.5, -0.5); ab.set_xlim(-0.6, len(COLS) - 0.4)
ab.grid(color="#eeeeee", lw=0.5, zorder=0); ab.set_axisbelow(True)
for h in (0.5, 0.8, 1.0):
    ab.scatter([], [], s=20 + 160 * (h - 0.5) / 0.5, color=GREY, label=f"{h:g}")
ab.legend(title="COLOC H4", loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=6.5, title_fontsize=6.5, labelspacing=1.0)
fig.text(0.01, 0.975, "a", fontsize=11, fontweight="bold", va="top")
fig.text(0.01, 0.48, "b", fontsize=11, fontweight="bold", va="top")
for ext in ("png", "pdf"):
    fig.savefig(f"{FIG}/fig8_adgrl_qtl_coloc.{ext}", dpi=300, bbox_inches="tight")
print(P.pivot(index="feat", columns="trait", values="h4").round(2).to_string())
print("shared credible-set variants:", sorted(set(A.rsid) & set(B.rsid) - {""}))

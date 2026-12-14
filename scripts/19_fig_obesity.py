"""Figure 5: latrophilins in obesity.
A  METSIM adipose RNA-seq: ADGRL2 vs BMI (adjusted for age, TIN, batch)
B  ADGRL1-4 effect (t) across obesity / diet contrasts
C  DiOGenes: paired change in ADGRL1 / ADGRL2 through low-calorie diet and weight maintenance
D  ADGRL2 short-isoform (C- vs N-terminal junction) index in obesity contrasts vs 40 long control genes
Usage: python scripts/19_fig_obesity.py <data dir> <snaptron workdir> <out png>
"""
import sys, gzip
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

D, SW, out = sys.argv[1:4]
T = "results/tables"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
COL = {"ADGRL1": "#257de0", "ADGRL2": "#f47230", "ADGRL3": "#00b894", "ADGRL4": "#f2a600"}
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})


def series_meta(path):
    rows = {}
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1"):
            f = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            key = "title" if f[0] == "!Sample_title" else f[1].split(":")[0].strip()
            rows[key] = f[1:] if key == "title" else [x.rsplit(":", 1)[1].strip() for x in f[1:]]
    return pd.DataFrame(rows)


fig, ax = plt.subplots(2, 2, figsize=(12.5, 9.4))
fig.patch.set_facecolor("white")

# ---- A
m = series_meta(f"{D}/GSE135134/matrix.txt.gz").set_index("title")
tpm = pd.read_csv(f"{D}/GSE135134/tpm.txt.gz", sep="\t", index_col=0)
tpm.index = tpm.index.str.split(".").str[0]
m = m.loc[tpm.columns.astype(str)]
y = np.log2(tpm.loc["ENSG00000117114"].values + 1)
bmi = m.bmi.astype(float).values
Z = np.column_stack([np.ones(len(m)), m.age.astype(float), m["transcript integrity number"].astype(float),
                     pd.get_dummies(m["sequencing batch"], drop_first=True).astype(float).values])
res = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0] + y.mean()
a = ax[0, 0]
a.scatter(bmi, res, s=10, color="#84b9f3", edgecolor="white", linewidth=0.4, zorder=2)
sl = stats.linregress(bmi, res)
xx = np.linspace(bmi.min(), bmi.max(), 50)
a.plot(xx, sl.intercept + sl.slope * xx, color="#1757ac", lw=2, zorder=3)
r = pd.read_csv(f"{T}/adipose_rnaseq_obesity_adgrl.tsv", sep="\t")
rr = r[(r.dataset.str.contains("METSIM")) & (r.gene == "ADGRL2")].iloc[0]
a.set_title("A  METSIM adipose RNA-seq (434 men): ADGRL2 falls with BMI", loc="left", fontsize=10, color=INK)
a.text(0.98, 0.96, f"−{abs(rr.beta):.2f} log2 per SD BMI\np = {rr.p:.0e}; top {100*(1-rr.genome_pct_abs_t):.0f}% of genes\n(array, n=770: p = 3e-12)",
       transform=a.transAxes, ha="right", va="top", color=INK, fontsize=8.5,
       bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2), zorder=5)
a.set_xlabel("BMI (kg/m²)"); a.set_ylabel("ADGRL2 log2(TPM+1), adj. age, TIN, batch")
a.grid(color=GRID, lw=0.6, zorder=0)

# ---- B
rows = []
h = pd.read_csv(f"{T}/obesity_human_adipose.tsv", sep="\t")
for (ds, ct), g in h.groupby(["dataset", "contrast"]):
    if not ((ds.startswith("METSIM") and ct == "per SD bmi") or ds.startswith("Arner")): continue
    for gene, gg in g.groupby("gene"):
        top = gg.sort_values("mean_expr").iloc[-1]
        lab = "METSIM array, BMI (770)" if ds.startswith("METSIM") else "Arner array, obese vs lean (56)"
        rows.append((lab, gene, top.beta / top.se))
for _, x in r.iterrows():
    if "METSIM" in x.dataset: lab = "METSIM RNA-seq, BMI (434)"
    elif x.test.startswith("CID1->CID2"): lab = "DiOGenes, low-cal diet (220 pairs)"
    elif x.test.startswith("CID2->CID3"): lab = "DiOGenes, maintenance (150 pairs)"
    else: continue
    rows.append((lab, x.gene, x.t))
mh = pd.read_csv(f"{T}/obesity_mouse_hypothalamus_gene.tsv", sep="\t")
for _, x in mh[mh.gene.str.startswith("Adgrl")].iterrows():
    rows.append(("Mouse hypothal., HFD vs LFD (31)", x.gene.upper(), x.t))
B = pd.DataFrame(rows, columns=["contrast", "gene", "t"])
order = ["METSIM array, BMI (770)", "METSIM RNA-seq, BMI (434)", "Arner array, obese vs lean (56)",
         "DiOGenes, low-cal diet (220 pairs)", "DiOGenes, maintenance (150 pairs)", "Mouse hypothal., HFD vs LFD (31)"]
a = ax[0, 1]
a.axvspan(-1.96, 1.96, color="#f3f3f3", zorder=0); a.axvline(0, color=INK2, lw=0.8)
off = {"ADGRL1": -0.24, "ADGRL2": -0.08, "ADGRL3": 0.08, "ADGRL4": 0.24}
for gene in COL:
    s = B[B.gene == gene]
    yy = [order.index(c) + off[gene] for c in s.contrast]
    a.scatter(s.t, yy, s=42, color=COL[gene], edgecolor="white", linewidth=1, label=gene, zorder=3)
a.set_yticks(range(len(order))); a.set_yticklabels(order, fontsize=8); a.invert_yaxis()
a.set_xlabel("t  (negative = lower with obesity / during diet; grey band |t| < 1.96)")
a.set_title("B  Effect across obesity and diet datasets", loc="left", fontsize=10, color=INK)
a.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=4, handletextpad=0.2)
a.grid(axis="x", color=GRID, lw=0.6, zorder=0)

# ---- C
m2 = series_meta(f"{D}/GSE141221/matrix.txt.gz")
m2["key"] = m2.title.str.replace(r"_S\d+$", "", regex=True).str.replace(r"b$", "", regex=True).str.replace("-", "_")
m2["cid"] = m2[[c for c in m2.columns if c.startswith("cid")][0]].str.upper()
m2 = m2.drop_duplicates("key").set_index("key")
cnt = pd.read_csv(f"{D}/GSE141221/counts.csv.gz", index_col=0)
cnt.index = cnt.index.str.split(".").str[0]
cnt = cnt[[c for c in cnt.columns if c in m2.index]]
cpm = np.log2(cnt / cnt.sum(axis=0) * 1e6 + 1)
meta = m2.loc[cnt.columns, ["individual", "cid"]].rename_axis("key")
a = ax[1, 0]
ids = {c: meta[meta.cid == c].reset_index().drop_duplicates("individual").set_index("individual")["key"] for c in ("CID1", "CID2", "CID3")}
for gene, eid in (("ADGRL1", "ENSG00000072071"), ("ADGRL2", "ENSG00000117114")):
    mu, lo, hi = [0], [0], [0]
    for c in ("CID2", "CID3"):
        k = ids["CID1"].index.intersection(ids[c].index)
        d = cpm.loc[eid, ids[c].loc[k].values].values - cpm.loc[eid, ids["CID1"].loc[k].values].values
        ci = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
        mu.append(d.mean()); lo.append(d.mean() - ci); hi.append(d.mean() + ci)
    xs = np.arange(3)
    a.fill_between(xs, lo, hi, color=COL[gene], alpha=0.15, lw=0)
    a.plot(xs, mu, color=COL[gene], lw=2, marker="o", ms=7, mec="white", mew=1.5)
    a.text(2.08, mu[-1], gene, color=INK, va="center", fontsize=9)
a.axhline(0, color=INK2, lw=0.8)
a.set_xticks(range(3)); a.set_xticklabels(["Baseline", "After 8-wk\n800 kcal/d diet", "After 6-mo\nmaintenance"])
a.set_xlim(-0.2, 2.45)
a.set_ylabel("Change from baseline, log2 CPM (mean, 95% CI)")
a.set_title("C  DiOGenes adipose: ADGRL1 tracks energy restriction\n     same people over time; n = 220 pairs at diet end, 162 at maintenance", loc="left", fontsize=10, color=INK)
a.grid(axis="y", color=GRID, lw=0.6)

# ---- D
I = pd.read_csv(f"{SW}/short_index_per_sample.tsv", sep="\t", index_col=0)
COV = pd.read_csv(f"{SW}/short_index_coverage.tsv", sep="\t", index_col=0)
M = pd.read_csv(f"{SW}/samples_meta.tsv", sep="\t", dtype=str).fillna("").drop_duplicates("sample_name").set_index("sample_name")
att = M.sample_attributes.apply(lambda s: dict(kv.split(";;", 1) for kv in s.split("|") if ";;" in kv))
C = [("SRP053101", "time", "T0", "T3", "Bariatric surgery, after vs before (22 pairs)"),
     ("SRP122528", "timepoint", "PreWL", "PostWL", "Weight loss, after vs before (10 pairs)"),
     ("SRP037778", "grouping", "Lean", "Obese", "Omental fat, obese vs lean (3 vs 4)"),
     ("SRP100603", "disease state", "Control", "Obese", "iPSC hypothal. neurons, obese vs ctrl (5 vs 9)")]
a = ax[1, 1]
for i, (st, k, g0, g1, lab) in enumerate(C):
    sm = M[(M.study_acc == st)].index.intersection(I.index)
    grp = pd.Series({s: att[s].get(k, "") for s in sm})
    if st == "SRP100603": grp = grp[[att[s].get("cell type") == "Hypothalamus neuron" for s in grp.index]]
    A_, B_ = grp[grp == g0].index, grp[grp == g1].index
    ts = {g: stats.ttest_ind(I.loc[B_, g].dropna(), I.loc[A_, g].dropna()).statistic for g in I.columns}
    ct = np.array([v for g, v in ts.items() if g not in ("ADGRL2", "ADGRL3") and np.isfinite(v)])
    jit = (np.random.default_rng(i).random(len(ct)) - 0.5) * 0.3
    a.scatter(ct, i + jit, s=12, color="#b3b3b3", zorder=2, label="40 long control genes (3′-bias background)" if i == 0 else None)
    for gene, dy in (("ADGRL2", 0), ("ADGRL3", 0.3)):
        okA, okB = (COV.loc[A_, gene] >= 5).sum(), (COV.loc[B_, gene] >= 5).sum()
        if okA < 3 or okB < 3:
            if gene == "ADGRL3": a.text(-1.9, i + dy, "ADGRL3: too few reads", fontsize=7, color=INK2, va="center")
            continue
        g_ok = COV.index[COV[gene] >= 5]
        tv = stats.ttest_ind(I.loc[B_.intersection(g_ok), gene], I.loc[A_.intersection(g_ok), gene]).statistic
        a.scatter(tv, i + dy, s=70, color=COL[gene], edgecolor="white", linewidth=1.2, zorder=3,
                  label=f"{gene} short-isoform index" if gene == "ADGRL2" and i == 0 or gene == "ADGRL3" and st == "SRP100603" else None)
        a.text(tv + 0.1, i + (dy + 0.17 if gene == "ADGRL3" else -0.2), f"{100*(ct < tv).mean():.0f}th pct", ha="left", fontsize=7.5, color=INK)
a.axvline(0, color=INK2, lw=0.8)
a.set_yticks(range(len(C))); a.set_yticklabels([c[4] for c in C], fontsize=8); a.set_ylim(len(C) - 0.35, -0.9)
a.set_xlabel("t, change in C-terminal / N-terminal junction ratio")
a.set_title("D  ADGRL2/3 short-isoform signal stays within background", loc="left", fontsize=10, color=INK)
a.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, handletextpad=0.2, columnspacing=0.8)
a.text(0.99, 0.99, "Mouse HFD hypothalamus (n = 31): Adgrl2-209 −1.1 points, p = 0.09;\nAdgrl3-219 +0.8 points, p = 0.54", transform=a.transAxes, ha="right", va="top",
       fontsize=7.5, color=INK2)
a.grid(axis="x", color=GRID, lw=0.6, zorder=0)

fig.tight_layout(h_pad=2.2, w_pad=2)
fig.savefig(out, dpi=200)
print("saved", out)

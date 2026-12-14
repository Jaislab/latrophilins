"""Diet / feeding-state effect on short Adgrl isoforms vs a matched 3'-fragment null (mouse analogue of fig4).

GSE358479: mouse hypothalamus, HFD vs LFD x sex x fasted/refed, transcript-level counts for every transcript.
Target short isoforms: Adgrl2-209 (ENSMUST00000198139; 7TM + C-tail, = human ADGRL2-212, tagged cds_start_NF) and
Adgrl3-219 (ENSMUST00000124117; 13-exon GAIN/7TM/C-tail model, analogue of human ADGRL3-201).
Null (as script 07 for GTEx): protein_coding transcripts tagged cds_start_NF / mRNA_start_NF whose 5' end lies in the
3' half of a gene > 50 kb that also has a complete protein_coding transcript (Ensembl 114, GRCm39).
For each transcript: fraction = transcript counts / gene counts; OLS fraction ~ diet + sex + state, and per-sex models.
Filters (target and null alike): gene mean >= 100 counts, transcript mean >= 10 counts and mean fraction >= 0.02.
Usage: python scripts/21_hfd_fragment_null.py <Ensembl mouse GTF> <data dir> <out tsv> <out png>
"""
import sys, gzip, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

gtf, D, out, png = sys.argv[1:5]
TARGET = {"ENSMUST00000198139": "Adgrl2-209", "ENSMUST00000124117": "Adgrl3-219"}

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
T = pd.DataFrame(tx)
G = pd.DataFrame(genes, index=["gs", "ge"]).T
T = T.join(G, on="gene", how="inner"); T["glen"] = T["ge"] - T["gs"]
T["rel5"] = np.where(T["strand"] == "+", (T["start"] - T["gs"]) / T["glen"], (T["ge"] - T["end"]) / T["glen"])
full = T[(T.biotype == "protein_coding") & ~T.any_NF].gene.unique()
frag = T[(T.biotype == "protein_coding") & T.start_NF & (T.rel5 > 0.5) & (T.glen > 50000) & T.gene.isin(full)]
print("eligible null fragments:", len(frag), "genes:", frag.gene.nunique())
print(T[T.transcript.isin(TARGET)][["transcript", "biotype", "start_NF", "rel5", "glen"]].to_string())
tx2g = T.set_index("transcript").gene

# metadata + counts
with gzip.open(f"{D}/GSE358479/GSE358479_series_matrix.txt.gz", "rt") as fh:
    t = [l for l in fh if l.startswith("!Sample_title")][0]
titles = [x.strip('"\n') for x in t.split("\t")[1:]]
md = pd.DataFrame([x.split("_") for x in titles], columns=["mice", "id", "tissue", "sex", "diet", "state"])
md.index = md.id.str.replace("ID", ""); md = md[["sex", "diet", "state"]]
X = pd.read_excel(f"{D}/GSE358479/GSE358479_Results_matrix.xlsx", sheet_name="Transcripts").set_index("transcript_id")
X.index = X.index.astype(str).str.split(".").str[0]; X.columns = X.columns.astype(str)
md = md.loc[[c for c in X.columns if c in md.index]]
X = X[md.index].apply(pd.to_numeric, errors="coerce").fillna(0)
X = X[X.index.isin(tx2g.index)]
gene_tot = X.groupby(tx2g.reindex(X.index).values).sum()
cand = sorted(set(frag.transcript) | set(TARGET))
cand = [c for c in cand if c in X.index]
F = X.loc[cand] / gene_tot.loc[tx2g[cand]].values
gmean = gene_tot.loc[tx2g[cand]].mean(axis=1).values
keep = (gmean >= 100) & (X.loc[cand].mean(axis=1).values >= 10) & (F.mean(axis=1).values >= 0.02)
keep = keep | F.index.isin(list(TARGET))
F = F[keep].T  # samples x transcripts
print("transcripts tested:", F.shape[1])

# OLS for many transcripts at once
def tstat(Y, design, coef):
    Xd = design.values.astype(float); XtX = np.linalg.pinv(Xd.T @ Xd); B = XtX @ Xd.T @ Y
    R = Y - Xd @ B; df = Xd.shape[0] - Xd.shape[1]
    se = np.sqrt((R ** 2).sum(0) / df * XtX[coef, coef]); return B[coef] / se

def design(d, terms):
    dm = pd.DataFrame({"int": 1.0}, index=d.index)
    for k, ref in terms:
        dm[k] = (d[k] != ref).astype(float)
    return dm

contrasts = []
Y = F.values
contrasts.append(("HFD vs LFD (all; adj. sex, fasted/refed)", tstat(Y, design(md, [("diet", "LFD"), ("sex", md.sex.iloc[0]), ("state", md.state.iloc[0])]), 1)))
for s_ in sorted(md.sex.unique()):
    m = (md.sex == s_).values
    contrasts.append((f"HFD vs LFD, {s_} (n={m.sum()})", tstat(Y[m], design(md[m], [("diet", "LFD"), ("state", md.state.iloc[0])]), 1)))
st = sorted(md.state.unique())
contrasts.append((f"{st[0]} vs {st[1]} (all; adj. diet, sex)", tstat(Y, design(md, [("state", st[1]), ("diet", "LFD"), ("sex", md.sex.iloc[0])]), 1)))
for d_ in ["LFD", "HFD"]:
    m = (md.diet == d_).values
    contrasts.append((f"{st[0]} vs {st[1]}, {d_} (n={m.sum()})", tstat(Y[m], design(md[m], [("state", st[1]), ("sex", md.sex.iloc[0])]), 1)))

rows = []
for lab, tv in contrasts:
    s = pd.Series(tv, index=F.columns)
    null = s.drop([c for c in TARGET if c in s.index]).dropna()
    for c, nm in TARGET.items():
        if c in s.index:
            rows.append(dict(contrast=lab, isoform=nm, t=s[c], null_n=len(null), null_median=null.median(),
                             pct=(null < s[c]).mean(), mean_frac=F[c].mean()))
pd.concat([pd.DataFrame({"contrast": lab, "transcript": F.columns, "t": tv}) for lab, tv in contrasts]).to_csv(
    out.replace(".tsv", "_all_t.tsv"), sep="\t", index=False)  # null + targets, for the journal figure (script 22)
R = pd.DataFrame(rows)
R.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# figure (same layout as fig4)
fig, ax = plt.subplots(figsize=(8.4, 4.6))
labs = [c[0] for c in contrasts]
data = [pd.Series(c[1], index=F.columns).drop(list(TARGET), errors="ignore").dropna().values for c in contrasts]
ax.boxplot(data, orientation="horizontal", widths=0.6, showfliers=False, patch_artist=True,
           boxprops=dict(facecolor="#dddddd", color="#888888"), medianprops=dict(color="#888888"),
           whiskerprops=dict(color="#888888"), capprops=dict(color="#888888"), whis=(2.5, 97.5))
for i, (lab, tv) in enumerate(contrasts, start=1):
    s = pd.Series(tv, index=F.columns)
    if "ENSMUST00000198139" in s: ax.scatter(s["ENSMUST00000198139"], i, marker="D", s=46, color="#c0392b", zorder=3, label="Adgrl2-209" if i == 1 else None)
    if "ENSMUST00000124117" in s: ax.scatter(s["ENSMUST00000124117"], i, marker="o", s=46, color="#1f77b4", zorder=3, label="Adgrl3-219" if i == 1 else None)
ax.set_yticks(range(1, len(labs) + 1)); ax.set_yticklabels(labs, fontsize=8); ax.invert_yaxis()
ax.axvline(0, color="black", lw=0.6)
ax.set_xlabel("diet / feeding-state effect on fragment fraction (t; whiskers 2.5–97.5%)")
ax.set_title(f"Mouse hypothalamus (GSE358479, n={len(md)}): short Adgrl isoforms vs {F.shape[1]-2} matched 3'-fragment transcripts", fontsize=9)
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout(); fig.savefig(png, dpi=200)
print("saved", png)

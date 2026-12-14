"""Short-isoform (7TM/C-tail-region) signal for ADGRL2 and ADGRL3 in human obesity RNA-seq, from Snaptron junction counts.

ADGRL3-201 (GAIN + 7TM + C-tail) has the same architecture as ADGRL2-212: it starts 10 bp inside a full-length exon
(61895741 vs 61895731), so its index is built the same way. Its one annotated-unique junction (61909746-61934839) skips a
39-bp exon (61912719-61912757) included by almost all full-length models; that skip PSI is reported as a 201-type marker.
For ADGRL2 the marker is inclusion of the 18-bp C-tail micro-exon (not short-specific; full-length models carry it too).

No junction is unique to the short ADGRL2 isoform (ADGRL2-212 starts inside an exon shared with full length, and its
18-bp micro-exon also occurs in full-length models), so the signal is the excess of C-terminal over N-terminal junction
reads:  index = log2(mean count of the 7 C-terminal 212 junctions / mean count of upstream (ECD) junctions).
Generic 3' bias (degradation, library) moves the same index for every long gene, so each contrast is compared with
the same index computed for ~40 long control genes (last third vs first two thirds of their junctions).

Studies (Snaptron compilation srav3h, hg38):
  SRP101294 adipose before vs after 8-wk low-calorie diet (paired)      SRP053101 adipose before vs after bariatric surgery
  SRP037778 omental adipose obese vs lean                                 SRP122528 adipose pre vs post weight loss (paired)
  SRP100603 iPSC hypothalamic neurons obese vs control
SRP101294 baseline (CID1) samples have almost no junction reads in Snaptron, so that contrast drops out.
Usage: python scripts/18_snaptron_obesity_short_index.py <workdir> <out_tsv>
"""
import sys, os, csv, re, io, urllib.parse, urllib.request, json, time
import numpy as np, pandas as pd
from scipy import stats

work, out = sys.argv[1:3]
csv.field_size_limit(10 ** 9)
API = "https://snaptron.cs.jhu.edu/srav3h"
STUDIES = {"SRP101294": "time", "SRP053101": "time", "SRP037778": "grouping", "SRP122528": "timepoint", "SRP100603": "disease state"}
TITLE_Q = ["weight loss", "obese", "bariatric", "obesity"]
C_INTRONS = [(81979961, 81980794), (81980840, 81981807), (81981977, 81984582), (81984712, 81985258),
             (81985356, 81986900), (81987030, 81987868), (81987887, 81990390)]  # ADGRL2-212 introns (hg38)
C_ALT = [(81979961, 81981807), (81987030, 81990390)]  # cassette-skipping / micro-exon-skipping versions (also C-terminal)
SHORT_START = 81979869  # 5' end of the exon shared by 212 and full length
CONTROLS = ["PPARG", "INSR", "PDE3B", "ACACA", "ACSL1", "LPIN1", "EBF1", "SORBS1", "MAST4", "PRKAG2", "DLC1", "AKAP13",
            "ZBTB16", "SVIL", "ITPR2", "MAGI1", "PTPRB", "ADGRF5", "NFIA", "NFIB", "FOXO1", "TCF4", "PBX1", "AKT3",
            "ARHGAP26", "CHD9", "DOCK1", "EXT1", "FTO", "GPHN", "LPP", "MACF1", "NEDD4L", "PDE4D", "PRKG1", "RBMS3",
            "SASH1", "TNS1", "UTRN", "ZFHX3", "PTPRG", "ADGRL1"]


def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=300).read().decode()
        except Exception:
            time.sleep(5 * (i + 1))
    raise RuntimeError(url)


# ---- sample metadata
meta_f = f"{work}/samples_meta.tsv"
if not os.path.exists(meta_f):
    rows = {}
    for q in TITLE_Q:
        txt = get(f"{API}/samples?sfilter=study_title:{urllib.parse.quote(q)}")
        r = csv.reader(io.StringIO(txt), delimiter="\t"); h = next(r)
        for row in r:
            if len(row) < 30: continue
            d = dict(zip(h, row))
            if d["study_acc"] in STUDIES: rows[d["rail_id"]] = d
    M = pd.DataFrame(rows.values())[["rail_id", "run_acc", "study_acc", "sample_title", "sample_name", "sample_attributes"]]
    M.to_csv(meta_f, sep="\t", index=False)
M = pd.read_csv(meta_f, sep="\t", dtype=str).fillna("")
att = M.sample_attributes.apply(lambda s: dict(kv.split(";;", 1) for kv in s.split("|") if ";;" in kv))
M["group"] = [a.get(STUDIES[s], "") for a, s in zip(att, M.study_acc)]
M["subject"] = [a.get("subject id", "") for a in att]
M["cell"] = [a.get("cell type", "") for a in att]
M = M[~((M.study_acc == "SRP100603") & (M.cell != "Hypothalamus neuron"))]
M["group"] = M.group.str.replace(r"^(CID[12]).*", r"\1", regex=True)
M = M[M.group.isin(["CID1", "CID2", "T0", "T3", "Lean", "Obese", "PreWL", "PostWL", "Control"])]
M["pair"] = np.where(M.study_acc == "SRP053101", M.sample_title.str.split("_").str[0],
                     np.where(M.study_acc == "SRP122528", M.subject, ""))
sids = ",".join(M.rail_id)
RUNS = M.copy()  # several runs per GSM are technical replicates: counts are summed per GSM
M = M.drop_duplicates("sample_name").reset_index(drop=True)


# ---- junction counts per gene
def junctions(region):
    f = f"{work}/jx_{region.replace(':', '_')}.tsv"
    if not os.path.exists(f):
        open(f, "w").write(get(f"{API}/snaptron?regions={region}&sids={sids}"))
    J = []
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 13 or p[0].startswith("DataSource"): continue
        if p[7] == "0": continue  # annotated junctions only
        cnt = {int(a): int(b) for a, b in (x.split(":") for x in p[12].strip(",").split(",") if x)}
        J.append(dict(chrom=p[2], start=int(p[3]), end=int(p[4]), strand=p[6], counts=cnt))
    return J


def matrix(J):
    rid = RUNS.rail_id.astype(int).values
    X = pd.DataFrame([[j["counts"].get(r, 0) for r in rid] for j in J], columns=RUNS.sample_name.values, dtype=float)
    return X.T.groupby(level=0).sum().T.reindex(columns=M.sample_name).values


def region_index(J, five, three):
    X = matrix(J)
    tot = X.sum(1)
    keep = tot >= 0.10 * tot.max()  # well-used junctions only
    f_ = [i for i in np.where(keep)[0] if five[i]]; t_ = [i for i in np.where(keep)[0] if three[i]]
    if len(f_) < 2 or len(t_) < 2: return None
    return np.log2((X[t_].mean(0) + 0.5) / (X[f_].mean(0) + 0.5)), X[f_].mean(0), X[t_].mean(0)


GENES = {
    "ADGRL2": dict(region="chr1:81300000-81995000", c=C_INTRONS, alt=C_ALT, start=SHORT_START,
                   inc=C_INTRONS[5:], skip=[C_ALT[1]], marker="micro-exon inclusion PSI"),
    "ADGRL3": dict(region="chr4:61200112-62078335",
                   c=[(61895835, 61909559), (61909746, 61912718), (61912758, 61934839), (61935024, 61935922),
                      (61936046, 61946913), (61947123, 61948099), (61948277, 61979562), (61979773, 61983382),
                      (61983604, 61996290), (61996358, 61998173), (61998266, 62031441), (62031611, 62037730),
                      (62037857, 62044452), (62044550, 62070108)],
                   alt=[(61909746, 61934839)], start=61895731,
                   inc=[(61909746, 61912718), (61912758, 61934839)], skip=[(61909746, 61934839)], marker="39-bp exon skip PSI (201-type)"),
}
idx, cov, psi = {}, {}, {}
for gene, G in GENES.items():
    J = [j for j in junctions(G["region"]) if j["strand"] == "+"]
    three = [(j["start"], j["end"]) in G["c"] for j in J]
    five = [j["end"] < G["start"] and not (j["start"], j["end"]) in G["alt"] for j in J]
    r = region_index(J, five, three)
    idx[gene], cov[gene] = r[0], r[1] + r[2]
    inc = matrix([j for j in J if (j["start"], j["end"]) in G["inc"]]).mean(0)
    sk = matrix([j for j in J if (j["start"], j["end"]) in G["skip"]]).sum(0)
    psi[gene] = (inc if gene == "ADGRL2" else sk) / (inc + sk + 1e-9)
    psi[gene][(inc + sk) < 5] = np.nan
for g in CONTROLS:
    Jg = junctions(g)
    if not Jg: continue
    st = max(set(j["strand"] for j in Jg), key=[j["strand"] for j in Jg].count)
    Jg = sorted([j for j in Jg if j["strand"] == st], key=lambda j: j["start"] * (1 if st == "+" else -1))
    n = len(Jg)
    if n < 9: continue
    rr = region_index(Jg, [i < 2 * n // 3 for i in range(n)], [i >= 2 * n // 3 for i in range(n)])
    if rr is not None: idx[g] = rr[0]
I = pd.DataFrame(idx, index=M.sample_name.values)
I.to_csv(f"{work}/short_index_per_sample.tsv", sep="\t")
pd.DataFrame(cov, index=M.sample_name.values).to_csv(f"{work}/short_index_coverage.tsv", sep="\t")

# ---- contrasts
contr = {"SRP053101": ("T0", "T3", "after vs before bariatric surgery"),
         "SRP037778": ("Lean", "Obese", "obese vs lean (omental)"),
         "SRP122528": ("PreWL", "PostWL", "after vs before weight loss"),
         "SRP100603": ("Control", "Obese", "obese vs control iPSC hypothalamic neurons")}
ctrl_all = [g for g in I.columns if g not in GENES]
res = []
for gene in GENES:
    ok = cov[gene] >= 5  # junction coverage on the gene
    for st, (a, b, lab) in contr.items():
        m = M[(M.study_acc == st) & ok]
        A, B = m[m.group == a].sample_name, m[m.group == b].sample_name
        if len(A) < 2 or len(B) < 2:
            res.append(dict(gene=gene, study=st, contrast=lab, n_a=len(A), n_b=len(B))); continue
        Ig = I.loc[m.sample_name]
        t = {g: stats.ttest_ind(Ig.loc[B, g].dropna(), Ig.loc[A, g].dropna()) for g in [gene] + ctrl_all}
        ctrl = [g for g in ctrl_all if np.isfinite(t[g].statistic)]
        ctrl_t = np.array([t[g].statistic for g in ctrl])
        adj = Ig[gene] - Ig[ctrl].median(axis=1)
        ta = stats.ttest_ind(adj.loc[B], adj.loc[A])
        mi = pd.Series(psi[gene], index=M.sample_name.values).loc[m.sample_name]
        tm = stats.ttest_ind(mi.loc[B].dropna(), mi.loc[A].dropna()) if mi.notna().sum() > 4 else None
        pp = np.nan
        if (m.pair != "").all():
            P = pd.DataFrame({"pair": m.pair.values, "g": m.group.values, "v": adj.values}).groupby(["pair", "g"]).v.mean().unstack().dropna()
            if len(P) > 3: pp = stats.ttest_rel(P[b], P[a]).pvalue
        res.append(dict(gene=gene, study=st, contrast=lab, n_a=len(A), n_b=len(B), index_a=Ig.loc[A, gene].mean(),
                        delta=Ig.loc[B, gene].mean() - Ig.loc[A, gene].mean(), t=t[gene].statistic, p=t[gene].pvalue,
                        ctrl_median_t=np.median(ctrl_t), t_pct_vs_ctrl=(ctrl_t < t[gene].statistic).mean(), n_ctrl=len(ctrl),
                        adj_delta=adj.loc[B].mean() - adj.loc[A].mean(), adj_p=ta.pvalue, adj_p_paired=pp,
                        marker=GENES[gene]["marker"], marker_a=mi.loc[A].mean(), marker_b=mi.loc[B].mean(),
                        marker_p=tm.pvalue if tm is not None else np.nan,
                        junction_reads_median=np.median(cov[gene][np.isin(M.sample_name, m.sample_name)])))
R = pd.DataFrame(res)
R.to_csv(out, sep="\t", index=False)
pd.set_option("display.width", 250)
print(R.drop(columns=["marker"]).to_string(index=False, float_format=lambda x: f"{x:.3g}"))

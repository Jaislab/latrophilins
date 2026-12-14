"""GTEx v9 long-read (ONT) check of ADGRL2-212 / ADGRL3-201-like short isoforms.
(1) GENCODE-v26 long-read counts per ADGRL2/3 transcript, by tissue.
(2) FLAIR (TSS-filtered) transcripts of ADGRL2/3: start position, #exons, counts by tissue; flags those whose
    5' end lies in the 3' part of the gene (where 212/201 begin).
Usage: python scripts/10_longread_check.py <data_dir> <annotation.tsv> <out_dir>"""
import sys, gzip, re
import pandas as pd
D, annf, out = sys.argv[1:4]
sa = pd.read_csv(f"{D}/gtex/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", usecols=["SAMPID", "SMTSD"], low_memory=False)
key = sa.SAMPID.str.replace(r"-SM-.*", "", regex=True); tmap = dict(zip(key, sa.SMTSD))
def tissue(c):
    k = re.sub(r"-SM-.*", "", c.split("_")[0]); return tmap.get(k, "K562/other" if c.startswith("K562") else "unknown")
ann = pd.read_csv(annf, sep="\t"); ann["t"] = ann.transcript.str[:15]; nm = ann.set_index("t").name
rows = []
q = pd.read_csv(f"{D}/gtex_lr/quantification_gencode.counts.txt.gz", sep="\t", index_col=0); q.index = q.index.str[:15]
T = {c: tissue(c) for c in q.columns}
tx = pd.read_csv(f"{D}/gtex/tx_tpm.tsv", sep="\t", usecols=[0, 1])
print(pd.Series(T).value_counts().to_string())
for g, lab in [("ENSG00000117114", "ADGRL2"), ("ENSG00000150471", "ADGRL3")]:
    ts = [t[:15] for t, gg in zip(tx.transcript_id, tx.gene_id) if gg.startswith(g) and t[:15] in q.index]
    sub = q.loc[ts].T.groupby(pd.Series(T)).sum().T; sub.index = [nm.get(t, t) for t in ts]
    sub = sub.loc[sub.sum(axis=1) > 0]; print(f"\n{lab} GENCODE-v26 long-read counts:\n", sub.to_string())
    sub.assign(gene=lab).to_csv(f"{out}/longread_gencode_{lab}.tsv", sep="\t")
# FLAIR
fl = []
with gzip.open(f"{D}/gtex_lr/flair_filter_transcripts.gtf.gz", "rt") as fh:
    for l in fh:
        f = l.split("\t")
        if len(f) > 8 and ("ENSG00000117114" in f[8] or "ENSG00000150471" in f[8]):
            tid = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); gg = "ADGRL2" if "ENSG00000117114" in f[8] else "ADGRL3"
            if f[2] == "transcript": fl.append(dict(gene=gg, tid=tid, start=int(f[3]), end=int(f[4]), strand=f[6], exons=0))
            elif f[2] == "exon": fl[-1]["exons"] += 1 if fl and fl[-1]["tid"] == tid else 0
F = pd.DataFrame(fl)
qf = pd.read_csv(f"{D}/gtex_lr/quantification_flair_filter.counts.txt.gz", sep="\t", index_col=0)
qf.index = qf.index.str.split("_").str[0]; qf = qf.groupby(level=0).sum()
TF = {c: tissue(c) for c in qf.columns}
F["key"] = F.tid.str.split("_").str[0]
cnt = qf.reindex(F.key).fillna(0); cnt.index = F.index
byt = cnt.T.groupby(pd.Series(TF)).sum().T
F = pd.concat([F, byt], axis=1); F["total"] = byt.sum(1)
# gene spans (+ strand both): ADGRL2 chr1:81.30-81.99 Mb ; ADGRL3 chr4:61.20-62.07 Mb (GRCh38)
span = {"ADGRL2": (81306133, 81993940), "ADGRL3": (61201283, 62078335)}
F["rel5"] = [(s - span[g][0]) / (span[g][1] - span[g][0]) for g, s in zip(F.gene, F.start)]
F["short_3prime_start"] = F.rel5 > 0.5
F.sort_values(["gene", "start"]).to_csv(f"{out}/longread_flair_ADGRL2_3.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("\nFLAIR transcripts (TSS-filtered):\n", F.sort_values(["gene", "start"]).drop(columns=["key"]).to_string())

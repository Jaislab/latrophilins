"""Classify GSE233836 Adgrl2 long reads (from script 15) by 5' extent and 209-diagnostic exons; compare 6 vs 24 mo.

Adgrl2 is on the minus strand (GRCm39), so a read's 5' end is its maximum genomic coordinate.
Landmarks (Ensembl mouse):
  E_A   148534113-148534204  exon shared by full-length and Adgrl2-209 (209 starts in it at 148534184)
  E_up  148539498-148539564  next exon upstream (full-length only)
  CAS   148533177-148533221  45-bp cassette (209 + several full-length models)
  MICRO 148526087-148526104  18-bp micro-exon (Adgrl2-209 only)
  CDS3  148523564            start of the last exon (3' UTR + C-tail end); reads with all blocks <= this are 3'-only
Usage: python scripts/16_gse233836_classify.py <exons.json> <out_prefix> hits_*.tsv
"""
import sys, json
import pandas as pd
from scipy.stats import fisher_exact

exj, outp, files = sys.argv[1], sys.argv[2], sys.argv[3:]
ex = json.load(open(exj))
union = sorted({tuple(e) for v in ex.values() for e in v})
YOUNG = {f"SRR247816{i}" for i in (15, 16, 17, 18)}  # GSM7437649-52 (6 mo); SRR24781611-14 = GSM7437653-56 (24 mo)
E_A, E_UP, CAS, MICRO, LAST_EXON_START = (148534113, 148534204), (148539498, 148539564), (148533177, 148533221), (148526087, 148526104), 148523564


def ov(b, e):
    return max(0, min(b[1], e[1]) - max(b[0], e[0]) + 1)


rows = []
for f in files:
    d = pd.read_csv(f, sep="\t")
    for r in d.itertuples():
        blocks = [tuple(map(int, x.split("-"))) for x in r.blocks.split(";")]
        exonic = sum(ov(b, e) for b in blocks for e in union)
        if exonic < 50:  # ONT cDNA reads map in either orientation; keep any read with >=50 bp on Adgrl2 exons
            continue
        five = max(b[1] for b in blocks)
        rows.append(dict(run=r.run, read=r.read, read_len=r.read_len, strand=r.strand, exonic_bp=exonic, five_prime=five,
                         n_blocks=len(blocks),
                         three_only=five <= LAST_EXON_START + 50,
                         reaches_EA=any(ov(b, E_A) > 10 for b in blocks),
                         reaches_up=any(b[1] >= E_UP[0] for b in blocks),
                         micro=any(ov(b, MICRO) >= 12 for b in blocks),
                         cas=any(ov(b, CAS) >= 30 for b in blocks),
                         spans_cas_region=min(b[0] for b in blocks) <= 148532169 and five >= E_A[0],
                         blocks=r.blocks))
R = pd.DataFrame(rows).drop_duplicates(["run", "read"])
R["age"] = R.run.map(lambda s: "6mo" if s in YOUNG else "24mo")
R["ends_in_EA"] = R.reaches_EA & ~R.reaches_up
R.to_csv(f"{outp}_reads.tsv", sep="\t", index=False)

cols = ["three_only", "reaches_EA", "ends_in_EA", "reaches_up", "micro", "cas", "spans_cas_region"]
per_run = R.groupby(["age", "run"]).agg(n=("read", "size"), **{c: (c, "sum") for c in cols}).reset_index()
per_age = R.groupby("age").agg(n=("read", "size"), **{c: (c, "sum") for c in cols})
per_run.to_csv(f"{outp}_per_run.tsv", sep="\t", index=False)
print(per_run.to_string(index=False)); print(per_age.to_string())

# 7TM-region reads that reach the shared exon E_A: does the read stop there (209-like 5' end) or continue upstream?
a = per_age.reindex(["6mo", "24mo"]).fillna(0).astype(int)
tab = [[a.loc[g, "ends_in_EA"], a.loc[g, "reaches_up"]] for g in a.index]
print("ends in E_A vs continues upstream (6mo, 24mo):", tab, "Fisher p=%.3g" % fisher_exact(tab)[1])

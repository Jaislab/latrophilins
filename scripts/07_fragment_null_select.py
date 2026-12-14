"""Pick a matched null set of 3'-fragment transcripts (Ensembl 88 = GENCODE v26) for the ADGRL2-212 test.
Fragments: protein_coding transcripts tagged cds_start_NF whose 5' end lies in the 3' half of a gene >50 kb
that also has a complete (no *_NF tag) protein_coding transcript. Writes gene list and transcript table.
Usage: python scripts/07_fragment_null_select.py <ens88.gtf.gz> <out_dir> [n_genes]"""
import sys, gzip, re, random
import pandas as pd
gtf, out = sys.argv[1], sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
genes, tx = {}, []
with gzip.open(gtf, "rt") as fh:
    for l in fh:
        if l.startswith("#"): continue
        f = l.split("\t")
        if f[2] == "gene" and 'gene_biotype "protein_coding"' in f[8]:
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1); genes[gid] = (int(f[3]), int(f[4]), f[6])
        elif f[2] == "transcript":
            a = f[8]; gid = re.search(r'gene_id "([^"]+)"', a).group(1)
            tags = re.findall(r'tag "([^"]+)"', a)
            tx.append(dict(gene=gid, transcript=re.search(r'transcript_id "([^"]+)"', a).group(1),
                           biotype=re.search(r'transcript_biotype "([^"]+)"', a).group(1), start=int(f[3]), end=int(f[4]),
                           strand=f[6], start_NF="cds_start_NF" in tags or "mRNA_start_NF" in tags,
                           any_NF=any(t.endswith("_NF") for t in tags)))
T = pd.DataFrame(tx); T = T[T.gene.isin(genes)]
G = pd.DataFrame(genes, index=["gs", "ge", "gstrand"]).T
T = T.join(G, on="gene"); T["glen"] = T["ge"] - T["gs"]
T["tx5"] = T["start"].where(T.strand == "+", T["end"])
T["rel5"] = ((T["tx5"] - T["gs"]) / T["glen"]).where(T.strand == "+", (T["ge"] - T["tx5"]) / T["glen"])
frag = T[(T.biotype == "protein_coding") & T.start_NF & (T.rel5 > 0.5) & (T.glen > 50000)]
full = T[(T.biotype == "protein_coding") & ~T.any_NF].gene.unique()
frag = frag[frag.gene.isin(full)]
print("eligible fragment transcripts:", len(frag), "genes:", frag.gene.nunique())
print("ADGRL2-212 eligible:", "ENST00000402328" in set(frag.transcript), "ADGRL3-201:", "ENST00000502815" in set(frag.transcript))
random.seed(1)
gs = sorted(frag.gene.unique()); gs = random.sample(gs, min(N, len(gs)))
gs = sorted(set(gs) | {"ENSG00000117114", "ENSG00000150471", "ENSG00000072071"})
open(f"{out}/null_genes.txt", "w").write("|".join(gs))
T[T.gene.isin(gs)][["gene", "transcript", "biotype", "start_NF", "any_NF", "rel5", "glen"]].assign(
    is_fragment=lambda d: d.transcript.isin(frag.transcript)).to_csv(f"{out}/null_transcripts.tsv", sep="\t", index=False)

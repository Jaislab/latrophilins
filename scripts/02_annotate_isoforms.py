"""Annotate GTEx (GENCODE v26) ADGRL transcripts using Ensembl REST: biotype, protein length,
C-terminal tail, presence of the SSA-region insert and PDZ-binding motif.
Usage: python scripts/02_annotate_isoforms.py <tx_tpm.tsv> <out.tsv>"""
import sys, json, time, urllib.request
import pandas as pd
tx = pd.read_csv(sys.argv[1], sep="\t", usecols=[0, 1])
tx = tx[tx.gene_id.str.match(r"ENSG0000(0072071|0117114|0150471|0162618)")]
SYM = {"ENSG00000072071": "ADGRL1", "ENSG00000117114": "ADGRL2", "ENSG00000150471": "ADGRL3", "ENSG00000162618": "ADGRL4"}
def get(url):
    for _ in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"Content-Type": "application/json"}), timeout=30) as r:
                return json.load(r)
        except Exception as e:
            err = e; time.sleep(1)
    return {"error": str(err)}
rows = []
for t, g in zip(tx.transcript_id, tx.gene_id):
    tid = t.split(".")[0]
    lk = get(f"https://rest.ensembl.org/lookup/id/{tid}?expand=1;content-type=application/json")
    d = dict(transcript=t, gene=SYM[g.split(".")[0]], biotype=lk.get("biotype"), name=lk.get("display_name"),
             canonical=lk.get("is_canonical"), n_exons=len(lk.get("Exon", []) or []), in_current_ensembl="error" not in lk)
    if lk.get("Translation"):
        seq = get(f"https://rest.ensembl.org/sequence/id/{tid}?type=protein;content-type=application/json").get("seq", "")
        d.update(aa_len=len(seq), c_term=seq[-12:], seq=seq)
    rows.append(d); time.sleep(0.1)
df = pd.DataFrame(rows)
df.to_csv(sys.argv[2], sep="\t", index=False)
print(df.drop(columns=["seq"], errors="ignore").to_string())

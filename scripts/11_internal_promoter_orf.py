"""What protein would a transcript from the CAGE-supported internal ADGRL2 promoter (p8/p9@ADGRL2, chr1:81943349/81943396)
encode? Map the TSS onto ADGRL2-205 cDNA and find the first downstream ATG in the reference frame.
Usage: python scripts/11_internal_promoter_orf.py"""
import json, urllib.request
def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"Content-Type": "application/json"}), timeout=60))
T = "ENST00000370717"
lk = get(f"https://rest.ensembl.org/lookup/id/{T}?expand=1;content-type=application/json")
ex = sorted(lk["Exon"], key=lambda e: e["start"])
cdna = get(f"https://rest.ensembl.org/sequence/id/{T}?type=cdna;content-type=application/json")["seq"]
cds = get(f"https://rest.ensembl.org/sequence/id/{T}?type=cds;content-type=application/json")["seq"]
prot = get(f"https://rest.ensembl.org/sequence/id/{T}?type=protein;content-type=application/json")["seq"]
cds0 = cdna.find(cds)
def g2c(pos):  # genomic (+ strand) -> cDNA index
    off = 0
    for e in ex:
        if e["start"] <= pos <= e["end"]: return off + pos - e["start"]
        off += e["end"] - e["start"] + 1
for name, tss in [("p9@ADGRL2", 81943349), ("p8@ADGRL2", 81943396)]:
    c = g2c(tss)
    # first ATG downstream in the reference reading frame
    i = c + ((cds0 - c) % 3)
    while cdna[i:i + 3] != "ATG": i += 3
    aa = (i - cds0) // 3 + 1
    print(f"{name}: TSS genomic {tss} -> cDNA {c}; first in-frame ATG -> Met{aa} of {len(prot)} aa; "
          f"protein = residues {aa}-{len(prot)} ({len(prot)-aa+1} aa); starts '{prot[aa-1:aa+14]}'")
    # any upstream out-of-frame ATG (uORF) between TSS and in-frame ATG
    first_any = cdna.find("ATG", c)
    print(f"   first ATG of any frame at cDNA {first_any} ({'in frame' if (first_any-cds0)%3==0 else 'out of frame -> uORF'})")
print("UniProt O95490 domains: lectin 41-130, OLF 135-394, GAIN 659-837, 7TM 852-1083 (canonical numbering)")

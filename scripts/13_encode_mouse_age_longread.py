"""ENCODE4 mouse cortex/hippocampus PacBio (Mortazavi lab, B6CastF1) at PND10/14, 2 mo, 18-20 mo:
per library, split Adgrl1-3 reads into full-length (>= FL_EXONS exons) vs short 3' (multi-exon, <= SHORT_EXONS exons,
ending at the gene's 3' end: ISM-Suffix or <= SHORT_EXONS exons), and compare with each library's genome-wide
ISM-Suffix read fraction (degradation / 5'-truncation index).
Usage: python scripts/13_encode_mouse_age_longread.py <encode_dir> <out_dir>"""
import sys, glob, os
import pandas as pd, numpy as np
D, out = sys.argv[1:3]
AGE = {"ENCSR038FOD": "PND10", "ENCSR026WRM": "PND14", "ENCSR146ZFC": "PND14", "ENCSR631KNS": "PND14", "ENCSR791JQO": "PND14",
       "ENCSR972DID": "2mo", "ENCSR909NPF": "2mo", "ENCSR862DMK": "2mo", "ENCSR861RCH": "2mo",
       "ENCSR472CHU": "18-20mo", "ENCSR152PAT": "18-20mo", "ENCSR550KPM": "18-20mo", "ENCSR628IMW": "18-20mo"}
FL = {"Adgrl1": 20, "Adgrl2": 20, "Adgrl3": 20}; SHORT = 8
files = pd.read_csv(f"{D}/files.tsv", sep="\t", header=None, names=["exp", "tissue", "a", "s", "acc", "type", "asm", "ann", "size", "href"])
files = files[files.type == "transcript quantifications"]
rows = []
for _, f in files.iterrows():
    q = pd.read_csv(f"{D}/{f.acc}.tsv", sep="\t")
    c = q.columns[-1]; q = q[q[c] > 0]
    tot = q[c].sum(); suffix = q.loc[q.ISM_subtype == "Suffix", c].sum()
    pc = q[q.n_exons > 1]
    r = dict(exp=f.exp, file=f.acc, tissue="cortex" if "cortex" in f.tissue else "hippocampus", age=AGE[f.exp],
             total_reads=tot, genome_suffix_frac=suffix / tot)
    for g, flx in FL.items():
        s = q[q.annot_gene_name == g]
        full = s.loc[s.n_exons >= flx, c].sum()
        short = s.loc[(s.n_exons > 1) & (s.n_exons <= SHORT), c].sum()
        sufx = s.loc[s.ISM_subtype == "Suffix", c].sum()
        r.update({f"{g}_reads": s[c].sum(), f"{g}_full": full, f"{g}_short": short, f"{g}_suffix": sufx,
                  f"{g}_short_over_full": short / full if full else np.nan})
    rows.append(r)
R = pd.DataFrame(rows).sort_values(["tissue", "age"]); R.to_csv(f"{out}/encode_mouse_brain_longread_adgrl.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
cols = ["tissue", "age", "total_reads", "genome_suffix_frac"] + [f"Adgrl{i}_{k}" for i in (1, 2, 3) for k in ("reads", "full", "short", "short_over_full")]
print(R[cols].round(3).to_string(index=False))

"""GTEx-based genetic evidence linking ADGRL1-4 expression to BMI and adiposity (PhenomeXcan, Pividori et al. 2020).

GTEx individual BMI / weight are controlled access (dbGaP phs000424); the public subject file has only sex, age bracket and
Hardy scale. PhenomeXcan instead imputes GTEx v8 expression (MASHR models) into UK Biobank GWAS:
  S-PrediXcan z : direction-aware association of genetically predicted expression in one GTEx tissue with the trait
                  (z < 0: genotypes that lower expression go with higher trait value)
  S-MultiXcan p : joint test across all 49 tissues
  fastENLOC RCP : regional colocalisation probability of the gene's GTEx eQTL with the trait GWAS signal
Inputs (zenodo 3911190): smultixcan-mashr-pvalues.tsv.gz, fastenloc-torus-rcp.tsv.gz and per-tissue S-PrediXcan members
reduced to adiposity traits (cut_traits.py, streamed by byte range from spredixcan-mashr-zscores.tar).
Usage: python scripts/20_gtex_genetic_bmi.py <phenomexcan dir> <out dir>
"""
import sys, gzip, glob, os
import numpy as np, pandas as pd

D, out = sys.argv[1:3]
GENES = {"ENSG00000072071": "ADGRL1", "ENSG00000117114": "ADGRL2", "ENSG00000150471": "ADGRL3", "ENSG00000162618": "ADGRL4"}
TRAITS = {"21001_raw-Body_mass_index_BMI": "BMI", "21002_raw-Weight": "Weight", "23099_raw-Body_fat_percentage": "Body fat %",
          "23100_raw-Whole_body_fat_mass": "Fat mass", "48_raw-Waist_circumference": "Waist", "49_raw-Hip_circumference": "Hip",
          "23127_raw-Trunk_fat_percentage": "Trunk fat %", "23101_raw-Whole_body_fatfree_mass": "Fat-free mass",
          "E66-Diagnoses_main_ICD10_E66_Obesity": "Obesity (E66)", "E4_DM2-Type_2_diabetes": "Type 2 diabetes",
          "2443-Diabetes_diagnosed_by_doctor": "Diabetes (self-rep.)", "50_raw-Standing_height": "Height (control)"}


def read_cols(path, cols):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
    use = [h[0]] + [c for c in cols if c in h]
    df = pd.read_csv(path, sep="\t", usecols=use, index_col=0)
    df.index = df.index.astype(str).str.split(".").str[0]
    return df.apply(pd.to_numeric, errors="coerce")


rows = []
# S-MultiXcan and fastENLOC (genome-wide rank of each gene's p among all genes)
mx = read_cols(f"{D}/smultixcan-mashr-pvalues.tsv.gz", list(TRAITS))
fe = read_cols(f"{D}/fastenloc-torus-rcp.tsv.gz", list(TRAITS))
for tr, lab in TRAITS.items():
    if tr not in mx.columns: continue
    p = mx[tr].dropna(); rk = p.rank(pct=True)
    for e, g in GENES.items():
        rows.append(dict(source="S-MultiXcan (49 GTEx tissues)", tissue="all", trait=lab, gene=g,
                         z=np.nan, p=p.get(e, np.nan), genome_pct=1 - rk.get(e, np.nan) if e in rk else np.nan,
                         rcp=fe[tr].get(e, np.nan) if tr in fe.columns else np.nan))
# S-PrediXcan per tissue
from scipy.stats import norm
for f in sorted(glob.glob(f"{D}/spredixcan-*.sel.tsv")):
    tis = os.path.basename(f).replace("spredixcan-", "").replace(".sel.tsv", "")
    z = read_cols(f, [t.replace("-", "_") for t in TRAITS])  # S-PrediXcan files use "_" in trait names
    for tr, lab in TRAITS.items():
        tr = tr.replace("-", "_")
        if tr not in z.columns: continue
        zz = z[tr].dropna(); rk = zz.abs().rank(pct=True)
        for e, g in GENES.items():
            if e not in zz.index: continue
            rows.append(dict(source="S-PrediXcan", tissue=tis, trait=lab, gene=g, z=zz[e], p=2 * norm.sf(abs(zz[e])),
                             genome_pct=1 - rk[e], rcp=np.nan, n_genes_tissue=len(zz)))
R = pd.DataFrame(rows)
R.to_csv(f"{out}/gtex_genetic_bmi_phenomexcan.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(R[R.gene.isin(["ADGRL2", "ADGRL3"])].to_string(index=False, float_format=lambda x: f"{x:.3g}"))

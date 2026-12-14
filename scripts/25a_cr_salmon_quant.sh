#!/bin/bash
# Transcript quantification for the CR / DR / fasting datasets used by scripts/25_cr_fragment_null.py.
# Needs: sratoolkit 3.x (fastq-dump) and salmon 1.10. Writes <dir>/samples_all.tsv (GEO characteristics + SRA runinfo).
# GSE200820 runs are used in full; GSE69952, GSE227689 and GSE289833 runs are subsampled to the first 8M spots.
# Usage: bash scripts/25a_cr_salmon_quant.sh <dir> <sratoolkit bin> <salmon binary>
D=$1; T=$2; S=$3; cd "$D"; mkdir -p ref quant tmp
if [ ! -d ref/salmon_idx ]; then
  for f in cdna/Mus_musculus.GRCm39.cdna.all.fa.gz ncrna/Mus_musculus.GRCm39.ncrna.fa.gz; do
    curl -s https://ftp.ensembl.org/pub/release-114/fasta/mus_musculus/$f; done > ref/tx.fa.gz
  $S index -t ref/tx.fa.gz -i ref/salmon_idx -k 25 -p 4
fi
if [ ! -f samples_all.tsv ]; then  # GEO characteristics + SRA runinfo
  declare -A PRJ=([GSE200820]=PRJNA826867 [GSE227689]=PRJNA946653 [GSE289833]=PRJNA1225160 [GSE69952]=SRP059596)
  for g in "${!PRJ[@]}"; do p=${g:0:$((${#g}-3))}nnn
    f=$(curl -s https://ftp.ncbi.nlm.nih.gov/geo/series/$p/$g/matrix/ | grep -oE "${g}[^\"<]*series_matrix.txt.gz" | head -1)
    curl -s -o ${g}_matrix.txt.gz https://ftp.ncbi.nlm.nih.gov/geo/series/$p/$g/matrix/$f
    curl -s "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=${PRJ[$g]}" > runinfo_$g.csv; done
  python3 - <<'PY'
import pandas as pd, gzip, csv
out = []
for g in ["GSE200820", "GSE227689", "GSE289833", "GSE69952"]:
    rows = {}
    for l in gzip.open(f"{g}_matrix.txt.gz", "rt"):
        if not l.startswith("!Sample_"): continue
        f = next(csv.reader([l.rstrip("\n")], delimiter="\t")); k = f[0][8:]
        for i, v in enumerate(f[1:]):
            if k == "characteristics_ch1" and ":" in v: rows.setdefault(i, {})[v.split(":")[0].strip()] = v.split(":", 1)[1].strip()
            elif k in ("title", "geo_accession"): rows.setdefault(i, {})[k] = v
    M = pd.DataFrame(rows.values()).merge(pd.read_csv(f"runinfo_{g}.csv")[["Run", "SampleName", "spots", "LibraryLayout"]],
                                          left_on="geo_accession", right_on="SampleName")
    out.append(M.assign(gse=g))
pd.concat(out).to_csv("samples_all.tsv", sep="\t", index=False)
PY
fi
one() {  # RUN GSE
  R=$1; [ -f quant/$R/quant.sf ] && return; mkdir -p tmp/$R
  XA="-X 8000000"; [ "$2" = "GSE200820" ] && XA=""
  $T/fastq-dump $XA --split-3 --skip-technical --defline-seq '@$si' --defline-qual '+' -O tmp/$R $R
  if [ -f tmp/$R/${R}_1.fastq ]; then IN="-1 tmp/$R/${R}_1.fastq -2 tmp/$R/${R}_2.fastq"; else IN="-r tmp/$R/$R.fastq"; fi
  $S quant -i ref/salmon_idx -l A $IN -p 2 --validateMappings -o quant/$R; rm -rf tmp/$R
}
export -f one; export T S
python3 - <<'PY' | xargs -P 3 -L 1 bash -c 'one "$0" "$1"'
import pandas as pd
A = pd.read_csv("samples_all.tsv", sep="\t"); d = A[(A.gse == "GSE227689") & (A["experiment group"] == "Dietary Intervention")]
P = pd.concat([A[A.gse == "GSE200820"], A[A.gse == "GSE289833"], A[A.gse == "GSE69952"],
               d[d.tissue.isin(["Hypothalamus", "Hippocampus (posterior)", "Motor cortex"])]])
print(P[["Run", "gse"]].to_csv(sep=" ", index=False, header=False), end="")
PY

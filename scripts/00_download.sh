#!/usr/bin/env bash
# Download public inputs into $1 (default ./data). GTEx files are stream-filtered to ADGRL1-4 + FLRT1-3 + TENM1-4.
set -euo pipefail
D=${1:-data}; mkdir -p "$D/gtex" "$D/gpl"; B=https://storage.googleapis.com/adult-gtex
G='ENSG00000072071|ENSG00000117114|ENSG00000150471|ENSG00000162618|ENSG00000126500|ENSG00000185070|ENSG00000125848|ENSG00000009694|ENSG00000145934|ENSG00000218336|ENSG00000149256'
(cd "$D/gtex" && curl -sO $B/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt \
  -O $B/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt)
curl -s $B/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz | zcat | awk "NR<=3 || \$1 ~ /^($G)\\./" > "$D/gtex/gene_tpm.tsv"
curl -s $B/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RSEMv1.3.0_transcript_tpm.gct.gz | zcat | awk "NR==3 || \$2 ~ /^($G)\\./" > "$D/gtex/tx_tpm.tsv"
touch "$D/gtex/tx.done"
dl(){ g=$1; f=$2; p=${g:0:$((${#g}-3))}nnn; mkdir -p "$D/$g"; (cd "$D/$g" && curl -sO "https://ftp.ncbi.nlm.nih.gov/geo/series/$p/$g/$3/$f"); }
dl GSE132040 GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz suppl
dl GSE132040 GSE132040_MACA_Bulk_metadata.csv.gz suppl
dl GSE212336 GSE212336_BulkSeq_Counttable.txt.gz suppl
dl GSE212336 GSE212336_series_matrix.txt.gz matrix
dl GSE25401 GSE25401_series_matrix.txt.gz matrix
dl GSE70353 GSE70353_series_matrix.txt.gz matrix
dl GSE358479 GSE358479_Results_matrix.xlsx suppl
dl GSE358479 GSE358479_series_matrix.txt.gz matrix

# Brain long-read (Iso-Seq / nanopore) datasets with age information

_Search: GEO, ENCODE portal, GTEx, PubMed, Dec 2026._ Goal: validate the full-length vs 7TM-region ADGRL2/ADGRL3 shift seen in GTEx short-read data (FINDINGS.md).

## Ranked shortlist

| # | Dataset | Species / region | Ages | Platform, n | Access | Fit |
|---|---------|------------------|------|-------------|--------|-----|
| 1 | **ENCODE4 (Mortazavi lab)**, e.g. ENCSR862DMK, ENCSR550KPM, ENCSR972DID, ENCSR472CHU | Mouse (B6CastF1) left cortex + hippocampus | PND10, PND14, **2 mo, 18–20 mo**; plus C57BL/6 at 6 and 8 mo | PacBio Sequel II; 2 libraries per sex per age (~0.5–1.2 M reads each) | Open; TALON quant TSV, GTF, BAM, FASTQ | **Best available age series.** Analysed below |
| 2 | **GSE233836** (PMID 38471806) | Mouse whole brain, male | 6 mo vs 24 mo | ONT MinION, 8 samples (+ Illumina GSE233835) | Open | Good young/old contrast; nanopore |
| 3 | Rehman et al., bioRxiv 2025, doi 10.1101/2025.06.05.658133 | Mouse cortex + hippocampus, single-cell | Young adult → very old | Nanopore single-cell | **No public accession found**; ask the authors | Most relevant on paper: ageing isoform shifts "primarily driven by TSS selection", cell-type resolved |
| 4 | PNAS (PMID 42301777) "gene length-biased rewiring in the aging transcriptome" | Mouse whole brain | 10 vs 74 weeks | Long-read component (accession not in GEO SuperSeries GSE282096, which is Illumina only) | Check SRA/paper | Reports more mono-exonic and intron-retention isoforms in aged brain: a background to control for |
| 5 | GSE346052 | Mouse anterior pituitary | Ageing series | PacBio Revio | Open | Neuroendocrine, not brain proper; relevant if the obesity/endocrine angle matters |
| 6 | **ENCODE4 human DLPFC (Rush/ROSMAP)**, e.g. ENCSR205QMF, ENCSR463IDK | Human DLPFC | 79–90+ y only | PacBio Sequel II (~10 donors); ONT direct RNA (4 donors) | Open | Aged only: no young comparison, but direct RNA is free of cDNA 5′ truncation |
| 7 | GSE332610 | Human hippocampus, AD vs control | 64–97 y; RIN 6.4–7.9 | PacBio Revio, 8 | Open | Narrow, old age range |
| 8 | GTEx v9 long-read (Glinos et al. 2022) | Human BA9 (6), putamen (6), cerebellar hemisphere (8), ACC, caudate | Adult brackets 20s–70s | ONT cDNA, 92 samples total (~22 brain) | Open (already used) | Few brain samples; 212's exact exon chain is essentially absent |
| 9 | Joglekar et al. 2024 Nat Neurosci | Mouse brain regions, single-cell; human hippocampus | P14 → P56 (adolescence) | Single-cell long-read | Open (per paper) | Development, not ageing |
| 10 | Patowary et al. 2024 Science | Human developing neocortex (germinal zone, cortical plate) | Prenatal | PacBio, bulk + single-cell | Per paper | Development baseline for the short isoform |
| 11 | Palmer et al. 2021 PNAS (Down syndrome) | Human PFC snRNA | Adult/aged DS vs controls | PacBio + Illumina | Per paper | Ageing-like DS brain; cell-type resolved |

There is still **no public human brain long-read series spanning young to old adults**. GTEx v9 comes closest but has few brain samples.

## First look: ENCODE4 mouse cortex/hippocampus, 2 mo vs 18–20 mo

Scripts 13–14; tables `encode_mouse_brain_longread_adgrl.tsv`, `encode_long_gene_short_full_null.tsv`.

Reads were classed as full-length (≥ 20 exons) or short 3′ (2–8 exons), then pooled across 4 libraries per age per tissue.

| | Adgrl2 short:full, 2 mo | 18–20 mo | Fisher p | Percentile vs all long genes (log OR aged/young) |
|---|---|---|---|---|
| Cortex | 3:55 | 6:15 | 0.009 | **89th** (n = 1,600 genes; library-wide median log2OR +1.45) |
| Hippocampus | 2:18 | 5:21 | 0.45 | **93rd** (n = 1,604; library-wide median −0.43) |

- **Raw signal:** aged cortex shows a strong raw shift toward short reads for Adgrl1, 2 and 3. But 91% of long genes shift the same way in those libraries, so most of it is a batch or library effect. TALON's own 5′-truncation (ISM-Suffix) rate does not change (0.070 vs 0.071).
- **Against that background,** Adgrl2 ranks in the top ~10% in both tissues (Adgrl1: 65th / 92nd percentile). This matches GTEx, where ADGRL2-212 sat at the 77th–98th percentile of matched fragments.
- **Total Adgrl2** is lower in aged cortex (31 → 15 reads per million), matching the short-read finding that full-length expression falls.
- **Limits:** counts are very low (Adgrl2: 5–36 reads per library). The short class is defined by exon count, not by an exact TSS. cDNA Iso-Seq is itself prone to 5′ truncation. So this is consistent with GTEx but not decisive.

## GSE233836: mouse whole brain ONT, 6 vs 24 mo (scripts 15–16)

All reads from 8 runs (SRR24781611–18; 4 × 24 mo, 4 × 6 mo) were aligned with minimap2 (splice preset) to the Adgrl2 locus (GRCm39). Tables: `gse233836_adgrl2_reads.tsv`, `gse233836_adgrl2_per_run.tsv`.

- **Too few informative reads.** There are 196 Adgrl2 reads (116 at 6 mo, 80 at 24 mo); 149 cover only the 3′ UTR (reads average ~0.7–1 kb).
- **No short-isoform 5′ ends.** 11 reads reach the exon where Adgrl2-209 starts. 10 continue upstream into full-length exons. The one that stops there (6 mo) runs on into the intron, so it is pre-mRNA rather than a 209 5′ end. That gives 0/6 at 24 mo and 0/5 at 6 mo with a 209-type 5′ end.
- **Micro-exon.** 3 reads use the 209 18-bp micro-exon (1 at 6 mo, 2 at 24 mo). 2 of them are full-length molecules, so in brain the micro-exon is a C-tail splice choice of full-length Adgrl2 too.
- **Verdict:** this cDNA ONT dataset cannot test the ageing shift (power ≈ 0). It neither supports nor excludes a distinct 7TM-start transcript.

## Recommended next step

1. ~~GSE233836~~ done (above): too shallow. Any whole-transcriptome long-read set will be.
2. **Ask Rehman/Sen (bioRxiv 2025)** for the TSS-resolved data. Their main finding is age-related TSS switching, which is exactly the mechanism a 7TM-start isoform would need.
3. **Use human DLPFC direct-RNA nanopore (ENCODE4)** to test whether 7TM-start ADGRL2 molecules exist in vivo without cDNA truncation (aged donors only).
4. **Adgrl2 is too lowly expressed** for whole-transcriptome long reads to have power. A **targeted long-read amplicon or capture** design (like the IsoLamp approach, Genome Biol 2025) on young vs old cortex/hypothalamus would give hundreds to thousands of reads per sample.

## Obesity / metabolic long-read datasets

There is no public long-read dataset of adipose (or hypothalamus) in obesity with enough depth for Adgrl2.

| Accession | Design | Platform | Adgrl2 usable? |
|---|---|---|---|
| GSE267281 | Mouse, 8 tissues incl. white and brown adipose, fed vs 24 h fasted (n=1 pooled library per state) | ONT direct RNA (GridION) | **No.** Adgrl2 has 31 reads across all 16 libraries: 4 in WAT, 1 in BAT. Adgrl4 is better covered (WAT fasted 26 vs fed 7 reads) |
| GSE248966 (Li et al. 2025 Cell Metab, doi:10.1016/j.cmet.2025.01.009) | Nutrient-responsive isoform usage | PacBio Sequel II only for one cynomolgus reference per tissue (liver, muscle, oWAT, sWAT); all conditions are Illumina | No condition contrast in long reads |
| GSE212574, GSE296616 | Mouse BAT / eWAT, cold vs control | ONT | Not checked; adipose Adgrl2 expected to be as shallow as GSE267281 |

**What does work for obesity is short-read RNA-seq at gene level** (script 17, `adipose_rnaseq_obesity_adgrl.tsv`):
- **METSIM RNA-seq (GSE135134, 434 men):** ADGRL2 replicates the array result, at −0.07 log2 per SD of BMI (p=9e-6). ADGRL1 and ADGRL4 are null.
- **DiOGenes (GSE141221):** ADGRL1 falls −0.27 log2 during an 8-week 800 kcal/d diet (paired n=220, p=1e-16) and rebounds during weight maintenance. ADGRL2 is unchanged by the diet.

The raw DiOGenes reads (SRP234079, ~1,000 adipose samples) are the best public route to **ADGRL2 splice-junction usage vs adiposity and weight loss**. That needs alignment of the ADGRL2 locus reads only, as done here for GSE233836.

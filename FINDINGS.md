# Latrophilins (ADGRL1–4) in ageing and obesity: public-data screen

_First pass, Dec 2026. Scripts: `scripts/`; tables: `results/tables/`; figures: `results/figures/` (obesity summary: `fig5_obesity.png`; diet vs short isoforms: `fig6_diet_short_isoform_vs_null.png`)._

## Headline results

| # | Finding | Evidence | Strength |
|---|---------|----------|----------|
| 1 | **ADGRL1 and ADGRL3 fall with age in brain, in both human and mouse** | GTEx: ADGRL3 lower with age in 12/13 brain regions (sign p=0.003) and ADGRL1 in 11/13 (p=0.02); FDR<0.05 in frontal cortex BA9 and hippocampus (≈ −0.12 to −0.15 log2 per decade). Mouse brain atlas (GSE212336): Adgrl1 lower in **15/15** regions (p=6e-5), Adgrl2 in 13/15, Adgrl3 in 12/15. Tabula Muris Senis whole brain: Adgrl1 and Adgrl3 decline (FDR<0.05) | Robust, cross-species; effects small (~10–20% over adult life) |
| 2 | **Adipose ADGRL2 is lower in people with more adiposity and insulin resistance** | METSIM subcutaneous adipose, 770 men (GSE70353): ADGRL2 per SD of BMI −0.09 log2 (p=3e-12), WHR (p=7e-13), HOMA-IR (p=3e-14), triglycerides (p=5e-10), Matsuda +0.10 (p=6e-15). Both probes agree. This ranks in the top ~7% of the genome. ADGRL1, 3 and 4 show nothing comparable | Strong; **replicated in METSIM RNA-seq** (GSE135134, 434 men: −0.07 log2 per SD BMI, p=9e-6, 85th percentile genome-wide; ADGRL1/4 null). Not significant in a small array cohort (see below) |
| 3 | Human genetics points the same way for ADGRL2 | Open Targets genetic-association scores for ADGRL2: obesity 0.48, type 2 diabetes 0.39 | Supportive; locus-to-gene, not colocalised yet |
| 4 | Ageing changes splice-site usage only modestly | Full-length isoform PSI (`gtex_splice_site_psi_age.tsv`): the ADGRL2 C-tail 43-aa exon and the ECD 13-aa insert (aa 595) fall with age in salivary gland, aorta and prostate (FDR<0.05). The ADGRL1 SSA insert (KVEQKV) is ~99% included in brain and drifts up by about 0.2%/decade | Statistically clear, biologically small |
| 4b | **In ageing brain, the ADGRL2 7TM-region isoform signal rises relative to full-length** (see section below) | ADGRL2-212 fraction rises with age in 11/13 brain regions (FDR<0.05 in hypothalamus, BA9, cortex, substantia nigra). It holds at RIN ≥ 7 and exceeds the median of ~450 matched 3′ fragments in all 8 testable regions. Driver: full-length ADGRL2-205 falls while the 7TM-region signal is maintained | Real age effect beyond the degradation background; the exact transcript model is not yet validated |
| 5a | **Adipose ADGRL1 tracks acute energy restriction, not adiposity** | DiOGenes adipose RNA-seq (GSE141221; `adipose_rnaseq_obesity_adgrl.tsv`): during an 8-week 800 kcal/d diet ADGRL1 falls −0.27 log2 (paired n=220, p=1e-16, 97th percentile genome-wide), then rises +0.41 during 6-month weight maintenance (n=150, p=6e-20, 99.6th percentile). ADGRL2 does not move with the diet (p=0.45). ADGRL1 is unrelated to BMI in METSIM (p=0.53) | New; strong paired signal. Could reflect adipocyte shrinkage or composition rather than regulation |
| 5b | **No obesity effect on the ADGRL2 short-isoform signal** (`fig5_obesity.png` D; script 18) | No junction is unique to the short isoform, so the test uses the C-terminal / N-terminal junction ratio from Snaptron, compared with 40 long control genes. Bariatric surgery (22 pairs), weight loss (10 pairs), omental obese vs lean (3 vs 4) and iPSC hypothalamic neurons obese vs control (5 vs 9) all fall at the 5th–92nd percentile of the controls; none differs after adjustment (p ≥ 0.12). Mouse HFD hypothalamus Adgrl2-209 fraction: −1.1 points, p=0.09. The 18-bp C-tail micro-exon of 212 is not used in adipose (PSI ≈ 0) but is used in neurons (10–17%) | Clean negative, but small cohorts |
| 5c | **Diet and fasting lower the Adgrl2 short-isoform fraction in mouse hypothalamus, relative to matched 3′ fragments** (`fig6_diet_short_isoform_vs_null.png`; script 21) | GSE358479 transcript counts vs 176 matched cds_start_NF fragments (the fig4 design, with diet in place of age). Adgrl2-209 (= human 212; 3.9% of Adgrl2 here): HFD vs LFD t = −1.8 and fasted vs refed t = −2.2, both at the **3rd percentile** of the null; same sign in both sexes and both diets. Adgrl3-219 sits at the null median (52nd–73rd percentile) | Suggestive; one dataset (n=31), nominal t. Opposite direction to the ageing rise in human brain |
| 5d | **ADGRL3 shows no obesity signal** | Adipose expression is low (METSIM RNA-seq TPM 0.7; BMI p=0.96); DiOGenes diet p=0.16; mouse HFD hypothalamus gene p=0.87 and Adgrl3-219 fraction null; human iPSC hypothalamic neurons: short-isoform index 40th percentile of controls | Negative |
| 5e | **GTEx genetics: no causal-direction support for ADGRL2 and BMI** (`gtex_genetic_bmi_phenomexcan.tsv`; script 20) | GTEx BMI/weight are dbGaP-only, so PhenomeXcan (GTEx v8 expression models × UK Biobank) was used. Genetically predicted ADGRL2 in subcutaneous/visceral adipose: BMI z = −0.2/−0.1 (n.s.). Across 49 tissues S-MultiXcan BMI p = 8e-4 and waist p = 1e-4 (top 7–13% of genes; not genome-wide significant). eQTL–GWAS colocalisation RCP ≈ 0. ADGRL3 visceral-fat waist z = 2.5 (p = 0.013); ADGRL1 hypothalamus BMI z = −2.3 (p = 0.02) | Adipose ADGRL2 ↓ with BMI is more likely a consequence of adiposity than a genetic cause |
| 5 | Diet-induced obesity does not change hypothalamic latrophilins | GSE358479 (HFD vs LFD × sex × fasted/refed, n=31): no gene-level effect for Adgrl1–4, Flrt2/3 or Tenm2–4 (all p>0.1); no isoform-fraction effect (FDR>0.1); no diet×sex interaction | Clean negative |

## Caveats to read before following anything up

- **RNA degradation pushes short isoforms the same way as age.** Across the genome, 3′ fragments drift up with age and down with RIN. Any short-isoform age effect in GTEx has to be judged against that background, as in the section below. Finding #4 uses only full-length isoforms.
- GTEx public metadata has 10-year age brackets and no BMI. BMI is under controlled access (dbGaP phs000424). With BMI, the METSIM result could be tested in GTEx adipose (n≈660).
- The METSIM effect size is modest: about 6% lower expression per SD of BMI. Arner (GSE25401, 30 obese vs 26 non-obese women) points the same way for ADGRL2 but is not significant (p=0.44).
- The obesity side is still gene-level only. The public METSIM/DiOGenes RNA-seq files are gene TPM/counts, and the obesity/metabolic long-read sets are too shallow for Adgrl2 (see `LONGREAD_DATASETS.md`). Splicing in obesity is untested in humans; DiOGenes raw reads are on SRA (SRP234079) for junction-level work.
- ADGRL4/ELTD1 behaves like an endothelial gene: it changes with age in muscle, nerve and gonadal-fat vasculature (TMS GAT −0.23 log2 per 10 mo, FDR 8e-6). That is probably vascular remodelling, not latrophilin biology.

## Short (7TM-region) ADGRL2/ADGRL3 isoforms in ageing brain

**Why it matters.** ADGRL2-212 encodes only the 7TM and C-tail; ADGRL3-201 encodes GAIN + 7TM + C-tail. Both belong to the non-full-length isoform class that, in Cirl, regulates the full receptor (framework layer 5). A change with age in the short:full-length ratio would be a direct route for ageing to retune receptor signalling.

**What the data show** (scripts 07–11; `fig4_short_isoform_vs_null.png`):

| Test | Result |
|---|---|
| Abundance | Short-read RSEM assigns 212 about 64–71% of brain ADGRL2 and 201 about 63–75% of ADGRL3. That is the 94th–98th percentile among ~450 3′ fragments per region |
| Age effect | The 212 fraction rises with age in 11/13 regions (t up to 2.9). In absolute TPM, 212 is flat while full-length 205 falls (BA9 p=1e-4, substantia nigra 4e-4, hippocampus 9e-4, hypothalamus 4e-3) |
| Degradation control | With RIN ≥ 7 only, the age effect persists (BA9 p=0.006; hypothalamus, accumbens, caudate and putamen p<0.05). Against ~450 matched 3′ fragments per region, 212 sits at the 77th–98th percentile in all 8 regions where it passes filters. That is 8/8 above the null median, though regions share donors. Roughly half of the raw age effect is background (null median t ≈ 0.3–0.8 vs 212 t ≈ 1.1–2.9) |
| ADGRL3-201 | Above the null median in 13/13 regions; strongest in substantia nigra (99th percentile) and hypothalamus |
| Structure of 212 | Its first exon is the shared full-length exon (5′ end 20 bp inside it), so there is no separate promoter. It contains two exons absent from 205: a 45-bp cassette and an 18-bp micro-exon in the C-tail |
| Long reads (GTEx v9 ONT, 92 samples) | Only 1 read matches 212's exact exon chain and 1 matches 201's. A FLAIR, TSS-filtered short ADGRL2 transcript does start inside the 7TM exon (chr1:81,981,853; same structure as GENCODE ADGRL2-218). It has about 2× the reads of full-length in brain (382 vs 182). In brain, ADGRL3 long reads are dominated by ADGRL3-215, the isoform with the alternative, PDZ-motif-less C-tail |
| CAGE (FANTOM5 robust peaks) | No TSS at the 212, 218 or 201 start sites. There is a named internal promoter, **p8/p9@ADGRL2** (chr1:81,943,349–81,943,396), inside a mid-gene coding exon. From that TSS the first in-frame ATG is **Met285**, which would give a 1,175-aa receptor (285–1459) lacking the signal peptide, the lectin domain (teneurin site) and the N-terminal half of the olfactomedin domain (FLRT site region), with an out-of-frame uORF upstream |

**Interpretation.**
- The age-related shift toward the 7TM-region signal in human brain is real beyond the generic degradation background. It is driven by loss of full-length ADGRL2 with relative preservation of the C-terminal part.
- Which molecule carries that signal is open. The GENCODE 212 model is not supported as a distinct transcript: no own TSS, and almost no long reads with its exon chain. Better candidates:
  - (i) the TSS-supported 7TM-start transcript seen in long reads;
  - (ii) the CAGE-backed p8/p9 internal promoter, a "ligand-blind" N-truncated receptor;
  - (iii) differential decay of full-length mRNA 5′ ends with age, which would also change the ratio.
- Settling this needs 5′-complete, brain-specific data: brain CAGE by age, or full-length Iso-Seq or ONT direct RNA from young vs old cortex. Protein-level validation is the endpoint: a 7TM/C-terminal-only ADGRL2 species on western blot with a C-terminal antibody, absent with an N-terminal one.

## How this ties back to the isoform framework

- In brain ageing, the **amount** of ADGRL1/3 falls, while the **splice choice** of full-length isoforms (SSA, C-tail exons) is mostly preserved. The ratio that does move is **full-length vs 7TM-region ADGRL2 (and ADGRL3)**, which is the isoform–isoform regulation layer (layer 5). If the short form tunes the full receptor as in Cirl, ageing would shift that balance toward the regulator.
- In adipose, the clearest metabolic link is **ADGRL2**, the ubiquitous paralog, not the brain-restricted ADGRL1/3. Adipose ADGRL2 goes down with adiposity in peripheral tissue, and its locus has obesity and T2D genetic signal.

## Suggested next steps (ranked)

0. **Short-isoform validation (brain ageing; dataset survey and ENCODE mouse first look in `LONGREAD_DATASETS.md`):** pin down the TSS and exon chain of the 7TM-region ADGRL2/ADGRL3 transcripts with 5′-complete long reads (Iso-Seq or ONT direct RNA) from young vs old cortex/hypothalamus. Test the p8/p9@ADGRL2 internal promoter with brain CAGE across age. Then look at protein with N- vs C-terminal antibodies.
1. **ADGRL2 in adipose:** now replicated on RNA-seq within METSIM. Next, test an independent cohort with BMI (e.g. GTEx with dbGaP BMI, or AdipoGen/TwinsUK). For ADGRL1, ask whether the diet effect tracks weight loss or insulin sensitivity (DiOGenes clinical data) and which cell type drives it. Test eQTL–BMI GWAS colocalisation at ADGRL2. Check which adipose cell type expresses it with single-nucleus atlases (adipocyte vs ASPC vs endothelial).
2. **RNA-seq adipose splicing vs BMI:** decide whether the ADGRL2 drop is uniform or isoform-specific (C-tail 43-aa exon, ICL3 16-aa cassette).
3. **Brain ageing at cell-type level:** check whether the ADGRL1/3 decline is neuron loss or composition (normalise to neuronal markers, or use aged-brain snRNA-seq).
4. Mouse HFD hypothalamus is negative. If obesity × brain is still of interest, look at neuron-type-resolved data (POMC/AgRP TRAP) rather than bulk.

## Datasets used

| Dataset | Accession | n | Use |
|---|---|---|---|
| GTEx v8 gene and transcript TPM | GTEx portal | 17,382 samples, 54 tissues | Human ageing (gene, isoform, splice site) |
| Tabula Muris Senis bulk | GSE132040 | ~900, 17 organs, 1–27 mo | Mouse ageing |
| Mouse brain-region ageing atlas | GSE212336 | 847, 15 regions, 3–28 mo | Mouse brain ageing |
| METSIM subcutaneous adipose | GSE70353 | 770 men | Obesity and metabolic traits |
| Arner subcutaneous adipose | GSE25401 | 56 women | Obese vs non-obese |
| Hypothalamus HFD/LFD | GSE358479 | 31 | Diet-induced obesity, gene + transcript |
| METSIM subcutaneous adipose RNA-seq | GSE135134 | 434 men | BMI replication (gene TPM) |
| DiOGenes subcutaneous adipose RNA-seq | GSE141221 | 220 / 162 / 150 paired | Low-calorie diet and weight maintenance |
| Mouse whole-brain ONT cDNA | GSE233836 | 4 × 6 mo, 4 × 24 mo | Adgrl2 short-isoform long-read check |
| Mouse 8-tissue ONT direct RNA, fed vs 24 h fast | GSE267281 | 16 | Adipose long-read check (too shallow) |

Models: linear regression per tissue. GTEx covariates are sex, Hardy scale, ischemic time and RIN. Mouse covariates are sex, plus fasting state for the HFD study. METSIM is adjusted for age. FDR is Benjamini–Hochberg within each analysis.
Reproduce: `scripts/00_download.sh DATA` → `01_gtex_age.py`, `02_annotate_isoforms.py`, `03_mouse_age.py`, `04_obesity.py`, `05_gtex_splice_sites.py`, `06_figures.py`; short-isoform follow-up: `07_fragment_null_select.py` (needs Ensembl 88 GTF), `08_adgrl2_212_robustness.py`, `09_fragment_null_test.py` (needs brain-column transcript stream, see script header), `10_longread_check.py` (GTEx v9 long-read files), `11_internal_promoter_orf.py`, `12_fig_short_isoform.py`; long reads: `13_encode_mouse_age_longread.py`, `14_encode_long_gene_null.py`, `15_gse233836_adgrl2_reads.py` + `16_gse233836_classify.py` (SRA toolkit, mappy); adipose RNA-seq: `17_adipose_rnaseq_obesity.py`, `18_snaptron_obesity_short_index.py`, `19_fig_obesity.py`, `20_gtex_genetic_bmi.py` (+ `20a_phenomexcan_cut_traits.py`), `21_hfd_fragment_null.py` (requires pandas, statsmodels, scipy, matplotlib, openpyxl).

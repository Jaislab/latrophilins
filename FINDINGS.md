# Latrophilins (ADGRL1–4) in ageing and obesity: public-data screen

_First pass, Dec 2026. Scripts: `scripts/`; tables: `results/tables/`; figures: `results/figures/`._

## Headline results

| # | Finding | Evidence | Strength |
|---|---------|----------|----------|
| 1 | **ADGRL1 and ADGRL3 fall with age in brain, in both human and mouse** | GTEx: ADGRL3 lower with age in 12/13 brain regions (sign p=0.003) and ADGRL1 in 11/13 (p=0.02); FDR<0.05 in frontal cortex BA9 and hippocampus (≈ −0.12 to −0.15 log2 per decade). Mouse brain atlas (GSE212336): Adgrl1 lower in **15/15** regions (p=6e-5), Adgrl2 in 13/15, Adgrl3 in 12/15. Tabula Muris Senis whole brain: Adgrl1 and Adgrl3 decline (FDR<0.05) | Robust, cross-species; effects small (~10–20% over adult life) |
| 2 | **Adipose ADGRL2 is lower in people with more adiposity and insulin resistance** | METSIM subcutaneous adipose, 770 men (GSE70353): ADGRL2 per SD of BMI −0.09 log2 (p=3e-12), WHR (p=7e-13), HOMA-IR (p=3e-14), triglycerides (p=5e-10), Matsuda +0.10 (p=6e-15). Both probes agree. This ranks in the top ~7% of the genome. ADGRL1, 3 and 4 show nothing comparable | Strong in one large cohort; did not replicate in a small one (see below) |
| 3 | Human genetics points the same way for ADGRL2 | Open Targets genetic-association scores for ADGRL2: obesity 0.48, type 2 diabetes 0.39 | Supportive; locus-to-gene, not colocalised yet |
| 4 | Ageing changes splice-site usage only modestly | Full-length isoform PSI (`gtex_splice_site_psi_age.tsv`): the ADGRL2 C-tail 43-aa exon and the ECD 13-aa insert (aa 595) fall with age in salivary gland, aorta and prostate (FDR<0.05). The ADGRL1 SSA insert (KVEQKV) is ~99% included in brain and drifts up by about 0.2%/decade | Statistically clear, biologically small |
| 5 | Diet-induced obesity does not change hypothalamic latrophilins | GSE358479 (HFD vs LFD × sex × fasted/refed, n=31): no gene-level effect for Adgrl1–4, Flrt2/3 or Tenm2–4 (all p>0.1); no isoform-fraction effect (FDR>0.1); no diet×sex interaction | Clean negative |

## Caveats to read before following anything up

- **Artefact trap in isoform data.** On raw GTEx transcript fractions, the strongest "age switch" in brain was full-length ADGRL2-205 going down while ADGRL2-212 went up (hypothalamus, BA9, hippocampus and substantia nigra; FDR<0.05). ADGRL3-201 also went up. But 212 and 201 are **5′-truncated fragments** (CDS start not defined; they cover only the 7TM and C-tail). A shift toward 3′ fragments in older donors is the classic sign of RNA degradation and 3′ bias, even after adjusting for RIN and ischemic time. I therefore treat it as likely artefact. Finding #4 uses only full-length isoforms.
- GTEx public metadata has 10-year age brackets and no BMI. BMI is under controlled access (dbGaP phs000424). With BMI, the METSIM result could be tested in GTEx adipose (n≈660).
- The METSIM effect size is modest: about 6% lower expression per SD of BMI. Arner (GSE25401, 30 obese vs 26 non-obese women) points the same way for ADGRL2 but is not significant (p=0.44).
- Arrays (METSIM, Arner) can't resolve isoforms, so the obesity side is gene-level only. Splicing in obesity is untested in humans.
- ADGRL4/ELTD1 behaves like an endothelial gene: it changes with age in muscle, nerve and gonadal-fat vasculature (TMS GAT −0.23 log2 per 10 mo, FDR 8e-6). That is probably vascular remodelling, not latrophilin biology.

## How this ties back to the isoform framework

- In brain ageing, the **amount** of ADGRL1/3 falls, while the **splice choice** (SSA, C-tail exons) is mostly preserved. That argues against an age-driven switch of ligand or G-protein mode, at least at bulk resolution.
- In adipose, the clearest metabolic link is **ADGRL2**, the ubiquitous paralog, not the brain-restricted ADGRL1/3. Adipose ADGRL2 goes down with adiposity in peripheral tissue, and its locus has obesity and T2D genetic signal.

## Suggested next steps (ranked)

1. **ADGRL2 in adipose:** replicate in a second large cohort with BMI and RNA-seq (e.g. GTEx with dbGaP BMI, or AdipoGen/TwinsUK). Test eQTL–BMI GWAS colocalisation at ADGRL2. Check which adipose cell type expresses it with single-nucleus atlases (adipocyte vs ASPC vs endothelial).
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

Models: linear regression per tissue. GTEx covariates are sex, Hardy scale, ischemic time and RIN. Mouse covariates are sex, plus fasting state for the HFD study. METSIM is adjusted for age. FDR is Benjamini–Hochberg within each analysis.
Reproduce: `scripts/00_download.sh DATA` → `01_gtex_age.py`, `02_annotate_isoforms.py`, `03_mouse_age.py`, `04_obesity.py`, `05_gtex_splice_sites.py`, `06_figures.py` (requires pandas, statsmodels, scipy, matplotlib, openpyxl).

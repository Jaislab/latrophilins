# Research brief: *ADGRL3* (latrophilin-3) and primary open-angle glaucoma

_Prepared Dec 2026 from the latrophilin ageing/obesity screen in this repository (scripts 23, 28, 29; tables `results/tables/ot_adgrl_*.tsv`). Intended as the starting point for a literature and data investigation by Claude Research._

---

## 1. The finding in one paragraph

A primary open-angle glaucoma (POAG) GWAS signal on chr4p12 sits inside intron 1 of *ADGRL3*. It colocalises almost perfectly with an *ADGRL3* expression QTL in cultured fibroblasts (GTEx v10; COLOC H4 = 0.993, eCAVIAR CLPP = 0.12). Open Targets' locus-to-gene model assigns the signal to *ADGRL3* (L2G 0.93). The effect direction is consistent: the allele that raises fibroblast *ADGRL3* expression also raises POAG risk. Latrophilins carry an olfactomedin (OLF) domain, the same domain family as myocilin (*MYOC*), the best-known Mendelian POAG gene. To our knowledge, *ADGRL3* has not been discussed as a glaucoma gene.

## 2. Evidence

| Item | Value |
|---|---|
| GWAS 1 | POAG, multi-ancestry meta-analysis, GBMI + prior studies (Lo Faro et al. 2024, *Cell Rep Med*; GCST90399470; 46,325 cases, 1.48 M total). Lead **rs57106016** (chr4:61,373,496 G>A, hg38), β = 0.064 (log-OR), *P* = 9 × 10⁻¹¹ |
| GWAS 2 | POAG multi-trait analysis (MTAG) (Han et al. 2023, *Nat Genet*; GCST90310210/11). Leads **rs13136685** / **rs11931307**, β ≈ 0.058, *P* = 1 × 10⁻¹⁰ / 7 × 10⁻¹⁰ |
| Credible set | 8–9 intronic variants within 11 kb (chr4:61,367,952–61,379,192). Top PIPs 0.20 (rs57106016 / rs13136685), 0.13 (rs11931307), 0.13 (rs35124723), 0.11 (rs34184605), 0.10 (rs6858223). All in *ADGRL3* intron 1, 4–15 kb upstream of a 65-bp alternative 5′ exon (61,383,124–61,383,189, GENCODE v26 models ADGRL3-001/-003/-019) |
| Allele frequency (alt) | ~0.27 European, 0.26 South Asian, 0.19 East Asian, 0.12–0.13 African |
| QTL | GTEx v10 *ADGRL3* eQTL, cultured fibroblasts: lead rs11931307, β = +0.24, *P* = 2 × 10⁻⁷. In GTEx v8 this is a weaker independent eQTL (*P* = 6 × 10⁻⁵, NES +0.22). No other tissue in our Open Targets pull colocalises with POAG |
| Colocalisation | COLOC H4 = 0.993 against all three POAG studies; eCAVIAR CLPP 0.12; effect-direction agreement +1 (same alt allele raises expression and risk) |
| L2G | *ADGRL3* 0.92–0.93 |
| Not seen | In Open Targets these variants are not in credible sets for IOP or vertical cup-to-disc ratio (VCDR). This needs checking directly in those GWAS |
| Separate *ADGRL3*-region signal | An *ADGRL3* eQTL also colocalises with circulating **FLRT2** protein levels (H4 = 1.0, 19 QTL sets). Its lead, rs4416505 (chr4:60,701,535), is ~670 kb upstream and is not in LD with the POAG variants (EUR r² < 0.1). It is a different signal |
| Second eye link | An *ADGRL2* C-terminal sQTL (lung, LeafCutter 81,987,341–81,988,200) colocalises with retinal thickness (UK Biobank OCT, GCST90527863, lead rs1492258, *P* = 1 × 10⁻³⁵; H4 = 0.83) |

## 3. Why it may matter

- **Olfactomedin connection.** POAG's classic gene, *MYOC*, encodes an OLF-domain protein secreted into the trabecular meshwork. Latrophilins carry an N-terminal OLF domain, and its structure has been compared directly with myocilin's (Hill et al. 2015, [DOI](https://doi.org/10.1371/journal.pone.0130888)).
- **Myocilin regulates latrophilins.** Raising myocilin in the mouse eye upregulates *Lphn1*, *Lphn2* and *Lphn3* in ocular tissues (Paper et al. 2008, [DOI](https://doi.org/10.1016/j.exer.2008.06.006)).
- **Retinal ganglion cell (RGC) wiring.** Latrophilin-3 signals along RGC axons with teneurin-3 and glypican-3 to prune missorted axons (Spead et al. 2023, [DOI](https://doi.org/10.1016/j.celrep.2023.112192)). FLRT2, a latrophilin ligand, steers synaptic partner choice in the retina through UNC5 (Prigge et al. 2023, [DOI](https://doi.org/10.1016/j.devcel.2023.07.011)).
- **Fibroblast-type cells in glaucoma tissues.** The eQTL is seen only in cultured fibroblasts. Several glaucoma-relevant cell types are fibroblast-like: trabecular meshwork, juxtacanalicular and scleral fibroblasts, and lamina cribrosa / optic nerve head cells. The fibroblast eQTL may be the best available stand-in for one of them.
- **Link to this project.** *ADGRL3* expression falls with age in GTEx brain, while its short isoform *ADGRL3-201* (GAIN + 7TM + C-tail) rises. POAG is strongly age-dependent.

Sources for the literature above: PubMed.

## 4. Hypotheses to test

1. **H1 – outflow (IOP).** Higher *ADGRL3* in trabecular meshwork / Schlemm's canal fibroblast-like cells changes adhesion or ECM coupling and raises outflow resistance. Prediction: the variants also associate with IOP and colocalise with TM eQTLs.
2. **H2 – optic nerve head.** *ADGRL3* acts in lamina cribrosa or astrocyte-like cells, changing susceptibility independent of IOP. Prediction: association with VCDR or normal-tension glaucoma rather than IOP.
3. **H3 – RGC axon maintenance.** Latrophilin-3–teneurin signalling, needed for RGC axon sorting in development, also affects adult axon resilience. Prediction: retinal or RGC eQTLs and VCDR or retinal-nerve-fibre-layer associations.
4. **H4 – olfactomedin crosstalk.** Myocilin and latrophilin-3 interact, or compete for the same partners in the TM (e.g. via OLF–OLF or OLF–FLRT/teneurin binding).

## 5. Questions for Claude Research

1. Has *ADGRL3*/*LPHN3* been named a POAG, IOP, VCDR or normal-tension glaucoma gene in any GWAS, TWAS, fine-mapping or functional paper? Was the locus called by a different nearest gene? Check the supplementary tables of Han et al. 2023 and Lo Faro et al. 2024.
2. Do the credible-set variants (rs57106016, rs13136685, rs11931307, rs35124723, rs34184605, rs6858223, rs62314370, rs34714371) associate with **IOP**, **VCDR**, **RNFL/GCIPL thickness** or **myopia**? Check UK Biobank and IGGC summary statistics, the GWAS Catalog, FinnGen and Open Targets.
3. Is *ADGRL3* expressed in human **trabecular meshwork, Schlemm's canal, ciliary body, optic nerve head or RGCs**? Check single-cell atlases of the anterior segment and retina. In which cell types, and does expression change with age or glaucoma?
4. Are there eye-tissue eQTL or sQTL datasets (retina, e.g. EyeGEx; TM/anterior segment) where this signal also colocalises? Does it affect the alternative 5′ exon at 61,383,124 (promoter or isoform choice), not just total expression?
5. Do *Adgrl3* knockout or mutant mice or zebrafish have ocular phenotypes (IMPC, MGI, ZFIN): IOP, angle morphology, RGC number, optic nerve?
6. Is there evidence for myocilin–latrophilin interaction, or for latrophilin/FLRT/teneurin function in TM cells (adhesion, contractility, mechanotransduction; latrophilins are mechanosensitive aGPCRs)?
7. Pleiotropy: is the POAG signal distinct from the *ADGRL3* ADHD / substance-use associations? Is there any reported link between ADHD medication and glaucoma that could confound this?
8. What would be the most direct experimental test? For example, allele-specific expression or CRISPRi of the intron-1 enhancer in primary human TM cells; *ADGRL3* knockdown or overexpression and outflow facility in perfused anterior segments.

## 6. Caveats

- The eQTL is in **cultured fibroblasts** only. GTEx has no eye tissue, and fibroblast eQTLs can reflect culture conditions.
- Effect sizes are small (OR ≈ 1.06 per allele). As in most POAG loci, the effect is regulatory, not coding.
- The credible set has 8–9 variants with PIP ≤ 0.2, so the causal variant is not resolved.
- Colocalisation statistics come from Open Targets' precomputed analysis (COLOC + eCAVIAR on PICS/SuSiE credible sets), not from our own reanalysis of summary statistics.
- In this project's own data, *ADGRL3* showed no obesity or diet signal (see `FINDINGS.md`). The glaucoma link is a side-finding of the genetics screen.

## 7. Prompt to give Claude Research

> Investigate whether *ADGRL3* (latrophilin-3, LPHN3) is a plausible causal gene for primary open-angle glaucoma (POAG).
>
> Background:
> - A POAG GWAS signal (Lo Faro et al. 2024 Cell Rep Med, GCST90399470; Han et al. 2023 Nat Genet MTAG) lies in *ADGRL3* intron 1 (hg38 chr4:61,367,952–61,379,192). Leads are rs57106016, rs13136685 and rs11931307.
> - It colocalises with a GTEx v10 fibroblast *ADGRL3* eQTL (COLOC H4 = 0.99). The risk allele increases *ADGRL3* expression. Open Targets L2G = 0.93.
>
> Please:
> 1. Find any prior report linking *ADGRL3*/*LPHN3* to glaucoma, IOP, cup-to-disc ratio, RNFL thickness or trabecular-meshwork biology.
> 2. Check whether these variants associate with IOP, VCDR or retinal-layer thickness, and whether eye-tissue eQTL/sQTL data (retina, trabecular meshwork) support the same gene.
> 3. Summarise *ADGRL3* expression across anterior-segment and retinal cell types (single-cell atlases), including age effects.
> 4. Review evidence on latrophilin olfactomedin-domain biology relative to myocilin, latrophilin/FLRT/teneurin function in TM cells and RGCs, and *Adgrl3* mutant eye phenotypes.
> 5. Weigh the hypotheses: outflow/IOP vs optic nerve head vs RGC axon maintenance.
> 6. Propose the two or three most decisive experiments.
>
> Cite primary sources with DOIs and separate established findings from inference.

## References (from PubMed)

- Lo Faro V, et al. Novel ancestry-specific primary open-angle glaucoma loci and shared biology with vascular mechanisms and cell proliferation. *Cell Rep Med* 2024;5:101430. [DOI](https://doi.org/10.1016/j.xcrm.2024.101430)
- Han X, et al. Large-scale multitrait genome-wide association analyses identify hundreds of glaucoma risk loci. *Nat Genet* 2023. [DOI](https://doi.org/10.1038/s41588-023-01428-5)
- Hill SE, et al. Molecular details of olfactomedin domains provide pathway to structure-function studies. *PLoS One* 2015;10:e0130888. [DOI](https://doi.org/10.1371/journal.pone.0130888)
- Paper W, et al. Elevated amounts of myocilin in the aqueous humor of transgenic mice cause significant changes in ocular gene expression. *Exp Eye Res* 2008;87:257–67. [DOI](https://doi.org/10.1016/j.exer.2008.06.006)
- Spead O, et al. Teneurin trans-axonal signaling prunes topographically missorted axons. *Cell Rep* 2023;42:112192. [DOI](https://doi.org/10.1016/j.celrep.2023.112192)
- Prigge CL, et al. Rejection of inappropriate synaptic partners in mouse retina mediated by transcellular FLRT2-UNC5 signaling. *Dev Cell* 2023;58:2080–2096. [DOI](https://doi.org/10.1016/j.devcel.2023.07.011)

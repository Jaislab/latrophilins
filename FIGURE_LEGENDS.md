# Figure legends

Files: `results/figures/fig_short_isoform_age_diet.{pdf,png}` (panels a + b). Single-panel versions are `fig4_journal.{pdf,png}` (a) and `fig6_journal.{pdf,png}` (b).
Scripts: `09_fragment_null_test.py` and `21_hfd_fragment_null.py` (statistics); `22_fig_journal_short_isoform.py` (figure).

---

**Figure X. Ageing and nutritional state shift the abundance of short latrophilin isoforms relative to full-length transcripts, beyond a matched transcriptome-wide background.**

**(a)** Effect of donor age on the isoform fraction of *ADGRL2-212* (ENST00000402328; 7TM + C-terminal tail) and *ADGRL3-201* (ENST00000502815; GAIN + 7TM + C-terminal tail) in 13 GTEx v8 brain regions (139–255 donors per region; ages 20–79 years).
- **Isoform fraction:** RSEM transcript TPM divided by the summed TPM of all transcripts of the gene.
- **Model:** fraction ~ age + RIN + ischaemic time + sex + Hardy death classification, fitted by OLS per region. Age is the midpoint of each 10-year bracket.
- **Background (boxes):** the same statistic for 419–524 matched 3′-fragment transcripts per region. These are protein-coding transcripts annotated as 5′-incomplete (cds_start_NF/mRNA_start_NF) whose 5′ end lies in the 3′ half of a gene longer than 50 kb that also has a complete protein-coding model (GENCODE v26). Each passed the same expression filters (gene median TPM ≥ 5; mean fraction ≥ 0.05).
- **Display:** *ADGRL2-212* is shown in the 8 regions where it passed these filters.
- **Result:** the *ADGRL2-212* fraction rises with age above the background median in 8/8 regions (77th–98th percentile). *ADGRL3-201* does so in 13/13 regions (51st–99th percentile; highest in substantia nigra and hypothalamus).

**(b)** Effect of diet and feeding state on the isoform fraction of *Adgrl2-209* (ENSMUST00000198139; orthologous to *ADGRL2-212*) and *Adgrl3-219* (ENSMUST00000124117) in mouse hypothalamus (GSE358479).
- **Design:** C57BL/6J mice of both sexes were fed high-fat diet (HFD; 45% kcal fat) or low-fat diet (LFD; 10% kcal fat) for 12 weeks. They were sampled after a 6-h fast or after 3 h of refeeding (n = 31; 3–4 per group).
- **Isoform fraction:** author-provided transcript counts divided by gene counts.
- **Model:** pooled contrasts are adjusted for the other two factors. Contrasts within sex (F, M) or diet (LFD, HFD) are adjusted for the remaining factor.
- **Background (boxes):** 176 matched 3′-fragment transcripts, selected as in (a) from Ensembl 114 (GRCm39). Filters: gene mean ≥ 100 counts, transcript mean ≥ 10 counts, mean fraction ≥ 0.02.
- **Result:** the *Adgrl2-209* fraction is lower on HFD (*t* = −1.8, *P* = 0.08) and in the fasted state (*t* = −2.2, *P* = 0.04). Both lie at the 3rd percentile of the background, and the direction is the same in every subgroup. *Adgrl3-219* lies within the background (52nd–73rd percentile).

**(a, b) Common elements:**
- **Boxes:** interquartile range of the background, with the median line.
- **Whiskers:** 2.5th–97.5th percentiles.
- **Symbols:** *t* statistics for the indicated isoforms.
- **Statistics:** *P* values are nominal.

---

### Notes for the authors (not part of the legend)
- **Isoform models are annotation-based.** The *ADGRL2-212*/*Adgrl2-209* models start inside an exon shared with the full-length transcript and have no own CAGE-supported TSS. The legend therefore says "isoform fraction", not "expression of a distinct transcript".
- **Direction of change.** The short-isoform fraction rises with age (a) but falls with HFD and fasting (b).
- **Consider dropping the word "nutritional" from the title.** Panel b rests on one dataset with nominal *P* values.
- **(b) has no human counterpart.** GTEx BMI and weight are under controlled access (dbGaP phs000424), so a human version of (b) would need that application.

---

## Figure X (ageing, human + mouse). The short *ADGRL2* isoform rises with age in human brain and mouse hypothalamus, beyond a matched transcriptome-wide background

Files: `results/figures/fig4_human_mouse_age.{pdf,png}` (a + b); mouse panel alone: `fig4_mouse_hypothalamus_journal.{pdf,png}`. Script: `35_fig_mouse_ageing_fragment_null.py`.

**Figure X. Ageing shifts latrophilin transcripts toward the short *ADGRL2* isoform in human brain and mouse hypothalamus, beyond a matched transcriptome-wide background.**

**(a)** Human GTEx v8 brain, as Figure X (a).

**(b)** Effect of age on the isoform fraction of *Adgrl2-209* (ENSMUST00000198139; orthologous to *ADGRL2-212*) and *Adgrl3-219* (ENSMUST00000124117) in mouse hypothalamus (GSE212336; Hahn et al. 2023).
- **Design:** C57BL/6JN mice of both sexes aged 3 (n = 9), 12–15 (n = 19), 18–21 (n = 21) and 26–28 months (n = 6; males only). Smart-seq2 bulk libraries, 150-bp paired-end.
- **Quantification:** all reads per sample (median 20 million read pairs) quantified with salmon 1.10 against every Ensembl 114 (GRCm39) transcript of the 848 genes that carry a background fragment, plus *Adgrl1–3*.
- **Isoform fraction:** transcript reads divided by gene reads.
- **Model:** fraction ~ age + sex, fitted by OLS. Top row: age in months (all 55 mice). Other rows: each age group vs 3 months.
- **Background (boxes):** 184 matched 3′-fragment transcripts, selected and filtered as in Figure X (b).
- **Result:** the *Adgrl2-209* fraction rises with age in every contrast (*t* = 1.4–1.9), at the 90th–96th percentile of the background (age, continuous: *t* = 1.9, 96th percentile). *Adgrl3-219* lies within the background (9th–71st percentile).

**Common elements:** as Figure X.

### Notes for the authors (not part of the legend)
- **Mouse effect is modest per contrast.** The 3-month group has only 9 mice, and *Adgrl2-209* has few reads per mouse (0–20). The direction is consistent across all age contrasts, and the pooled-read fold change (Figure V) is ×0.36–0.44 full-length : short vs 3 months.
- **Same direction in both species for *ADGRL2*.** *ADGRL3* does not replicate in mouse; the *Adgrl3-219* model is poorly resolved by short reads.
- **Reduced index.** The background genes and latrophilins were quantified without the rest of the transcriptome, so a few reads from other genes may be misassigned. Fractions are computed within genes, which limits the effect.

---

## Figure X — supplement. Short-isoform percentages and shifts in the full-length : short ratio

Files: `results/figures/fig_short_isoform_percent_ratio.{pdf,png}`. Per-group medians are in `results/tables/short_isoform_percent_ratio_summary.tsv`; ratio-shift estimates are in `results/tables/short_isoform_ratio_shift.tsv`.
Script: `30_fig_short_isoform_percent_ratio.py`.

**Figure X—figure supplement 1. Ageing shifts the latrophilin transcript balance towards the short isoforms in human brain, and fasting shifts *Adgrl2* back towards full-length transcripts in mouse hypothalamus.**

**(a–c) GTEx v8 brain, 13 regions (2,642 samples).**
**(a, b)** *ADGRL2-212* (a) and *ADGRL3-201* (b) as a percentage of all transcripts of the gene. Boxes are donor age groups: 20–49 y (light; n = 396), 50–59 y (medium; n = 775) and 60–79 y (dark; n = 1,471). "All regions" pools all samples.
**(c)** Change in log2(full-length / short) in donors aged 60–79 y vs 20–49 y. Points are OLS estimates with 95% CIs; magenta diamonds, *ADGRL2*; blue circles, *ADGRL3*. The top axis shows the same change as a fold change.
- **Model:** fitted per region, adjusted for RIN, ischaemic time, sex and Hardy death classification; the pooled estimate also adjusts for region.
- **Full-length:** sum of complete protein-coding models (no *_NF* tags) starting in the 5′ half of the gene (12 *ADGRL2*, 14 *ADGRL3*).
- **Ratio:** log2((full-length + 0.5) / (short + 0.5)).
- **Result:** in older donors the full-length : short ratio is 14% lower for *ADGRL2* (Δlog2 −0.22, 95% CI −0.29 to −0.15) and 7% lower for *ADGRL3* (−0.11, −0.16 to −0.05).
  - The *ADGRL2* shift is clearest in hypothalamus (−0.52, i.e. −30%) and frontal cortex BA9 (−0.42).
  - It is also nominally significant in cortex, putamen, nucleus accumbens and substantia nigra.
  - *ADGRL3* shifts in hypothalamus (−0.33), substantia nigra (−0.31) and BA9 (−0.22).

**(d–f) Mouse hypothalamus (GSE358479; low-fat (LFD) or high-fat diet (HFD), 6-h fast or 3-h refeeding; n = 7–8 per group, both sexes).**
**(d, e)** *Adgrl2-209* (d) and *Adgrl3-219* (e) as a percentage of gene counts. Light boxes with filled points are refed mice; dark boxes with open points are fasted mice.
**(f)** log2(full-length / short) for each mouse, centred on the mean of refed mice on the same diet. Magenta, *Adgrl2*; blue, *Adgrl3*. Light boxes with filled points are refed mice; dark boxes with open points are fasted mice. The top axis shows the same values as a fold change. Fasted vs refed estimates come from OLS adjusted for sex (pooled: also diet) and are in `short_isoform_ratio_shift.tsv`.
- **Excluded sample:** one LFD-fasted mouse with zero *Adgrl2-209* counts at normal depth (likely a quantification dropout; value 9.3) is shown off-scale (arrow) and is left out of the *Adgrl2* statistics.
- **Result:** fasting shifts *Adgrl2* towards full-length transcripts (pooled Δlog2 +0.46, 95% CI −0.03 to 0.95, *P* = 0.065; LFD +0.31, HFD +0.62). *Adgrl3* shows no consistent shift.

Boxes, interquartile range; centre line, median; whiskers, 2.5th–97.5th percentiles. All *P* values are nominal.

### Notes for the authors (not part of the legend)
- **Human and mouse percentages are on different scales.** The GTEx short-isoform shares (50–75%) are far higher than in mouse (3–8%). RSEM assigns reads from the shared 3′ exons to the short model in GTEx. Use the human values as a relative index: the change with age is interpretable, the absolute level is not.
- **Direction summary.** Ageing lowers the full-length : short ratio, and fasting raises it (for *Adgrl2*). This is the same opposite pattern seen for the isoform fraction in Figure X.
- **Ratio vs percentage.** The ratio leaves out minor models (retained-intron, processed transcripts and other fragments), so it is not simply the inverse of the percentage. Both move in the same direction.
- **Mouse *Adgrl3*.** The ratio is noisy because *Adgrl3-219* counts vary 20-fold between mice (58–1,232), which gives wide CIs.
- **Colours** are now magenta (*ADGRL2*) and blue (*ADGRL3*) here and in Figure X.

---

## Figure Y. *FLRT2* and the short *ADGRL2* isoform in brain ageing and fasting

File: `results/figures/fig7_flrt2_short_isoform.{png,pdf}` (scripts 26, 27).

**(a, b) Ageing, human brain (GTEx v8; 139–255 donors per region).**
**(a)** Age effect (*t*) on *FLRT2* expression (log2 TPM) and on the isoform fraction of *ADGRL2-212* and *ADGRL3-201*. Model: y ~ age + RIN + ischaemic time + sex + Hardy classification, per region. Shading, |*t*| < 1.96. *ADGRL2-212* is shown where it passes the expression filters (gene median TPM ≥ 5, mean fraction ≥ 0.05).
**(b)** Per-region Pearson *r* between *FLRT2* expression and the short-isoform fraction, after removing RIN, ischaemic time, sex and Hardy classification.
- **Result:** *FLRT2* falls with age in 10/13 regions (*P* < 0.01 in frontal cortex BA9, hippocampus, amygdala, hypothalamus and cerebellum), while the short-isoform fractions rise. Across donors, *FLRT2* is inversely correlated with both short-isoform fractions in nearly all regions (*r* = −0.08 to −0.41; strongest in hypothalamus and nucleus accumbens).

**(c–e) Fasting, mouse hypothalamus (GSE358479; low-fat-diet mice, 6-h fast vs 3-h refeeding; n = 8 + 8, 4 female and 4 male per group).**
**(c)** *Flrt2* expression (log2 CPM). **(d)** *Adgrl2-209* isoform fraction (transcript / gene counts). Points, mice; bars, means; *P*, fasted vs refed, OLS adjusted for sex.
**(e)** Per-mouse *Flrt2* vs *Adgrl2-209* fraction; line, least-squares fit; partial *r* after feeding state and sex.
- **Result:** fasting lowers *Flrt2* (−0.21 log2, *P* = 0.02); the *Adgrl2-209* fraction is lower (*P* = 0.22) and tracks *Flrt2* across mice (*r* = 0.40, *P* = 0.13).

All *P* values are nominal.

### Notes for the authors (not part of the legend)
- **Opposite coupling.** *FLRT2* falls in both ageing and fasting, but the short-isoform fraction rises with age and falls with fasting. Across individuals the coupling is negative in human brain and positive in fasted mice. So *FLRT2* is not a simple co-regulator of the short isoform; the two states share the *FLRT2* drop but not the isoform response.
- Adjusting the GTEx age model for *FLRT2* reduces the *ADGRL2-212* age effect only modestly (e.g. BA9 *t* 2.67 → 2.03; hypothalamus 2.67 → 2.20): *FLRT2* explains a small part of it.
- Mouse ageing: hypothalamic *Flrt2* also tends to fall with age in the brain-region atlas (GSE212336; −0.06 log2 per 10 months, *P* = 0.08; thalamus −0.10, FDR 0.02; 10/15 regions negative). Isoform-level mouse ageing (GSE69952, 5 vs 15 months) is still being quantified.
- With HFD mice excluded, panels (d, e) are trends (n = 16). Independent fasting replication (GSE289833, 18-h fast) is pending (script 25).
- FLRT2 binds the N-terminal lectin/olfactomedin region, which the *ADGRL2-212*/*Adgrl2-209* product (7TM + C-tail) lacks.

---

## Figure Z. Genetic regulation of *ADGRL* isoforms and colocalisation with lipid and ligand traits

File: `results/figures/fig8_adgrl_qtl_coloc.{png,pdf}` (scripts 23, 28, 29; Open Targets Platform fine-mapping and colocalisation).

**(a)** *ADGRL2* 3′ locus (chr1, hg38). Top, transcript models (GENCODE v26): full-length *ADGRL2*, *ADGRL2-212*, and a transcript whose first exon (red, 81,988,392–81,988,426) lies in the C-tail region. Middle, fine-mapped credible set of the splicing QTL for this internal exon (GTEx v10 skin, LeafCutter intron 81,988,426–81,990,391; lead rs17472107, PIP = 0.53). Bottom (inverted), credible set of the HDL-cholesterol GWAS signal at the locus (GCST90662894; lead rs3831111). PIP, posterior inclusion probability. Circled, variants in both credible sets.
**(b)** GWAS colocalisation of all *ADGRL1–3* molecular-QTL credible sets (eQTL, sQTL, transcript- and exon-level QTL from GTEx v10, eQTL Catalogue, BrainSeq, CommonMind, ROSMAP, HipSci, BLUEPRINT, TwinsUK). Dot size, maximum COLOC H4 per QTL feature and trait (H4 ≥ 0.5 shown). Blue, lipid/metabolic traits; red, plasma levels of latrophilin pathway proteins (FLRT2, latrophilin-3); grey, other traits.
- **Result:** the *ADGRL2* C-tail internal-exon sQTL colocalises with HDL cholesterol (H4 = 0.96; six QTL credible sets in skin, thyroid, lung and iPSC). *ADGRL2* expression in liver colocalises with HDL phospholipids, liver enzymes (GGT, ALT) and plasma FLRT2 and latrophilin-3 (H4 > 0.97). *ADGRL3* expression colocalises with plasma FLRT2 (H4 = 1.0, 19 QTL credible sets) and, more weakly, triglycerides (H4 = 0.67). No *ADGRL1–3* QTL colocalises with BMI or obesity.

### Notes for the authors (not part of the legend)
- The HDL signal is poorly resolved: its credible set spans ~130 kb with no variant above PIP 0.05, so the variant-level overlap (eCAVIAR CLPP 0.01) is weak even though COLOC H4 is high. Treat it as a shared locus, not a shared causal variant; effect directions are not consistent across HDL studies.
- The plasma FLRT2 and latrophilin-3 signals are protein-level GWAS (pQTL) traits; an *ADGRL3* eQTL colocalising with circulating FLRT2 (a different chromosome) points to receptor–ligand coupling in blood, e.g. complex formation or shedding.
- These are germline QTLs; they show that the C-tail transcript class is genetically regulated and linked to lipid traits, not that fasting or ageing act through it.

## Figure V′. Human and mouse hypothalamus shift toward the *ADGRL2* short isoform with age (single panel)

Fold change in the short : full-length ratio of *ADGRL2* in older vs the youngest age group, for human hypothalamus (GTEx v8; *ADGRL2*-212, vs 20–49 y; magenta diamonds) and mouse hypothalamus (GSE212336; *Adgrl2*-209, vs 3 months; blue circles). Ratios are computed from expression summed over individuals in each group; bars are bootstrap 95% CIs (2,000 resamples of individuals) and P values are two-sided bootstrap. Values > 0 (fold > 1) mean a higher share of the short isoform. n: human 25 / 60 / 117 donors; mouse 9 / 17 / 16 / 6 mice. Same data as Figure V b, d.

## Figure W. Fasting on chow raises the *Adgrl2* short isoform in the arcuate nucleus

**a**, *Adgrl2-209* (short isoform) as a percentage of all *Adgrl2* reads in laser-captured hypothalamic nuclei from male C57BL/6 mice on chow, fed ad libitum (light) or fasted for 24 h (dark). Each point is one mouse. **b**, Per-mouse log2(full-length / short) for *Adgrl2*, centred on the mean of fed mice in the same nucleus; the top axis gives the fold change. Boxes show median and interquartile range; whiskers span the full range. P values are from OLS (fasted vs fed) within each nucleus.

Data: GSE96627 (NuGEN Ovation RNA-Seq V2, 50-bp single-end, 13–21 M reads; all reads quantified with salmon against Ensembl 114 GRCm39). n (fed/fasted): ARC 5/5, PVN 6/5, VMH 3/6.

*Author notes (not for publication):*
- ARC: 9.7% → 17.9% short (Δ +9.6 percentage points, 95% CI 1.9–17.3, P = 0.021; Mann–Whitney P = 0.032; P = 0.045 without the lowest-depth fed mouse, ARC-Fed-1). Among 312 transcriptome-wide 3′-fragment isoforms, *Adgrl2-209* ranks in the top 0.6% for fasting-induced increase (t = 2.87; null median t = −0.12), so this is not a global 3′-bias effect. Total *Adgrl2* and *Flrt2* are unchanged in the ARC.
- PVN and VMH: no change. DMH (n = 9) not yet quantified.
- *Adgrl3-219* is not shown: salmon cannot resolve it from other *Adgrl3* models in 50-bp reads (several samples get 0 reads).
- The fasting response is opposite to the non-significant shift towards full-length in GSE358479 LFD whole hypothalamus (fasted vs refed). Whole-hypothalamus data would dilute an ARC-specific change.

## Figure V. The *ADGRL2* short isoform rises with age in the hypothalamus of humans and mice

**a**, *ADGRL2*-212 (short isoform) as a percentage of all *ADGRL2* expression in human hypothalamus (GTEx v8) by age group. Points are individual donors. **b**, Fold change in the full-length : short ratio relative to donors aged 20–49 y, computed from expression summed over donors; bars are bootstrap 95% CIs (2,000 resamples of donors). **c, d**, The same for *Adgrl2*-209 (the mouse equivalent of human 212) in mouse hypothalamus (GSE212336) at 3, 12–15, 18–21 and 26–28 months; points are individual mice. Boxes show median and interquartile range; whiskers span the full range. P values: in **a** and **c**, OLS of % short on age group (human adjusted for sex, RIN, ischaemic time and Hardy scale; mouse adjusted for sex); in **b** and **d**, two-sided bootstrap.

Data: GTEx v8 transcript TPM. GSE212336 (Hahn et al. 2023): male and female C57BL/6JN; 26–28-month mice are males only. Smart-seq2 full-length libraries, 150-bp paired-end. All reads per sample were quantified with salmon 1.10 against the *Adgrl1–3* transcripts (Ensembl 114 GRCm39); this gives the same *Adgrl2* counts as the whole-transcriptome index. Full-length = complete protein-coding models, as in Figure X.

*Author notes (not for publication):*
- Mouse, pooled reads: 3 mo 4.5% short; 12–15 mo 10.3%; 18–21 mo 9.8%; 26–28 mo 11.8%. Full-length : short falls ×0.36–0.44 vs 3 mo (bootstrap P = 0.026–0.041). Per-mouse log2 ratio falls in every older group (P = 0.014–0.021; trend P = 0.015). Per-mouse % short rises by 4.5–6 percentage points (P = 0.07–0.08 per group; trend 0.23 points per month, P = 0.059).
- Human, the same measures: 20–49 → 60–79 y, ×0.61 (P = 0.0005); +7.6 points short (P = 0.007).
- Same direction in both species; the mouse effect is larger in fold terms, but the mouse short-isoform fraction starts far lower (about 5% vs about 60%).
- Mouse counts are low: about 250 *Adgrl2* reads per sample (median), and 12 of 48 mice have 0 short-isoform reads (5 of 9 at 3 months). Pooled-read fold changes are therefore the primary mouse measure.
- No transcriptome-wide 3′-fragment control was run for mouse (targeted index); the human result passes that control (Figure 4).
- 48 of 55 hypothalamus samples quantified (all 3-month mice included); 7 downloads did not complete within the compute window (SRR21355514, -515, -526, -530, -808, -809, -820).

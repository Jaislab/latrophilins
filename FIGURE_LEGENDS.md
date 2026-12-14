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

## Figure Y. Feeding state lowers hypothalamic *Flrt2* together with the *Adgrl2* short-isoform fraction

File: `results/figures/fig7_flrt2_short_isoform.{png,pdf}` (script 26). Same mice as Figure X b (GSE358479, n = 31).

**(a)** *Flrt2* expression (log2 CPM of summed transcript counts) by diet and feeding state. Points, individual mice; bars, group means.
**(b)** *Adgrl2-209* isoform fraction (transcript counts / *Adgrl2* gene counts) in the same mice.
**(c, d)** Per-mouse relationship between *Flrt2* expression and the *Adgrl2-209* (c) or *Adgrl3-219* (d) isoform fraction. Lines, least-squares fit.
- **Statistics:** in (a, b), *P* is for fasted vs refed from OLS adjusted for diet and sex. In (c, d), *r* is Pearson's correlation; partial *r* is computed on residuals after diet, sex and feeding state. *P* values are nominal.
- **Result:** fasting lowers *Flrt2* (−0.20 log2; *P* = 3.6 × 10⁻⁴; 6th percentile genome-wide) and the *Adgrl2-209* fraction (*P* = 0.04). HFD changes neither *Flrt2* (*P* = 0.58) nor *Adgrl2* gene expression. Across mice, *Flrt2* correlates with the *Adgrl2-209* fraction (*r* = 0.41, *P* = 0.02; partial *r* = 0.31, *P* = 0.08), but not clearly with *Adgrl3-219*.

### Notes for the authors (not part of the legend)
- FLRT2 binds the N-terminal lectin/olfactomedin region, which the *Adgrl2-209* product (7TM + C-tail) lacks. The figure shows co-regulation, not ligand binding to the short form.
- The correlation in (c) is largely carried by the fasting effect; within-group (partial) it is a trend only.
- Replication in the CR / fasting datasets (GSE200820, GSE289833) is pending (script 25).

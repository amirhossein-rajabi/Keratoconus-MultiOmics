# GSE151631: keratoconus vs healthy donor cornea, age- and sex-adjusted DESeq2

Transcriptomic layer of the keratoconus (KC) multi-omics paper. Data: GEO GSE151631, whole-cornea RNA-seq, 19 KC / 7 healthy donor controls.

## What was run (`scripts/01_deseq2_GSE151631_adjusted.R`)
- Genes kept: >=10 counts in >=7 samples -> 16,267 of 26,360 tested.
- **Primary model `~ sex + age + group`** (DESeq2 Wald test, BH FDR<0.05). The simple model `~ group` is run beside it for comparison only.
- **Effect-size cutoff = DESeq2's own threshold test** (`lfcThreshold`, `altHypothesis="greaterAbs"`, H0: |log2FC| <= t), not a post-hoc filter and not "top N".
  t was moved on a 0.25 grid; the t leaving the protein-coding gene count closest to 100 was taken (rule fixed before looking): **t = 2.0 -> 105 genes**.
  The full grid is in `results/lfc_threshold_grid.csv` (e.g. t=1.25 -> 325 genes, t=1.0 -> 508 genes, t=0.5 -> 1,639).
- Shrunken log2FC (apeglm) is reported for ranking only.

## Metadata (the only two covariates)
Age: KC mean 30.5 y (17-69), controls 57.4 y (25-75), Wilcoxon p = 0.0042 -> adjusted. Sex: KC 10 M / 9 F, controls 3 M / 4 F, Fisher p = 1.0 (kept in the model as pre-planned; it changes little).
Overlap of ages is only 25-69 y: 7 of 19 patients are younger than the youngest control (25 y), so age adjustment partly extrapolates.

## Main numbers (see `results/console_log_01_deseq2_GSE151631_adjusted.txt`)
- Adjusted: 5,981 genes FDR<0.05 (3,051 up / 2,930 down; 5,424 protein-coding). Unadjusted: 6,945; in both 5,331; adjusted only 650; unadjusted only 1,614.
- log2FC adjusted vs unadjusted over all tested genes: Pearson r 0.942, Spearman 0.932 (sign differs for 1,541 mostly small-effect genes).
- Selected 105 genes: 104 down / 1 up (AOC1); |log2FC| 2.8-10.2; all 105 same direction and FDR<0.05 in the unadjusted model.
  Sensitivity: African American-only (6 KC vs 4 controls) 100/105 same direction and FDR<0.05; adjusted model without the 4 flagged samples 97/105.
  Same cutoff in the unadjusted model gives 160 genes, 101 shared with the adjusted 105. Overlap with the ARVO list (unadjusted, top 100 by shrunken log2FC): 62/100.

## For Gephi / Cytoscape (`results/string_preview/`)
`gephi_nodes_all_targets.csv` (159 genes: 104 transcriptomic + 55 protein-coding genomic, with layer, GWAS/ClinVar source, log2FC, FDR) and
`gephi_edges_string0.7_no_text_mining.csv` (14 edges, STRING 12.0, combined score >=0.70 recomputed without text mining). This is a **preview**
made with the same script as the ARVO abstract (`scripts/02_string_network_hubs_reactome.py`): 18 of 159 genes are connected, hubs CXCL8 and IL1B only.
Run the final network, hubs and enrichment in Gephi as planned; the small connected component is a property of the 0.70, no-text-mining setting.

## Read before using
- The selected list is almost entirely **down** in KC (104/105) and made of stress / immediate-early / cytokine genes (CXCL8, FOSL1, ATF3, DUSP5, HSPA6, IL1A ...).
  This can reflect handling of donor corneas rather than disease; 3 of 7 controls (LE4C, DN5487, DN5511) and KC406 are flagged by the QC distance rule (kept).
- Ancestry is nearly collinear with disease (Middle Eastern 12 KC / 0 controls; European American 0 / 3), so it cannot be adjusted for; only the African American-only check addresses it.
- 16 of the 105 selected genes have baseMean < 50.
- Genomic layer (GWAS p<5e-8 + ClinVar >=2 submitters): 96 entities, 95 GWAS and 1 ClinVar (RET); 55 protein-coding genes entered STRING; 47 were tested here, 15 (32 %) are DEGs, i.e. not more than the base rate (37 %).
- `results/DESeq2_all_genes_adjusted_and_unadjusted.csv` has every tested gene with both models side by side.

# GSE77938: pre-analysis notes (QC stage, no differential expression run yet)

Date: 2026-12-04. Status: **QC done, waiting for approval before DESeq2.**

## Dataset (source: GEO GSE77938; Kabza et al., Eur J Hum Genet 2017, PMID 28145428)
- 50 whole corneas, RNA-seq (Illumina HiSeq 1500, paired-end): 25 keratoconus (KTCN) and 25 non-KTCN.
- Two sequencing experiments: discovery (8 KC + 8 non-KC, about 100 M counted reads each) and replication (17 + 17, about 48 M each). Group is perfectly balanced inside each set, so the model is `~ study + group`.
- KC corneas: unrelated Polish patients, keratoplasty. **Controls are not healthy corneas**: they came from patients referred for corneal transplantation for other reasons (bullous keratopathy, corneal scarring, perforations, ulcers). Call them "non-KC controls (other corneal disease)", never "healthy".
- GEO holds no age or sex. The paper states that clinical characteristics are in its Supplementary Table 1 (age, sex per individual): **this file is needed before the final model** (download from the journal page and place it in `data_meta/`).

## QC result (scripts/01_qc_GSE77938.R)
- 60,387 genes in the count files; 24,492 kept with >=10 counts in >=25 samples (15,755 protein-coding).
- PC1 = 58% of variance in the top 500 variable genes; R2 with group 0.62, with set 0.08. PC3, PC4, PC6 are partly set-related (R2 0.13 to 0.17): the study term is needed.
- Flags by pre-fixed technical criteria (low library size, or distance robust z > 3.5 within set): KR_51 (z = 4.9) and KR_56 (z = 3.6), both discovery non-KC, normal library size. Flagged, **not removed**.

## Sex inferred from expression (scripts/02_infer_sex_GSE77938.R)
- XIST vs Y-chromosome genes gives a clear call for every sample (smallest margin 4.2 log2 units).
- non-KC: 16 F / 9 M; KC: 8 F / 17 M; Fisher exact p = 0.0465. This is an imbalance, and PC2 (8.6% of variance) is sex (R2 = 0.72).
- It is an inferred QC variable, not clinical metadata. Sex-linked genes (XIST, Y genes) will otherwise appear as KC-vs-control differences.

## Proposed analysis (needs approval)
1. Model: `~ study + sex + group` (add `age` when Supplementary Table 1 is available).
2. DESeq2 Wald test, BH FDR; low-count filter as above; protein-coding genes only for the final list.
3. Cutoff: FDR < 0.05 plus a |log2FC| cutoff chosen on a fixed grid (0.5, 0.585, 0.75, 1, 1.25, 1.5, 2): the smallest value that gives <= 300 protein-coding genes. The whole grid with counts goes into the supplement, and Methods state that the cutoff was set to cap the list size.
4. Sensitivity: unadjusted model, discovery-only and replication-only fold-change agreement.
5. Decide whether to drop chrX/chrY genes from the final list.

## Limitations to carry into the paper
Controls have other corneal diseases; whole-cornea bulk tissue (cell composition differs between scarred, edematous and keratoconic corneas); advanced keratoplasty cases; single country; two sequencing batches with different depth; age unknown until Supplementary Table 1; sex inferred.

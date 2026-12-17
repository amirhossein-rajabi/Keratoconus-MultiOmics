# KeratoconusMultiOmics

Genomic (GWAS Catalog + ClinVar RET/WNT1) and transcriptomic (GSE151631, FDR<0.05 and |log2FC|>1; 2,582 genes) layers of keratoconus joined in a STRING v12.5 network (no text mining, score >= 0.40); hubs = top 10 % in degree, closeness and betweenness; hub direction validated in GSE77938; ORA with Reactome and GO BP.

Run `bash run_all.sh` from the repository root (see script comments). Final results: `results/`, figures: `figures/`, tables: `tables/`, manuscript: `manuscript/`, notes: `notes/NOTES_fa.md`.
GSE112155 and the A-intersect-B design were evaluated and not used (scripts 06, 07; see manuscript Methods and Results).

Previous design (103 shared genes) is retained only in git history.

#!/usr/bin/env bash
# Runs the whole analysis from the raw inputs. Run from the repository root.
set -euo pipefail
export KC_ROOT="$(pwd)"
python3 scripts/01_prepare_inputs.py             # HGNC mapping, genomic layer (GWAS Catalog + ClinVar RET/WNT1)
Rscript scripts/02_differential_expression.R     # DESeq2 GSE151631 and GSE77938, QC, PCA, cohort statistics
Rscript scripts/06_deseq2_GSE112155.R            # DESeq2 GSE112155 (evaluated, not used for validation)
python3 scripts/02b_select_transcriptomic_layer.py  # FINAL layer: GSE151631, FDR<0.05 & |log2FC|>1 -> 2,582 genes
Rscript scripts/02c_robustness_transcriptomic_layer.R # re-analyses and leave-one-out of the layer (~6 min)
python3 scripts/03a_fetch_string.py              # STRING v12.5 (needs internet; output already in data/string/)
python3 scripts/03_network_and_enrichment.py     # network, 3-measure hubs, modules, validation in GSE77938, ORA, Gephi tables
python3 scripts/04_figures_and_tables.py         # Figures 1, 2, 4; Tables 1-3; Supplementary_Tables.xlsx
python3 scripts/04b_figure3_network.py          # Figure 3 (network drawn in code)
python3 scripts/05_build_manuscript_content.py   # manuscript text from the result files
(cd manuscript && node build_docx.js)            # Methods_and_Results_KeratoconusMultiOmics.docx
# Exploratory design evaluation (scenario 1, GSE112155 validation): MODE=AB C_CUT=0.5 python3 scripts/07_scenario1_network_and_validation.py

# 02b_select_transcriptomic_layer.py
# Final design (decided 2026-12-15): the transcriptomic layer is taken from the discovery dataset GSE151631 alone; GSE77938 is used only for validation.
#   Layer rule   protein-coding genes with FDR < 0.05 (DESeq2, adjusted for sex and age) and |log2FC| > C_CUT in GSE151631
#   C_CUT = 1.0  (two-fold change; a conventional threshold fixed in advance; it is NOT tuned to a gene number and keeps up and down genes reasonably balanced)
#   Validation   direction of change of the layer genes and of the hub genes in GSE77938 (no gene is selected from GSE77938)
# Also writes the evaluation of the third dataset GSE112155 (correlations of log2FC between datasets), which was examined and not used.
import os
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(os.environ.get("KC_ROOT", ".")).resolve(); D = ROOT / "results/02_deseq2"; C_CUT = 1.0
def pc(f, sym="hgnc_symbol"):
    d = pd.read_csv(D / f); d = d[d.protein_coding.fillna(False).astype(bool) & d[sym].notna()].sort_values("baseMean", ascending=False).drop_duplicates(sym); return d.set_index(sym)
A, B, C = pc("DESeq2_GSE151631_all_tested_genes.csv"), pc("DESeq2_GSE77938_all_tested_genes.csv"), pc("DESeq2_GSE112155_all_tested_genes.csv")
T = A[["baseMean", "log2FC", "padj"]].rename(columns={"baseMean": "baseMean_A", "log2FC": "log2FC_A", "padj": "padj_A"})
for c in ["baseMean", "log2FC", "padj"]: T[c + "_B"] = B[c].reindex(T.index)
T["sig_A"] = T.padj_A < 0.05; T["B_tested"] = T.log2FC_B.notna()
T["B_same_direction"] = np.where(T.B_tested, np.sign(T.log2FC_A) == np.sign(T.log2FC_B), np.nan)
T["B_FDR05_same_direction"] = T.B_tested & (T.padj_B < 0.05) & (np.sign(T.log2FC_A) == np.sign(T.log2FC_B))
T.index.name = "hgnc_symbol"; T.reset_index().to_csv(D / "genes_tested_GSE151631_with_B.csv", index=False)
L = T[T.sig_A & (T.log2FC_A.abs() > C_CUT)].copy(); L["direction"] = np.where(L.log2FC_A > 0, "up", "down")
L.reset_index().to_csv(D / "transcriptomic_layer_GSE151631.csv", index=False)
rows = []
for c in [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0]:
    t = T[T.sig_A & (T.log2FC_A.abs() > c)]; b = t[t.B_tested]
    rows.append(dict(cutoff_abs_log2FC=c, n_genes=len(t), n_up=int((t.log2FC_A > 0).sum()), n_down=int((t.log2FC_A < 0).sum()), fraction_up=round((t.log2FC_A > 0).mean(), 3),
                     n_tested_in_B=len(b), pct_same_direction_in_B=round(100 * b.B_same_direction.astype(float).mean(), 1), pct_FDR05_same_direction_in_B=round(100 * b.B_FDR05_same_direction.mean(), 1)))
pd.DataFrame(rows).to_csv(D / "layer_cutoff_grid_GSE151631.csv", index=False); print(pd.DataFrame(rows).to_string(index=False))
print(f"layer: {len(L)} genes (up {(L.direction=='up').sum()}, down {(L.direction=='down').sum()}); tested in B {int(L.B_tested.sum())}; same direction in B {int(L.B_same_direction.sum())}")
J = pd.concat([A.log2FC, B.log2FC, C.log2FC], axis=1, keys=["GSE151631", "GSE77938", "GSE112155"]).dropna()
cor = J.corr(method="spearman").round(3); cor.to_csv(D / "cross_dataset_log2FC_spearman.csv"); print(f"\nSpearman correlation of log2FC over {len(J)} protein-coding genes tested in all three datasets:\n", cor)

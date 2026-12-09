# 01_deseq2_GSE151631_adjusted.R
# Main-paper transcriptomic layer: keratoconus (KC) vs healthy donor corneas, GEO GSE151631 (RNA-seq, 19 KC / 7 controls).
#
# PRIMARY model : ~ sex + age + group      (age and sex adjusted; the planned approach)
# COMPARISON    : ~ group                  (simple model, no covariates) - reported side by side, never mixed
#
# Rules fixed BEFORE looking at the results
#   1. Genes: >=10 counts in >= (smallest group size = 7) samples.
#   2. Test: DESeq2 Wald test, Benjamini-Hochberg FDR < 0.05.
#   3. Effect-size cutoff: NOT a post-hoc filter and NOT "top N". DESeq2's own threshold test is used
#      (results(..., lfcThreshold = t, altHypothesis = "greaterAbs"), H0: |log2FC| <= t), so the FDR already accounts
#      for the cutoff. t is moved on a 0.25 grid and the t that leaves the number of PROTEIN-CODING genes closest to
#      100 is taken (ties -> larger t). Protein-coding only, because STRING / Gephi / Cytoscape work on proteins.
#   4. Shrunken log2FC (apeglm) is reported for ranking and plots only; tests use the unshrunken estimate.
#   5. Sensitivity (never changes the selection): unadjusted model, African American-only samples, and the primary model
#      without the 4 samples flagged by the distance rule.
suppressMessages({library(DESeq2); library(apeglm)})
set.seed(1)
CNT  <- Sys.getenv("KC_COUNTS", "/home/claude/kc/data/GSE151631_Raw.counts.csv.gz")
META <- Sys.getenv("KC_META",   "data_meta/GSE151631_samples.csv")
GFF  <- Sys.getenv("KC_GFF",    "/home/claude/kc/data/GSE77938_annotations.gff3.gz")   # only used as a symbol -> biotype table
ARVO <- Sys.getenv("KC_ARVO_TOP", "/mnt/user-data/outputs/ARVO_conference/results/top100_protein_coding_genes.csv")
OUT  <- Sys.getenv("KC_OUT",    "GSE151631/results")
TARGET_N <- 100; ALPHA <- 0.05
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- data ---------------------------------------------------------------------------------------------------------
raw  <- read.csv(CNT, check.names = FALSE)
cnt  <- rowsum(as.matrix(raw[, -1]), group = raw$Gene)                       # 2 duplicated symbols: counts summed
meta <- read.csv(META, stringsAsFactors = FALSE); rownames(meta) <- meta$colname
cnt  <- round(cnt[, meta$colname]); storage.mode(cnt) <- "integer"
meta$group <- factor(meta$group, levels = c("CTRL", "KC")); meta$sex <- factor(meta$sex)
meta$age <- as.numeric(meta$age); meta$age10 <- meta$age / 10
cat("samples:", paste(names(table(meta$group)), table(meta$group), collapse = " / "), "\n")
cat(sprintf("age KC mean %.1f (%d-%d) | controls mean %.1f (%d-%d) | Wilcoxon p = %.4f\n",
            mean(meta$age[meta$group == "KC"]), min(meta$age[meta$group == "KC"]), max(meta$age[meta$group == "KC"]),
            mean(meta$age[meta$group == "CTRL"]), min(meta$age[meta$group == "CTRL"]), max(meta$age[meta$group == "CTRL"]),
            wilcox.test(age ~ group, data = meta, exact = FALSE)$p.value))
cat("sex (M/F) KC", paste(table(meta$sex[meta$group == "KC"])[c("M", "F")], collapse = "/"), "| controls",
    paste(table(meta$sex[meta$group == "CTRL"])[c("M", "F")], collapse = "/"),
    sprintf("| Fisher p = %.3f\n", fisher.test(table(meta$group, meta$sex))$p.value))
lo <- min(meta$age[meta$group == "CTRL"]); hi <- max(meta$age[meta$group == "KC"])
cat(sprintf("age overlap of the two groups: %d-%d y; KC patients below the youngest control (%d y): %d of 19; controls above the oldest KC (%d y): %d of 7\n",
            lo, hi, lo, sum(meta$age[meta$group == "KC"] < lo), hi, sum(meta$age[meta$group == "CTRL"] > hi)))
min_n <- min(table(meta$group)); keep <- rowSums(cnt >= 10) >= min_n
cat(sprintf("filter: %d of %d genes kept\n", sum(keep), nrow(cnt)))

## ---- biotype lookup -----------------------------------------------------------------------------------------------
g <- readLines(gzfile(GFF)); g <- g[!grepl("^#", g)]
f <- strsplit(g, "\t"); f <- f[vapply(f, function(x) length(x) >= 9 && x[3] == "gene", logical(1))]; at <- vapply(f, `[`, "", 9)
ann <- data.frame(symbol = ifelse(grepl("Name=", at), sub(".*Name=([^;]+).*", "\\1", at), NA),
                  biotype = ifelse(grepl("Biotype=", at), sub(".*Biotype=([^;]+).*", "\\1", at), NA), stringsAsFactors = FALSE)
ann <- ann[!is.na(ann$symbol), ]; ann <- ann[order(ann$biotype != "protein_coding"), ]; ann <- ann[!duplicated(ann$symbol), ]

## ---- sample QC flags (flag only; computed on the primary model's vst) -------------------------------------------------
fit <- function(m, design, k = NULL) {
  c <- cnt[, rownames(m)]; k <- if (is.null(k)) rowSums(c >= 10) >= min(table(m$group)) else k
  DESeq(DESeqDataSetFromMatrix(c[k, ], m, design), quiet = TRUE)
}
dds <- fit(meta, ~ sex + age10 + group, keep)
cat("coefficients:", paste(resultsNames(dds), collapse = ", "), "\n")
X <- assay(vst(dds, blind = TRUE)); D <- as.matrix(dist(t(X))); md <- rowSums(D) / (ncol(D) - 1)
qc <- data.frame(sample = colnames(X), group = meta$group, age = meta$age, sex = meta$sex, lib_size_M = colSums(cnt) / 1e6,
                 dist_robust_z = (md - median(md)) / mad(md))
qc$flag_far <- qc$dist_robust_z > 3.5; qc$flag_low_library <- qc$lib_size_M < 0.25 * median(qc$lib_size_M)
write.csv(qc, file.path(OUT, "qc_sample_metrics.csv"), row.names = FALSE)
flag <- qc$sample[qc$flag_far | qc$flag_low_library]; cat("flagged samples (kept in the primary analysis):", paste(flag, collapse = ", "), "\n")

## ---- primary (adjusted) and comparison (unadjusted) fits --------------------------------------------------------------
dds_un <- fit(meta, ~ group, keep)
res_adj <- results(dds, name = "group_KC_vs_CTRL"); res_un <- results(dds_un, name = "group_KC_vs_CTRL")
shr_adj <- lfcShrink(dds, coef = "group_KC_vs_CTRL", type = "apeglm", res = res_adj, quiet = TRUE)
shr_un  <- lfcShrink(dds_un, coef = "group_KC_vs_CTRL", type = "apeglm", res = res_un, quiet = TRUE)
tab <- data.frame(gene = rownames(res_adj), baseMean = res_adj$baseMean, log2FC = res_adj$log2FoldChange, lfcSE = res_adj$lfcSE,
                  lfc_shrunk = shr_adj$log2FoldChange, pvalue = res_adj$pvalue, padj = res_adj$padj,
                  log2FC_unadj = res_un$log2FoldChange, lfc_shrunk_unadj = shr_un$log2FoldChange, padj_unadj = res_un$padj)
tab$biotype <- ann$biotype[match(tab$gene, ann$symbol)]; pc <- tab$biotype %in% "protein_coding"
sig <- !is.na(tab$padj) & tab$padj < ALPHA; sig_un <- !is.na(tab$padj_unadj) & tab$padj_unadj < ALPHA
cat(sprintf("\nPRIMARY (age+sex adjusted): tested %d | FDR<0.05 %d (up %d / down %d) | protein-coding %d\n", nrow(tab), sum(sig),
            sum(sig & tab$log2FC > 0), sum(sig & tab$log2FC < 0), sum(sig & pc)))
cat(sprintf("UNADJUSTED               : FDR<0.05 %d | in both models %d | adjusted only %d | unadjusted only %d\n", sum(sig_un), sum(sig & sig_un),
            sum(sig & !sig_un), sum(!sig & sig_un)))
ok <- !is.na(tab$log2FC) & !is.na(tab$log2FC_unadj)
cat(sprintf("log2FC adjusted vs unadjusted (all %d tested genes): Pearson r = %.3f, Spearman rho = %.3f; sign differs for %d genes\n", sum(ok),
            cor(tab$log2FC[ok], tab$log2FC_unadj[ok]), cor(tab$log2FC[ok], tab$log2FC_unadj[ok], method = "spearman"),
            sum(sign(tab$log2FC[ok]) != sign(tab$log2FC_unadj[ok]))))

## ---- effect-size cutoff: DESeq2 threshold test on a grid ------------------------------------------------------------
grid <- do.call(rbind, lapply(seq(0, 4, by = 0.25), function(t) {
  r  <- results(dds, name = "group_KC_vs_CTRL", lfcThreshold = t, altHypothesis = "greaterAbs")
  ru <- results(dds_un, name = "group_KC_vs_CTRL", lfcThreshold = t, altHypothesis = "greaterAbs")
  s <- !is.na(r$padj) & r$padj < ALPHA; su <- !is.na(ru$padj) & ru$padj < ALPHA
  data.frame(t = t, adj_threshold_test_all = sum(s), adj_threshold_test_proteincoding = sum(s & pc),
             adj_posthoc_proteincoding = sum(sig & pc & abs(tab$log2FC) > t), unadj_threshold_test_proteincoding = sum(su & pc))
}))
print(grid, row.names = FALSE)
write.csv(grid, file.path(OUT, "lfc_threshold_grid.csv"), row.names = FALSE)
d <- abs(grid$adj_threshold_test_proteincoding - TARGET_N); t_sel <- max(grid$t[d == min(d)])
cat(sprintf("\nselected cutoff t = %.2f (|log2FC| > %.2f tested by DESeq2, FDR<0.05) -> %d protein-coding genes\n", t_sel, t_sel,
            grid$adj_threshold_test_proteincoding[grid$t == t_sel]))
rt <- results(dds, name = "group_KC_vs_CTRL", lfcThreshold = t_sel, altHypothesis = "greaterAbs")
tab$padj_thresholdtest <- rt$padj; tab$pvalue_thresholdtest <- rt$pvalue
sel <- !is.na(tab$padj_thresholdtest) & tab$padj_thresholdtest < ALPHA & pc
top <- tab[sel, ]; top$direction <- ifelse(top$log2FC > 0, "up", "down"); top <- top[order(-abs(top$lfc_shrunk)), ]
cat(sprintf("selected: %d genes | up %d / down %d | |log2FC| range %.2f-%.2f | baseMean median %.0f, min %.0f, <50: %d\n", nrow(top),
            sum(top$direction == "up"), sum(top$direction == "down"), min(abs(top$log2FC)), max(abs(top$log2FC)), median(top$baseMean),
            min(top$baseMean), sum(top$baseMean < 50)))
cat("direction concordant with the unadjusted model:", sum(sign(top$log2FC) == sign(top$log2FC_unadj)), "of", nrow(top),
    "| FDR<0.05 also in the unadjusted model:", sum(!is.na(top$padj_unadj) & top$padj_unadj < ALPHA), "\n")
un_sel <- {ru <- results(dds_un, name = "group_KC_vs_CTRL", lfcThreshold = t_sel, altHypothesis = "greaterAbs")
           rownames(ru)[!is.na(ru$padj) & ru$padj < ALPHA & rownames(ru) %in% tab$gene[pc]]}
cat(sprintf("same cutoff in the unadjusted model: %d genes; overlap with the adjusted selection %d (Jaccard %.2f)\n", length(un_sel),
            length(intersect(un_sel, top$gene)), length(intersect(un_sel, top$gene)) / length(union(un_sel, top$gene))))
if (file.exists(ARVO)) { a <- read.csv(ARVO)$gene
  cat(sprintf("overlap with the ARVO unadjusted top-100 list (ranked by shrunken log2FC): %d of %d\n", length(intersect(a, top$gene)), length(a))) }

## ---- sensitivity (does not change the selection) ---------------------------------------------------------------------
sens <- function(samples, design, tag) {
  m <- meta[samples, ]; m$group <- droplevels(m$group); d <- fit(m, design)
  r <- as.data.frame(results(d, name = "group_KC_vs_CTRL"))[top$gene, ]
  ok <- !is.na(r$padj) & r$padj < ALPHA & sign(r$log2FoldChange) == sign(top$log2FC)
  cat(sprintf("%-34s n=%d (KC %d / ctrl %d): same direction & FDR<0.05 for %d of %d; same direction %d; not testable %d\n", tag, nrow(m),
              sum(m$group == "KC"), sum(m$group == "CTRL"), sum(ok), nrow(top), sum(sign(r$log2FoldChange) == sign(top$log2FC), na.rm = TRUE), sum(is.na(r$log2FoldChange))))
  ok
}
top$sens_unadjusted <- !is.na(top$padj_unadj) & top$padj_unadj < ALPHA & sign(top$log2FC_unadj) == sign(top$log2FC)
top$sens_AA_only    <- sens(rownames(meta)[meta$ancestry == "African American"], ~ group, "African American only")
top$sens_drop_flagged <- sens(setdiff(rownames(meta), flag), ~ sex + age10 + group, "age+sex model without flagged")
cat("unadjusted model: same direction & FDR<0.05 for", sum(top$sens_unadjusted), "of", nrow(top), "\n")

## ---- write ------------------------------------------------------------------------------------------------------------
write.csv(tab[order(tab$padj), ], file.path(OUT, "DESeq2_all_genes_adjusted_and_unadjusted.csv"), row.names = FALSE)
write.csv(top, file.path(OUT, "selected_protein_coding_DEGs.csv"), row.names = FALSE)
writeLines(rownames(res_adj), file.path(OUT, "tested_genes_background.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_deseq2.txt"))

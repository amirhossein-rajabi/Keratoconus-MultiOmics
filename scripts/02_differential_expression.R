# 02_differential_expression.R
# Transcriptomic layer: genes differentially expressed in keratoconus (KC) in BOTH of two independent bulk RNA-seq corneal datasets.
#   Dataset A  GSE151631  19 KC / 7 healthy donor corneas (age, sex, ancestry known)      design ~ sex + age10 + group
#   Dataset B  GSE77938   25 KC / 25 non-KC corneas, two sequencing batches (discovery 8+8, replication 17+17); no age/sex deposited
#                                                                                       design ~ batch + group
# Pre-specified analysis plan (fixed in this script before the shared set was inspected)
#   Filter       >= 10 raw counts in >= n samples, n = size of the smaller group of the dataset
#   Test         DESeq2 Wald test (unshrunk log2FC, positive = higher in KC), Benjamini-Hochberg FDR < 0.05
#   Gene identity HGNC approved symbols (protein-coding genes only); several rows per symbol -> row with the larger baseMean
#   Shared DEG   FDR < 0.05 in both datasets, same direction, and |log2FC| > c in both datasets
#   Cutoff c     strictest value c on the grid 0.25, 0.30, ..., 2.00 for which the shared set holds at least TARGET_N = 100 genes
#   Sensitivity  evaluated for the final shared set only (never used for selection); see the sensitivity block below
# Run from the repository root (after 01_prepare_inputs.py):  KC_ROOT=$(pwd) Rscript scripts/02_differential_expression.R
suppressMessages(library(DESeq2))
set.seed(20261212)
ROOT <- Sys.getenv("KC_ROOT", "."); setwd(ROOT)
OUT <- "results/02_deseq2"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sink(file.path(OUT, "console_log.txt"), split = TRUE)
ALPHA <- 0.05; MIN_COUNT <- 10; TARGET_N <- 100; GRID <- seq(0.25, 2, by = 0.05)
smap <- read.csv("results/01_inputs/symbol_map_count_matrix.csv", stringsAsFactors = FALSE)
emap <- read.csv("results/01_inputs/ensembl_to_hgnc.csv", stringsAsFactors = FALSE)

fit <- function(cnt, m, design) {
  m$group <- droplevels(m$group); cc <- cnt[, rownames(m)]
  k <- rowSums(cc >= MIN_COUNT) >= min(table(m$group))
  DESeq(DESeqDataSetFromMatrix(cc[k, ], m, design), quiet = TRUE)
}
qc_table <- function(dds, cnt, m, extra) {
  X <- assay(vst(dds, blind = TRUE)); D <- as.matrix(dist(t(X))); md <- rowSums(D) / (ncol(D) - 1)
  qc <- data.frame(sample = colnames(X), group = m$group, extra, library_size_M = colSums(cnt[, colnames(X)]) / 1e6,
                   dist_robust_z = (md - median(md)) / mad(md))
  qc$flag_far <- qc$dist_robust_z > 3.5; qc$flag_low_library <- qc$library_size_M < 0.25 * median(qc$library_size_M)
  top <- order(apply(X, 1, var), decreasing = TRUE)[1:500]; pc <- prcomp(t(X[top, ]), center = TRUE, scale. = FALSE); ve <- pc$sdev^2 / sum(pc$sdev^2)
  list(qc = qc, flag = qc$sample[qc$flag_far | qc$flag_low_library], pc = pc, ve = ve)
}
res_table <- function(dds, coef = "group_KC_vs_CTRL") {
  r <- results(dds, name = coef, alpha = ALPHA)
  data.frame(gene = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange, lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj, stringsAsFactors = FALSE)
}
dedupe <- function(tab) { tab <- tab[tab$protein_coding & !is.na(tab$hgnc_symbol), ]; tab <- tab[order(-tab$baseMean), ]; tab[!duplicated(tab$hgnc_symbol), ] }

## ============================== Dataset A: GSE151631 =========================================================================
raw  <- read.csv("data/geo/GSE151631_Raw.counts.csv.gz", check.names = FALSE)
cntA <- rowsum(as.matrix(raw[, -1]), group = raw$Gene)
metaA <- read.csv("data/geo/GSE151631_sample_metadata.csv", stringsAsFactors = FALSE); rownames(metaA) <- metaA$colname
cntA <- round(cntA[, metaA$colname]); storage.mode(cntA) <- "integer"
metaA$group <- factor(metaA$group, levels = c("CTRL", "KC")); metaA$sex <- factor(metaA$sex, levels = c("F", "M"))
metaA$age <- as.numeric(metaA$age); metaA$age10 <- metaA$age / 10
kc <- metaA$group == "KC"; ct <- !kc
st <- c(n_KC = sum(kc), n_ctrl = sum(ct), age_KC_mean = mean(metaA$age[kc]), age_KC_sd = sd(metaA$age[kc]), age_KC_median = median(metaA$age[kc]),
        age_KC_min = min(metaA$age[kc]), age_KC_max = max(metaA$age[kc]), age_ctrl_mean = mean(metaA$age[ct]), age_ctrl_sd = sd(metaA$age[ct]),
        age_ctrl_median = median(metaA$age[ct]), age_ctrl_min = min(metaA$age[ct]), age_ctrl_max = max(metaA$age[ct]),
        age_wilcoxon_p = wilcox.test(age ~ group, data = metaA, exact = FALSE)$p.value, age_ttest_p = t.test(age ~ group, data = metaA)$p.value,
        male_KC = sum(metaA$sex[kc] == "M"), female_KC = sum(metaA$sex[kc] == "F"), male_ctrl = sum(metaA$sex[ct] == "M"), female_ctrl = sum(metaA$sex[ct] == "F"),
        sex_fisher_p = fisher.test(table(metaA$group, metaA$sex))$p.value)
known <- metaA$ancestry != "Unknown"; tab_anc <- table(metaA$group[known], metaA$ancestry[known]); st["ancestry_fisher_p"] <- fisher.test(tab_anc)$p.value
lo <- min(metaA$age[ct]); hi <- min(max(metaA$age[kc]), max(metaA$age[ct]))
st["age_overlap_low"] <- lo; st["age_overlap_high"] <- hi
write.csv(data.frame(statistic = names(st), value = as.numeric(st)), file.path(OUT, "cohort_statistics_GSE151631.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(tab_anc), file.path(OUT, "ancestry_by_group_GSE151631.csv")); print(round(st, 4)); print(tab_anc)
cat(sprintf("\n[A] GSE151631: KC %d, controls %d; count-matrix rows %d\n", sum(kc), sum(ct), nrow(cntA)))
ddsA <- fit(cntA, metaA, ~ sex + age10 + group); cat("[A] genes tested:", nrow(ddsA), "| coefficients:", paste(resultsNames(ddsA), collapse = ", "), "\n")
qA <- qc_table(ddsA, cntA, metaA, metaA[, c("age", "sex", "ancestry")]); cat("[A] QC-flagged samples (kept in the primary analysis):", paste(qA$flag, collapse = ", "), "\n")
write.csv(qA$qc, file.path(OUT, "qc_samples_GSE151631.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(qA$pc$x), qA$pc$x[, 1:4], group = metaA$group, age = metaA$age, sex = metaA$sex, ancestry = metaA$ancestry),
          file.path(OUT, "pca_coordinates_GSE151631.csv"), row.names = FALSE)
write.csv(data.frame(PC = paste0("PC", 1:4), variance_explained = qA$ve[1:4], r_group = sapply(1:4, function(i) cor(qA$pc$x[, i], as.numeric(kc))),
                     r_age = sapply(1:4, function(i) cor(qA$pc$x[, i], metaA$age))), file.path(OUT, "pca_summary_GSE151631.csv"), row.names = FALSE)
tabA <- res_table(ddsA); i <- match(tabA$gene, smap$count_matrix_symbol)
tabA$hgnc_symbol <- smap$hgnc_symbol[i]; tabA$protein_coding <- smap$locus_group[i] %in% "protein-coding gene"
cat(sprintf("[A] FDR<0.05: %d (up %d / down %d); protein-coding %d\n", sum(tabA$padj < ALPHA, na.rm = TRUE), sum(tabA$padj < ALPHA & tabA$log2FC > 0, na.rm = TRUE),
            sum(tabA$padj < ALPHA & tabA$log2FC < 0, na.rm = TRUE), sum(tabA$padj < ALPHA & tabA$protein_coding, na.rm = TRUE)))
write.csv(tabA, file.path(OUT, "DESeq2_GSE151631_all_tested_genes.csv"), row.names = FALSE)

## ============================== Dataset B: GSE77938 ==========================================================================
ln <- readLines(gzfile("data/geo/GSE77938_series_matrix.txt.gz")); sp <- function(x) gsub('"', "", strsplit(x, "\t")[[1]][-1])
ch <- lapply(grep("^!Sample_characteristics_ch1", ln, value = TRUE), sp)
metaB <- data.frame(sample = sp(grep("^!Sample_title", ln, value = TRUE)), gsm = sp(grep("^!Sample_geo_accession", ln, value = TRUE)),
                    state = sub("disease state: ", "", ch[[1]]), batch = sub("study: ", "", ch[[2]]), stringsAsFactors = FALSE)
rownames(metaB) <- metaB$sample
stopifnot(all(ifelse(grepl("^KC_", metaB$sample), "KTCN", "non-KTCN") == metaB$state))        # file names agree with GEO annotation
d1 <- read.delim(gzfile("data/geo/GSE77938_discovery_gene_counts.txt.gz"), row.names = 1, check.names = FALSE)
d2 <- read.delim(gzfile("data/geo/GSE77938_replication_gene_counts.txt.gz"), row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(d1), rownames(d2))); cntB <- as.matrix(cbind(d1, d2)); cntB <- round(cntB[, metaB$sample]); storage.mode(cntB) <- "integer"
metaB$group <- factor(ifelse(metaB$state == "KTCN", "KC", "CTRL"), levels = c("CTRL", "KC")); metaB$batch <- factor(metaB$batch)
rownames(metaB) <- metaB$sample
cat(sprintf("\n[B] GSE77938: KC %d, non-KC %d; batches: %s; Ensembl rows %d\n", sum(metaB$group == "KC"), sum(metaB$group == "CTRL"),
            paste(names(table(metaB$batch)), table(metaB$batch), collapse = ", "), nrow(cntB)))
print(table(metaB$batch, metaB$group))
write.csv(metaB[, c("sample", "gsm", "state", "batch", "group")], file.path(OUT, "sample_table_GSE77938.csv"), row.names = FALSE)
ddsB <- fit(cntB, metaB, ~ batch + group); cat("[B] genes tested:", nrow(ddsB), "| coefficients:", paste(resultsNames(ddsB), collapse = ", "), "\n")
qB <- qc_table(ddsB, cntB, metaB, metaB[, "batch", drop = FALSE]); cat("[B] QC-flagged samples (kept in the primary analysis):", paste(qB$flag, collapse = ", "), "\n")
write.csv(qB$qc, file.path(OUT, "qc_samples_GSE77938.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(qB$pc$x), qB$pc$x[, 1:4], group = metaB$group, batch = metaB$batch), file.path(OUT, "pca_coordinates_GSE77938.csv"), row.names = FALSE)
write.csv(data.frame(PC = paste0("PC", 1:4), variance_explained = qB$ve[1:4], r_group = sapply(1:4, function(i) cor(qB$pc$x[, i], as.numeric(metaB$group == "KC"))),
                     r_batch = sapply(1:4, function(i) cor(qB$pc$x[, i], as.numeric(metaB$batch == levels(metaB$batch)[2])))), file.path(OUT, "pca_summary_GSE77938.csv"), row.names = FALSE)
tabB <- res_table(ddsB); j <- match(tabB$gene, emap$ensembl_gene_id)
tabB$ensembl_id <- tabB$gene; tabB$hgnc_symbol <- emap$hgnc_symbol[j]; tabB$protein_coding <- emap$locus_group[j] %in% "protein-coding gene"
cat(sprintf("[B] FDR<0.05: %d (up %d / down %d); protein-coding %d\n", sum(tabB$padj < ALPHA, na.rm = TRUE), sum(tabB$padj < ALPHA & tabB$log2FC > 0, na.rm = TRUE),
            sum(tabB$padj < ALPHA & tabB$log2FC < 0, na.rm = TRUE), sum(tabB$padj < ALPHA & tabB$protein_coding, na.rm = TRUE)))
write.csv(tabB, file.path(OUT, "DESeq2_GSE77938_all_tested_genes.csv"), row.names = FALSE)

## ============================== Shared DEGs ==================================================================================
A <- dedupe(tabA); B <- dedupe(tabB)
M <- merge(A[, c("hgnc_symbol", "baseMean", "log2FC", "lfcSE", "padj")], B[, c("hgnc_symbol", "baseMean", "log2FC", "lfcSE", "padj")], by = "hgnc_symbol", suffixes = c("_A", "_B"))
cat(sprintf("\n[shared] protein-coding genes tested: A %d, B %d, both %d\n", nrow(A), nrow(B), nrow(M)))
M$both_FDR <- !is.na(M$padj_A) & !is.na(M$padj_B) & M$padj_A < ALPHA & M$padj_B < ALPHA & sign(M$log2FC_A) == sign(M$log2FC_B)
M$min_abs_lfc <- pmin(abs(M$log2FC_A), abs(M$log2FC_B))
cnt_at <- function(c) { s <- M$both_FDR & M$min_abs_lfc > c; c(n = sum(s), up = sum(s & M$log2FC_A > 0), down = sum(s & M$log2FC_A < 0)) }
grid <- data.frame(cutoff_abs_log2FC = GRID, fold_change = 2^GRID, t(sapply(GRID, cnt_at)))
c0 <- c(0, 0.5, 1, 1.5, 2); grid_coarse <- data.frame(cutoff_abs_log2FC = c0, fold_change = 2^c0, t(sapply(c0, cnt_at)))
cat(sprintf("[shared] same direction and FDR<0.05 in both, no effect-size cutoff: %d (up %d / down %d); opposite direction among FDR<0.05 in both: %d\n",
            sum(M$both_FDR), sum(M$both_FDR & M$log2FC_A > 0), sum(M$both_FDR & M$log2FC_A < 0),
            sum(!is.na(M$padj_A) & !is.na(M$padj_B) & M$padj_A < ALPHA & M$padj_B < ALPHA & sign(M$log2FC_A) != sign(M$log2FC_B))))
print(grid_coarse, row.names = FALSE)
CUT <- max(GRID[grid$n >= TARGET_N]); cat(sprintf("[shared] selected common cutoff |log2FC| > %.2f (%.2f-fold): %d genes\n", CUT, 2^CUT, grid$n[match(CUT, GRID)]))
write.csv(grid, file.path(OUT, "shared_cutoff_grid_fine.csv"), row.names = FALSE); write.csv(grid_coarse, file.path(OUT, "shared_cutoff_grid_coarse.csv"), row.names = FALSE)
SH <- M[M$both_FDR & M$min_abs_lfc > CUT, ]
SH$direction <- ifelse(SH$log2FC_A > 0, "up", "down"); SH$mean_log2FC <- (SH$log2FC_A + SH$log2FC_B) / 2
SH <- SH[order(-abs(SH$mean_log2FC)), ]
cat(sprintf("[shared] genes %d | up %d / down %d | |log2FC| A %.2f-%.2f, B %.2f-%.2f | baseMean A median %.0f (min %.1f), B median %.0f (min %.1f)\n", nrow(SH),
            sum(SH$direction == "up"), sum(SH$direction == "down"), min(abs(SH$log2FC_A)), max(abs(SH$log2FC_A)), min(abs(SH$log2FC_B)), max(abs(SH$log2FC_B)),
            median(SH$baseMean_A), min(SH$baseMean_A), median(SH$baseMean_B), min(SH$baseMean_B)))
cat("[shared] correlation of log2FC between datasets, all genes tested in both: r =", round(cor(M$log2FC_A, M$log2FC_B, use = "complete.obs"), 3),
    ", rho =", round(cor(M$log2FC_A, M$log2FC_B, use = "complete.obs", method = "spearman"), 3), "| shared genes: r =", round(cor(SH$log2FC_A, SH$log2FC_B), 3), "\n")
write.csv(M, file.path(OUT, "genes_tested_in_both_datasets.csv"), row.names = FALSE)
write.csv(data.frame(gene = M$hgnc_symbol), file.path(OUT, "tested_genes_background.csv"), row.names = FALSE)

## ============================== Sensitivity analyses (shared set only) ========================================================
rows <- list(); keep_cols <- list()
add <- function(tag, dataset, nKC, nC, r, tgt_dir) {                    # r: result table indexed by gene symbol/row name
  rr <- r[match(SH$hgnc_symbol, r$sym), ]; same <- sign(rr$log2FC) == tgt_dir; conf <- !is.na(rr$padj) & rr$padj < ALPHA & same
  nom <- !is.na(rr$pvalue) & rr$pvalue < ALPHA & same
  rows[[length(rows) + 1]] <<- data.frame(dataset = dataset, analysis = tag, n_KC = nKC, n_ctrl = nC, confirmed_FDR05 = sum(conf), confirmed_nominal_p05 = sum(nom),
                                          same_direction = sum(same, na.rm = TRUE), not_testable = sum(is.na(rr$log2FC)), n_shared = nrow(SH))
  keep_cols[[paste(dataset, tag)]] <<- data.frame(conf = conf, nom = nom)
  cat(sprintf("%-8s %-28s KC %2d / ctrl %2d: FDR<0.05 and same direction %3d of %d | nominal p<0.05 %3d | same direction %3d | not testable %d\n", dataset, tag, nKC, nC,
              sum(conf), nrow(SH), sum(nom), sum(same, na.rm = TRUE), sum(is.na(rr$log2FC))))
  invisible(conf)
}
symA <- function(tab) { tab$sym <- smap$hgnc_symbol[match(tab$gene, smap$count_matrix_symbol)]; tab <- tab[order(-tab$baseMean), ]; tab[!is.na(tab$sym) & !duplicated(tab$sym), ] }
symB <- function(tab) { tab$sym <- emap$hgnc_symbol[match(tab$gene, emap$ensembl_gene_id)]; tab <- tab[order(-tab$baseMean), ]; tab[!is.na(tab$sym) & !duplicated(tab$sym), ] }
runA <- function(samples, design, coef = "group_KC_vs_CTRL") { m <- metaA[samples, ]; d <- fit(cntA, m, design); symA(res_table(d, coef)) }
runB <- function(samples, design) { m <- metaB[samples, ]; d <- fit(cntB, m, design); symB(res_table(d)) }
cat("\nSensitivity analyses on the shared set\n")
dirA <- sign(SH$log2FC_A)
add("primary (as selected)", "A", 19, 7, symA(tabA), dirA)
add("no covariates", "A", 19, 7, runA(rownames(metaA), ~ group), dirA)
add("African American only", "A", sum(kc & metaA$ancestry == "African American"), sum(ct & metaA$ancestry == "African American"), runA(rownames(metaA)[metaA$ancestry == "African American"], ~ sex + age10 + group), dirA)
add("shared age range", "A", sum(kc & metaA$age >= lo & metaA$age <= hi), sum(ct & metaA$age >= lo & metaA$age <= hi), runA(rownames(metaA)[metaA$age >= lo & metaA$age <= hi], ~ sex + age10 + group), dirA)
fA <- qA$flag; add("QC-flagged removed", "A", sum(kc) - sum(kc[rownames(metaA) %in% fA]), sum(ct) - sum(ct[rownames(metaA) %in% fA]), runA(setdiff(rownames(metaA), fA), ~ sex + age10 + group), dirA)
add("primary (as selected)", "B", 25, 25, symB(tabB), dirA)
add("no batch term", "B", 25, 25, symB(res_table(fit(cntB, metaB, ~ group))), dirA)
for (b in levels(metaB$batch)) { s <- rownames(metaB)[metaB$batch == b]; add(paste(b, "batch only"), "B", sum(metaB[s, "group"] == "KC"), sum(metaB[s, "group"] == "CTRL"), runB(s, ~ group), dirA) }
fB <- qB$flag; if (length(fB)) add("QC-flagged removed", "B", 25 - sum(metaB[fB, "group"] == "KC"), 25 - sum(metaB[fB, "group"] == "CTRL"), runB(setdiff(rownames(metaB), fB), ~ batch + group), dirA)
## leave-one-sample-out in dataset A: every shared gene is refitted 26 times, each time without one sample
loo <- sapply(rownames(metaA), function(s) {
  r <- runA(setdiff(rownames(metaA), s), ~ sex + age10 + group); rr <- r[match(SH$hgnc_symbol, r$sym), ]
  !is.na(rr$padj) & rr$padj < ALPHA & sign(rr$log2FC) == dirA })
SH$loo_A_fraction_confirmed <- rowMeans(loo); SH$loo_A_always_confirmed <- SH$loo_A_fraction_confirmed == 1
cat(sprintf("A leave-one-sample-out (26 refits): genes confirmed (FDR<0.05, same direction) in all %d refits: %d of %d; in >= 90%% of refits: %d; per-refit range %d-%d genes\n",
            ncol(loo), sum(SH$loo_A_always_confirmed), nrow(SH), sum(SH$loo_A_fraction_confirmed >= 0.9), min(colSums(loo)), max(colSums(loo))))
write.csv(data.frame(removed_sample = colnames(loo), group = metaA$group, genes_confirmed = colSums(loo), n_shared = nrow(SH)), file.path(OUT, "leave_one_out_A_summary.csv"), row.names = FALSE)
sens <- do.call(rbind, rows); write.csv(sens, file.path(OUT, "sensitivity_summary.csv"), row.names = FALSE)
for (k in names(keep_cols)) SH[[paste0("conf_", gsub("[^A-Za-z0-9]+", "_", k))]] <- keep_cols[[k]]$conf
## genes confirmed in every non-primary analysis of both datasets
cc <- grep("^conf_", names(SH), value = TRUE); cc <- cc[!grepl("primary", cc)]
SH$confirmed_all_sensitivity <- rowSums(SH[, cc]) == length(cc) & SH$loo_A_always_confirmed
cat(sprintf("shared genes confirmed in all %d sensitivity analyses and all leave-one-out refits (FDR<0.05, same direction): %d of %d\n", length(cc), sum(SH$confirmed_all_sensitivity), nrow(SH)))
write.csv(SH, file.path(OUT, "shared_DEGs_transcriptomic_layer.csv"), row.names = FALSE)
cat("CUT=", CUT, "\n"); writeLines(c(sprintf("cutoff=%.2f", CUT), sprintf("n_shared=%d", nrow(SH))), file.path(OUT, "selected_cutoff.txt"))
sink(); writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

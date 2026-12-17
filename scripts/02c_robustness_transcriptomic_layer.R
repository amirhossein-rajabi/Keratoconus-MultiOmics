# 02c_robustness_transcriptomic_layer.R - re-analyses of GSE151631 for the genes of the transcriptomic layer (selection is NOT repeated).
# A layer gene is "confirmed" in a re-analysis when FDR < 0.05 and the direction is unchanged. Models as in script 02 (~ sex + age10 + group).
suppressMessages(library(DESeq2)); set.seed(20261212)
ROOT <- Sys.getenv("KC_ROOT", "."); setwd(ROOT); OUT <- "results/02_deseq2"
smap <- read.csv("results/01_inputs/symbol_map_count_matrix.csv", stringsAsFactors = FALSE)
raw <- read.csv("data/geo/GSE151631_Raw.counts.csv.gz", check.names = FALSE); cnt <- rowsum(as.matrix(raw[, -1]), group = raw$Gene)
meta <- read.csv("data/geo/GSE151631_sample_metadata.csv", stringsAsFactors = FALSE); rownames(meta) <- meta$colname
cnt <- round(cnt[, meta$colname]); storage.mode(cnt) <- "integer"
meta$group <- factor(meta$group, levels = c("CTRL", "KC")); meta$sex <- factor(meta$sex, levels = c("F", "M")); meta$age10 <- as.numeric(meta$age) / 10
L <- read.csv(file.path(OUT, "transcriptomic_layer_GSE151631.csv")); qc <- read.csv(file.path(OUT, "qc_samples_GSE151631.csv"))
flag <- qc$sample[qc$flag_far | qc$flag_low_library]
run <- function(m, design) {
  m$group <- droplevels(m$group); m$sex <- droplevels(m$sex); cc <- cnt[, rownames(m)]; k <- rowSums(cc >= 10) >= min(table(m$group))
  d <- DESeq(DESeqDataSetFromMatrix(cc[k, ], m, design), quiet = TRUE); r <- results(d, name = "group_KC_vs_CTRL", alpha = 0.05)
  i <- match(rownames(r), smap$count_matrix_symbol); s <- smap$hgnc_symbol[i]; ok <- smap$locus_group[i] %in% "protein-coding gene" & !is.na(s)
  df <- data.frame(sym = s[ok], lfc = r$log2FoldChange[ok], padj = r$padj[ok], bm = r$baseMean[ok]); df <- df[order(-df$bm), ]; df[!duplicated(df$sym), ]
}
conf <- function(df) { j <- match(L$hgnc_symbol, df$sym); !is.na(j) & !is.na(df$padj[j]) & df$padj[j] < 0.05 & sign(df$lfc[j]) == sign(L$log2FC_A) }
an <- list("primary (all 26 samples)" = list(meta, ~ sex + age10 + group), "no covariates" = list(meta, ~ group),
           "QC-flagged samples removed" = list(meta[!rownames(meta) %in% flag, ], ~ sex + age10 + group),
           "control DN5487 removed" = list(meta[rownames(meta) != "DN5487", ], ~ sex + age10 + group),
           "African American donors only" = list(meta[meta$ancestry == "African American", ], ~ sex + age10 + group),
           "shared age range (25-69 y)" = list(meta[meta$age >= 25 & meta$age <= 69, ], ~ sex + age10 + group))
out <- NULL; flags <- data.frame(hgnc_symbol = L$hgnc_symbol)
for (n in names(an)) {
  m <- an[[n]][[1]]; ff <- tryCatch(an[[n]][[2]], error = function(e) NULL)
  if (n == "African American donors only") ff <- ~ age10 + group    # sex is not estimable with so few donors per cell
  cf <- conf(run(m, ff)); flags[[n]] <- cf
  out <- rbind(out, data.frame(analysis = n, n_KC = sum(m$group == "KC"), n_ctrl = sum(m$group == "CTRL"), n_layer_genes_confirmed = sum(cf), pct = round(100 * mean(cf), 1)))
  cat(n, ": KC", sum(m$group == "KC"), "ctrl", sum(m$group == "CTRL"), "->", sum(cf), "of", length(cf), "\n")
}
loo <- sapply(rownames(meta), function(s) conf(run(meta[rownames(meta) != s, ], ~ sex + age10 + group))); colnames(loo) <- rownames(meta)
flags$loo_fraction_confirmed <- rowMeans(loo); flags$loo_always_confirmed <- rowSums(loo) == ncol(loo)
write.csv(data.frame(sample_left_out = colnames(loo), n_layer_genes_confirmed = colSums(loo)), file.path(OUT, "layer_leave_one_out_GSE151631.csv"), row.names = FALSE)
out <- rbind(out, data.frame(analysis = "leave-one-sample-out (26 refits): confirmed in all", n_KC = NA, n_ctrl = NA, n_layer_genes_confirmed = sum(flags$loo_always_confirmed), pct = round(100 * mean(flags$loo_always_confirmed), 1)))
write.csv(out, file.path(OUT, "layer_robustness_GSE151631.csv"), row.names = FALSE); write.csv(flags, file.path(OUT, "layer_gene_robustness_flags.csv"), row.names = FALSE)
cat("LOO: per-refit range", min(colSums(loo)), "-", max(colSums(loo)), "| >=90% of refits:", sum(flags$loo_fraction_confirmed >= 0.9), "\n"); print(out)

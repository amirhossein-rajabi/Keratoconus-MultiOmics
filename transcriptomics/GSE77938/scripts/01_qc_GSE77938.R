# 01_qc_GSE77938.R
# Pre-analysis QC for GSE77938 (keratoconus vs non-keratoconus whole corneas, RNA-seq,
# discovery n=16 + replication n=34; Kabza et al. 2017, PMID 28145428).
# This script does QC ONLY. It runs no differential-expression test and removes no sample.
#
# Inputs (edit the three paths below for your machine):
#   DATA_DIR : folder with GSE77938_discovery_gene_counts.txt.gz, GSE77938_replication_gene_counts.txt.gz,
#              GSE77938_annotations.gff3.gz   (GEO supplementary files)
#   META_CSV : sample sheet exported from GEO (gsm, title, disease state, study)
#   OUT_DIR  : where the QC tables are written
suppressMessages({library(DESeq2); library(matrixStats)})
DATA_DIR <- Sys.getenv("KC_DATA", "/home/claude/kc/data")
META_CSV <- Sys.getenv("KC_META", "data_meta/GSE77938_geo_samples.csv")
OUT_DIR  <- Sys.getenv("KC_OUT",  "qc")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## 1. counts -----------------------------------------------------------------
rd <- function(f) read.delim(gzfile(file.path(DATA_DIR, f)), row.names = 1, check.names = FALSE)
d <- rd("GSE77938_discovery_gene_counts.txt.gz")
r <- rd("GSE77938_replication_gene_counts.txt.gz")
common <- intersect(rownames(d), rownames(r))
cat(sprintf("genes: discovery %d, replication %d, shared %d\n", nrow(d), nrow(r), length(common)))
cnt <- as.matrix(cbind(d[common, ], r[common, ]))
storage.mode(cnt) <- "numeric"
cat("non-integer count values:", sum(cnt != round(cnt)), "\n")
cnt <- round(cnt)

## 2. sample sheet -----------------------------------------------------------
m <- read.csv(META_CSV, check.names = FALSE, stringsAsFactors = FALSE)
m <- m[match(colnames(cnt), m$title), ]
stopifnot(!anyNA(m$title))
ss <- data.frame(sample = m$title, gsm = m$gsm,
                 group = factor(ifelse(m[["disease state"]] == "KTCN", "KC", "CTRL"), levels = c("CTRL", "KC")),
                 study = factor(m$study, levels = c("discovery", "replication")),
                 stringsAsFactors = FALSE)
rownames(ss) <- ss$sample
cat("prefix check (KC_ = KTCN, KR_ = non-KTCN):\n"); print(table(prefix = substr(ss$sample, 1, 2), group = ss$group))
cat("design balance (study x group):\n"); print(table(ss$study, ss$group))
write.csv(ss, file.path(OUT_DIR, "sample_sheet.csv"), row.names = FALSE)

## 3. gene annotation (Ensembl ID -> symbol, biotype) from the GEO gff3 ----------
g <- readLines(gzfile(file.path(DATA_DIR, "GSE77938_annotations.gff3.gz"))); g <- g[!grepl("^#", g)]
f <- strsplit(g, "\t"); f <- f[vapply(f, function(x) length(x) >= 9 && x[3] == "gene", logical(1))]
at <- vapply(f, `[`, "", 9)
ann <- data.frame(id = sub("\\..*", "", sub("^ID=([^;]+).*", "\\1", at)),
                  symbol = ifelse(grepl("Name=", at), sub(".*Name=([^;]+).*", "\\1", at), NA),
                  biotype = ifelse(grepl("Biotype=", at), sub(".*Biotype=([^;]+).*", "\\1", at), NA),
                  stringsAsFactors = FALSE)
ann <- ann[!duplicated(ann$id), ]
rownames(cnt) <- sub("\\..*", "", rownames(cnt))
ann <- ann[match(rownames(cnt), ann$id), ]

## 4. low-count filter (pre-specified): >=10 counts in >= the smallest group size (25) -------
min_n <- min(table(ss$group))
keep <- rowSums(cnt >= 10) >= min_n
cat(sprintf("filter: %d of %d genes kept (>=10 counts in >=%d samples)\n", sum(keep), length(keep), min_n))
bt <- sort(table(ann$biotype[keep]), decreasing = TRUE)
cat("biotype of kept genes (top 8):\n"); print(head(bt, 8))
writeLines(c(sprintf("genes in count files (shared): %d", length(keep)),
             sprintf("kept (>=10 counts in >=%d of %d samples): %d", min_n, ncol(cnt), sum(keep)),
             "biotype of kept genes:", capture.output(print(bt))),
           file.path(OUT_DIR, "gene_filter_summary.txt"))

## 5. library size / detection per sample ------------------------------------
dds <- DESeqDataSetFromMatrix(cnt[keep, ], ss, design = ~ study + group)
dds <- estimateSizeFactors(dds)
met <- data.frame(sample = ss$sample, group = ss$group, study = ss$study,
                  lib_size_M = colSums(cnt) / 1e6,
                  genes_ge10 = colSums(cnt >= 10),
                  size_factor = sizeFactors(dds))
cat("library size (million counted reads) by study x group:\n")
print(aggregate(lib_size_M ~ study + group, met, function(x) round(c(min = min(x), median = median(x), max = max(x)), 1)))

## 6. variance-stabilised data, PCA, sample distances (blind to the design) -----
vsd <- vst(dds, blind = TRUE)
X <- assay(vsd)
top <- order(rowVars(X), decreasing = TRUE)[1:500]
pc <- prcomp(t(X[top, ]), center = TRUE)
pv <- 100 * pc$sdev^2 / sum(pc$sdev^2)
coords <- data.frame(sample = ss$sample, group = ss$group, study = ss$study, pc$x[, 1:6])
assoc <- do.call(rbind, lapply(1:6, function(i) {
  y <- pc$x[, i]
  data.frame(PC = paste0("PC", i), var_pct = round(pv[i], 1),
             R2_group = round(summary(lm(y ~ ss$group))$r.squared, 3),
             R2_study = round(summary(lm(y ~ ss$study))$r.squared, 3))
}))
cat("PCA (top 500 variable genes): variance and association with group / study (R2 = share of the PC explained):\n"); print(assoc)
D <- as.matrix(dist(t(X)))
met$mean_dist <- rowSums(D) / (ncol(D) - 1)
met$dist_robust_z_within_study <- ave(met$mean_dist, met$study, FUN = function(v) (v - median(v)) / mad(v))
met$libsize_rel_to_study_median <- met$lib_size_M / ave(met$lib_size_M, met$study, FUN = median)
## technical-outlier flags, fixed in advance (a flag is NOT a removal):
met$flag_low_library   <- met$libsize_rel_to_study_median < 0.25
met$flag_far_from_rest <- met$dist_robust_z_within_study > 3.5
cat("flagged samples:\n"); print(met[met$flag_low_library | met$flag_far_from_rest, c("sample", "group", "study", "lib_size_M", "dist_robust_z_within_study")])
cat("number flagged:", sum(met$flag_low_library | met$flag_far_from_rest), "\n")

write.csv(met, file.path(OUT_DIR, "qc_sample_metrics.csv"), row.names = FALSE)
write.csv(coords, file.path(OUT_DIR, "qc_pca_coords.csv"), row.names = FALSE)
write.csv(assoc, file.path(OUT_DIR, "qc_pc_variance_association.csv"), row.names = FALSE)
write.csv(D, file.path(OUT_DIR, "qc_sample_distance_matrix.csv"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo_qc.txt"))

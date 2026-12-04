# 02_infer_sex_GSE77938.R
# GEO gives no sex or age for GSE77938. Sex can be inferred from expression:
# XIST (X-inactivation, high in XX tissue) vs Y-chromosome genes (high only in XY tissue).
# The result is "expression-inferred sex", a QC variable, NOT clinical metadata; age cannot be inferred.
# Run after 01_qc_GSE77938.R (same DATA_DIR / OUT_DIR settings).
DATA_DIR <- Sys.getenv("KC_DATA", "/home/claude/kc/data")
OUT_DIR  <- Sys.getenv("KC_OUT",  "qc")
rd <- function(f) read.delim(gzfile(file.path(DATA_DIR, f)), row.names = 1, check.names = FALSE)
d <- rd("GSE77938_discovery_gene_counts.txt.gz"); r <- rd("GSE77938_replication_gene_counts.txt.gz")
common <- intersect(rownames(d), rownames(r)); cnt <- as.matrix(cbind(d[common, ], r[common, ])); rownames(cnt) <- sub("\\..*", "", rownames(cnt))
g <- readLines(gzfile(file.path(DATA_DIR, "GSE77938_annotations.gff3.gz"))); g <- g[!grepl("^#", g)]
f <- strsplit(g, "\t"); f <- f[vapply(f, function(x) length(x) >= 9 && x[3] == "gene", logical(1))]
at <- vapply(f, `[`, "", 9)
ann <- data.frame(id = sub("\\..*", "", sub("^ID=([^;]+).*", "\\1", at)), symbol = ifelse(grepl("Name=", at), sub(".*Name=([^;]+).*", "\\1", at), NA),
                  chr = vapply(f, `[`, "", 1), stringsAsFactors = FALSE)
ann <- ann[!duplicated(ann$id), ]
ychr <- ann$id[ann$chr == "Y" & ann$symbol %in% c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "NLGN4Y", "TXLNGY")]
xist <- ann$id[ann$symbol == "XIST"]
cat("XIST id:", xist, "| Y genes used:", paste(ann$symbol[match(ychr, ann$id)], collapse = ","), "\n")
cpm <- t(t(cnt) / colSums(cnt) * 1e6)
sx <- data.frame(sample = colnames(cnt),
                 log2cpm_XIST = log2(cpm[xist, ] + 1),
                 log2cpm_Ygenes = log2(colMeans(cpm[intersect(ychr, rownames(cpm)), , drop = FALSE]) + 1))
sx$sex_inferred <- ifelse(sx$log2cpm_XIST > sx$log2cpm_Ygenes, "F", "M")
sx$margin <- abs(sx$log2cpm_XIST - sx$log2cpm_Ygenes)
ss <- read.csv(file.path(OUT_DIR, "sample_sheet.csv")); sx <- merge(ss, sx, by = "sample")
cat("inferred sex by group:\n"); print(table(sx$group, sx$sex_inferred))
cat("inferred sex by study x group:\n"); print(table(sx$study, sx$group, sx$sex_inferred))
cat("Fisher exact p (sex vs group):", signif(fisher.test(table(sx$group, sx$sex_inferred))$p.value, 3), "\n")
cat("smallest XIST-vs-Y margin (log2 units, larger = clearer call):", round(min(sx$margin), 2), "\n")
write.csv(sx, file.path(OUT_DIR, "sex_inferred_from_expression.csv"), row.names = FALSE)

# 06_deseq2_GSE112155.R - third dataset (corneal epithelium, 10 KC vs 10 myopia controls); used for VALIDATION only.
# Design ~ batch + sex + group (sex and batch are in the GEO sample annotation; all KC are male, controls 6 M / 4 F).
suppressMessages({library(DESeq2)})
root <- Sys.getenv("KC_ROOT", "."); set.seed(20261212)
cts <- read.delim(gzfile(file.path(root,"data/geo/GSE112155_counts_table.txt.gz")), check.names=FALSE, row.names=1)
ann <- cts[,c("entrezgene","hgnc_symbol","gene_biotype")]; m <- as.matrix(cts[,1:20])
sex <- c("F","M","F","F","M","M","M","M","M","F", rep("M",10))
batch <- c(rep("1",5), rep("2",5), rep("1",5), rep("2",5))
grp <- factor(rep(c("CTRL","KC"), each=10), levels=c("CTRL","KC"))
cd <- data.frame(sample=colnames(m), group=grp, sex=factor(sex), batch=factor(batch), row.names=colnames(m))
write.csv(cd, file.path(root,"results/02_deseq2/sample_table_GSE112155.csv"), row.names=FALSE)
run <- function(design, tag){
  keep <- rowSums(m >= 10) >= 10; d <- DESeqDataSetFromMatrix(m[keep,], cd, design); d <- DESeq(d, quiet=TRUE)
  r <- as.data.frame(results(d, contrast=c("group","KC","CTRL"), alpha=0.05)); r$ensembl_id <- rownames(r)
  r <- cbind(r, ann[rownames(r),]); r$protein_coding <- r$gene_biotype=="protein_coding"
  names(r)[names(r)=="log2FoldChange"] <- "log2FC"; r
}
a <- run(~ batch + sex + group); write.csv(a, file.path(root,"results/02_deseq2/DESeq2_GSE112155_all_tested_genes.csv"), row.names=FALSE)
b <- run(~ batch + group); write.csv(b, file.path(root,"results/02_deseq2/DESeq2_GSE112155_batch_only.csv"), row.names=FALSE)
cat("tested", nrow(a), " FDR<0.05:", sum(a$padj<0.05,na.rm=TRUE), " up", sum(a$padj<0.05 & a$log2FC>0,na.rm=TRUE), " down", sum(a$padj<0.05 & a$log2FC<0,na.rm=TRUE), "\n")

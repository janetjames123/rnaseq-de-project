# 01_deseq2_airway.R
# Validation run: DESeq2 on the airway dataset (dexamethasone vs untreated
# airway smooth muscle cells, GEO GSE52778). Run from the project root.
# Usage:  Rscript scripts/01_deseq2_airway.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(EnhancedVolcano)
})

set.seed(1)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)

# 1. Load data and build the DESeq2 object (cell line is a blocking factor)
data(airway)
dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")

# 2. Filter genes with fewer than 10 reads in total
dds <- dds[rowSums(counts(dds)) >= 10, ]

# 3. Fit the model
dds <- DESeq(dds)

# 4. Quality control: PCA on variance-stabilised counts
vsd <- vst(dds, blind = TRUE)
png("results/figures/pca.png", width = 900, height = 700)
print(plotPCA(vsd, intgroup = c("dex", "cell")))
dev.off()

# 5. Results with shrunken fold changes
res <- lfcShrink(dds, coef = "dex_trt_vs_untrt", type = "apeglm")
res$symbol <- rowData(dds)$symbol[match(rownames(res), rownames(dds))]
res <- res[order(res$padj), ]
write.csv(as.data.frame(res), "results/tables/deseq2_results.csv")

# 6. Positive control: known glucocorticoid-responsive genes
controls <- c("DUSP1", "KLF15", "PER1", "FKBP5", "TSC22D3")
print(subset(as.data.frame(res), symbol %in% controls))

# 7. Significant genes: padj < 0.05 and at least 2-fold change
sig <- subset(as.data.frame(res), padj < 0.05 & abs(log2FoldChange) > 1)
cat("Significant genes:", nrow(sig), "\n")
print(table(Direction = ifelse(sig$log2FoldChange > 0, "up", "down")))
write.csv(sig, "results/tables/significant_genes.csv")

# 8. Volcano plot
png("results/figures/volcano.png", width = 1000, height = 800)
print(EnhancedVolcano(res, lab = res$symbol,
      x = "log2FoldChange", y = "padj",
      pCutoff = 0.05, FCcutoff = 1,
      selectLab = controls,
      title = "Dexamethasone-treated vs untreated airway cells",
      drawConnectors = TRUE))
dev.off()

# 9. Record package versions for reproducibility
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")

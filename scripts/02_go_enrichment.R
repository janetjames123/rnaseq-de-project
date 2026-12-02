# 02_go_enrichment.R
# GO Biological Process enrichment of significant genes from 01_deseq2_airway.R
# Usage: Rscript scripts/02_go_enrichment.R

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
})

res <- read.csv("results/tables/deseq2_results.csv", row.names = 1)
sig <- read.csv("results/tables/significant_genes.csv", row.names = 1)

ego <- enrichGO(gene = rownames(sig),
                universe = rownames(res),   # background = all tested genes
                OrgDb = org.Hs.eg.db,
                keyType = "ENSEMBL",
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                readable = TRUE)

write.csv(as.data.frame(ego), "results/tables/go_enrichment.csv")

png("results/figures/go_dotplot.png", width = 1000, height = 800)
print(dotplot(ego, showCategory = 15))
dev.off()

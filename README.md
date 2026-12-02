# Bulk RNA-seq differential expression: workflow validation

## Purpose
Validate an end-to-end differential expression and pathway analysis workflow
(DESeq2 + GO enrichment) on a dataset with known biology before applying it to
a new dataset. Data: `airway` (GEO GSE52778), human airway smooth muscle cells,
4 cell lines, dexamethasone-treated vs untreated (8 samples).

## Methods
- Design `~ cell + dex` (cell line as blocking factor); untreated as baseline
- Genes with < 10 total reads removed (22,369 of 63,677 genes tested)
- DESeq2 with apeglm log fold-change shrinkage
- Significant: adjusted p < 0.05 and |log2 fold change| > 1
- GO Biological Process enrichment with clusterProfiler (BH correction;
  background = all tested genes)

## Results
- PCA: PC1 (41%) separates treated from untreated; PC2 (26%) separates cell lines
- 823 significant genes (454 up, 369 down)
- Positive control: DUSP1, PER1, KLF15, FKBP5 and TSC22D3 are all strongly
  upregulated, as expected for glucocorticoid treatment
- GO enrichment: MAPK and receptor tyrosine kinase signalling, vascular and
  muscle processes, cell migration

![PCA](results/figures/pca.png)
![Volcano](results/figures/volcano.png)
![GO](results/figures/go_dotplot.png)

## Limitations
- Only 4 biological replicates per condition
- Up- and down-regulated genes were tested together for enrichment
- About 7-23% of gene IDs could not be mapped to Entrez IDs for enrichment
- GO terms overlap heavily, so they are not independent findings

## Reproduce

    Rscript scripts/01_deseq2_airway.R
    Rscript scripts/02_go_enrichment.R

Package versions are recorded in `results/sessionInfo.txt`.

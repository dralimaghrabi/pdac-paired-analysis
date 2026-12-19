# Paired transcriptomic analysis of pancreatic ductal adenocarcinoma

Re-analysis of GSE15471 (discovery, 36 tumor/normal pairs) with validation in GSE28735 (45 pairs).

## Files
- analysis.R: full analysis code
- DEGs_PDAC.csv: differentially expressed genes, discovery dataset
- DEGs_validation.csv: differentially expressed genes, validation dataset
- validated_genes.csv: genes significant in both datasets
- GO_up.csv, GO_down.csv: Gene Ontology enrichment results
- volcano.png, GO_up.png: figures

## Software
R 4.6.2, limma 4.0.0, clusterProfiler 4.22.1, GEOquery 2.82.0

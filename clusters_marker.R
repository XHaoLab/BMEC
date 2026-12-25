library(Seurat)

scRNA = readRDS("scRNA.rds")

scRNA_for_marker = PrepSCTFindMarkers(scRNA)
Idents(scRNA_for_marker) = scRNA_for_marker$seurat_clusters
scRNA_cluster_marker = FindAllMarkers(scRNA_for_marker, logfc.threshold = 0.25, min.pct = 0.1, only.pos = F, test.use = "wilcox",assay = "SCT")
write.csv(scRNA_cluster_marker,"marker_cluster.csv")
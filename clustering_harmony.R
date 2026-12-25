library(dplyr)
library(Seurat)
library(ggplot2)
library(harmony)
library(clustree)

sample_name = list.files("data_path")
sample_dir = paste0("data_path", sample_name, "\\count\\sample_filtered_feature_bc_matrix\\")

scRNAlist = list()
for(i in 1:length(sample_dir)){
  
  counts = Read10X(data.dir = sample_dir[i])
  scRNAlist[[i]] = CreateSeuratObject(counts = counts, project = sample_name[i], min.cells = 3, min.features = 200)
  scRNAlist[[i]] = RenameCells(scRNAlist[[i]], add.cell.id = sample_name[i])
  scRNAlist[[i]][["percent.mt"]] = PercentageFeatureSet(scRNAlist[[i]], pattern = "^mt-")
  scRNAlist[[i]] = subset(scRNAlist[[i]], 
                          subset = nCount_RNA < 20000 & percent.mt < 10,
                          features = rownames(scRNAlist[[i]])[-grep("^mt-|^Rpl|^Gm|^Rps", rownames(scRNAlist[[i]]))])
}

scRNA = merge(scRNAlist[[1]], scRNAlist[2:length(scRNAlist)])

scRNA = SCTransform(scRNA, vars.to.regress = c("percent.mt"), verbose = FALSE)

scRNA = RunPCA(scRNA,verbose =F,npcs = 200) 
ElbowPlot(scRNA,ndims = 200) 
ggsave("pc_elbow_plot.pdf", width = 8, height = 6)

scRNA = RunHarmony(scRNA, group.by.vars = "orig.ident", assay.use = "SCT")

pc.num=1:50
scRNA= scRNA %>% RunUMAP(dims=pc.num, reduction = "harmony")

scRNA = FindNeighbors(scRNA, dims=pc.num, reduction = "harmony")

seq = c(0.01, 0.05, 0.1, 0.2, 0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.5,2,2.5,3)
for (res in seq) {
  scRNA = FindClusters(object = scRNA, resolution = res)
}
clustree(scRNA@meta.data, prefix = "SCT_snn_res.")
ggsave("resolution_cluster_tree.pdf",width = 20,height = 10)

scRNA$seurat_clusters = scRNA$SCT_snn_res.1
Idents(scRNA) = scRNA$seurat_clusters

saveRDS(scRNA,file = 'scRNA.rds')
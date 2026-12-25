library(Seurat)
library(DoubletFinder)

scRNA = readRDS("scRNA.rds")

sweep.res.list =  paramSweep(scRNA, PCs = pc.num, sct = T)

sweep.stats = summarizeSweep(sweep.res.list, GT = FALSE) 
sweep.stats[order(sweep.stats$BCreal),]
bcmvn = find.pK(sweep.stats) 
pK_bcmvn = as.numeric(as.vector(bcmvn$pK[which.max(bcmvn$BCmetric)]))

homotypic.prop = modelHomotypic(scRNA$seurat_clusters) 
DoubletRate = 0.08
nExp_poi = round(DoubletRate*length(scRNA$seurat_clusters))
nExp_poi.adj = round(nExp_poi*(1-homotypic.prop))

scRNA = doubletFinder(scRNA, PCs = pc.num, pN = 0.25, pK = pK_bcmvn,nExp = nExp_poi, reuse.pANN = F, sct = T)
scRNA = doubletFinder(scRNA, PCs = pc.num, pN = 0.25, pK = pK_bcmvn,nExp = nExp_poi.adj, reuse.pANN = F, sct = T)

scRNA@meta.data[,"DF_hi.lo"] = scRNA@meta.data$DF.classifications_0.25_0.2_1459
scRNA@meta.data$DF_hi.lo[which(scRNA@meta.data$DF_hi.lo == "Doublet" & scRNA@meta.data$DF.classifications_0.25_0.2_1403 == "Singlet")] = "Doublet-Low Confidience" 
scRNA@meta.data$DF_hi.lo[which(scRNA@meta.data$DF_hi.lo == "Doublet")] = "Doublet-High Confidience" 
table(scRNA@meta.data$DF_hi.lo)
scRNA = subset(scRNA, subset = DF_hi.lo== "Singlet")

saveRDS(scRNA,file = 'scRNA.rds')

library(dplyr)
library(Seurat)
library(ggplot2)
library(tidyverse)
library(nichenetr)

scRNA = readRDS('scRNA.rds')
ligand_target_matrix = readRDS("ligand_target_matrix_nsga2r_final_mouse.rds")
lr_network = readRDS("lr_network_mouse_21122021.rds")
weighted_networks = readRDS("weighted_networks_nsga2r_final_mouse.rds")

scRNA@active.ident = factor(scRNA$cell_type)

ligand_receptor_df = data.frame()
for (sender in c("endothelial_cell_names")) {
  for(receiver in c("T_cell_names")) {
    
    nichenet_output = nichenet_seuratobj_aggregate(
      seurat_obj = scRNA, 
      expression_pct = 0.1,  
      condition_colname = "sample_type",
      condition_oi = "sample_type1", condition_reference = "sample_type2", 
      receiver = receiver,  
      geneset = "DE", 
      lfc_cutoff = "cutoff", 
      sender = sender, 
      top_n_targets = 200,  
      top_n_ligands = 20,   
      cutoff_visualization = 0.33,  
      ligand_target_matrix = ligand_target_matrix,
      lr_network = lr_network,
      weighted_networks = weighted_networks
    )
    
    ligand_receptor_df_temp = nichenet_output$ligand_receptor_df
    ligand_receptor_df_temp$sender = sender
    ligand_receptor_df_temp$receiver = receiver
    ligand_receptor_df = rbind(ligand_receptor_df,ligand_receptor_df_temp)
  }
}

write.table(ligand_receptor_df,"ligand_receptor_EC_T.txt",sep = "\t",quote = F,col.names = T,row.names = F)
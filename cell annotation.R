Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
rm(list=ls())
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(ggplot2)
library(RColorBrewer)
library(viridis)
library(DoubletFinder)
set.seed(1)
load("GSE194070.RData")
seurat1 <- seu_list
load("lusc.RData")
seurat2 <- seu_list
load("raw.RData")
seurat3 <- seu_list
remove(seu_list)
merged_seurat <- merge(seurat1, y = c(seurat2, seurat3), 
                       add.cell.ids = c("data1", "data2", "data3"),
                       project = "CombinedData")
remove(seurat1,seurat2,seurat3)
save(merged_seurat, file="CombinedData.RData")
load("CombinedData.RData")
library(harmony)
merged_seurat[["RNA"]] <- JoinLayers(merged_seurat[["RNA"]])
table(merged_seurat@meta.data$orig.ident)
merged_seurat <- NormalizeData(merged_seurat) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
merged_seurat <- RunHarmony(merged_seurat, group.by.vars = "orig.ident")
saveRDS(merged_seurat, "harmony_seurat.rds")
getwd()
P1=ElbowPlot(merged_seurat)
ggsave("ElbowPlot.png", plot = P1, width = 8, height = 6, dpi = 100)
library(Seurat)
library(future)
library(future.apply)
scRNA_harmony <- readRDS("harmony_seurat.rds")
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20)
setwd("0601")
scRNA_harmony<-FindClusters(scRNA_harmony,resolution=seq(from=0.1,to=2.0,by=0.1))
library(clustree)
P1=clustree(scRNA_harmony)
ggsave("clustree2.pdf", plot = P1, width = 15, height = 10, dpi = 100)#1.5
scRNA_harmony<-FindClusters(scRNA_harmony,resolution=1.5,verbose=FALSE)
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:20, min.dist = 0.7, spread = 1.2)
saveRDS(scRNA_harmony, "umap2.rds")
DimPlot(scRNA_harmony, reduction = "umap", label = TRUE) + 
  theme(legend.position = "none")
table(scRNA_harmony@meta.data$seurat_clusters)
table(scRNA_harmony$orig.ident)

features <- c(
  # T cells
  "PTPRC", "CD2", "CD3D", "CD3E",
  
  # NK cells
  "NKG7",
  
  # B cells
  "CD79A", "MS4A1",
  
  # Monocytes / Macrophages
  "CD14", "CD68", "CD163",
  
  # Dendritic Cells
  "CD1C", "CLEC9A", "CLEC10A", "LILR4",
  
  # Mast Cells
  "TPSAB1", "TPSB2", "CPA3",
  
  # Epithelial Cells / Tumor Cells
  "EPCAM", "ALK", "EGFR", "KRT18", "KRT19", "KRT8", "KRT7", "CAPS",
  
  # Tight Junction / Claudins
  "CLDN18", "CLDN5",
  
  # Fibroblasts
  "COL1A1", "VCAN", "PDGFRA", "FN1", "DCN", "LUM",
  
  # Smooth Muscle Cells
  "TAGLN", "ACTA2", "TPM2", "MYH11", "CNN1",
  
  # Pericytes
  "RGS5", "ABCC9", "CSPG4", "MCAM", "NOTCH3",
  
  # Endothelial Cells
  "PECAM1", "VWF", "PLVAP", "CD34",
  
  # Neutrophils
  "CSF3R", "FCGR3B", "CXCL8"
)
features <- unique(features)
dp1 <- DotPlot(scRNA_harmony, features = features)			  
ggsave("dp1.pdf", plot = dp1, width = 30, height = 10)
Idents(scRNA_harmony)="seurat_clusters"					   
scRNA_harmony <- RenameIdents(scRNA_harmony, 
                              "0" = "T/NK_cells", 
                              "1" = "T/NK_cells", 
                              "2" = "T/NK_cells", 
                              "3" = "Neutrophils",
                              "4" = "Epithelial_cells", 
                              "5" = "Macrophage", 
                              "6" = "Epithelial_cells", 
                              "7" = "T/NK_cells",
                              "8" = "T/NK_cells", 
                              "9" = "Macrophage", 
                              "10" = "Macrophage", 
                              "11" = "T/NK_cells",
                              "12" = "B_cells", 
                              "13" = "T/NK_cells", 
                              "14" = "DCs", 
                              "15" = "Neutrophils", 
                              "16" = "Epithelial_cells", 
                              "17" = "T/NK_cells", 
                              "18" = "T/NK_cells", 
                              "19" = "T/NK_cells", 
                              "20" = "Epithelial_cells", 
                              "21" = "Epithelial_cells", 
                              "22" = "Fibroblast", 
                              "23" = "B_cells", 
                              "24" = "T/NK_cells",
                              "25" = "Epithelial_cells", 
                              "26" = "Mast", 
                              "27" = "T/NK_cells", 
                              "28" = "Epithelial_cells", 
                              "29" = "T/NK_cells", 
                              "30" = "B_cells", 
                              "31" = "Neutrophils", 
                              "32" = "T/NK_cells", 
                              "33" = "unknown", 
                              "34" = "Neutrophils", 
                              "35" = "Epithelial_cells", 
                              "36" = "Macrophage", 
                              "37" = "Epithelial_cells", 
                              "38" = "B_cells", 
                              "39" = "Epithelial_cells", 
                              "40" = "Macrophage", 
                              "41" = "Macrophage", 
                              "42" = "Macrophage", 
                              "43" = "B_cells", 
                              "44" = "T/NK_cells"
)

P4=DimPlot(scRNA_harmony, reduction = "umap", ,label = F)
ggsave("UMAP_zhushi1.pdf", plot = P4, width = 10, height = 7)
scRNA_harmony$celltype=scRNA_harmony@active.ident
scRNA_harmony <- subset(scRNA_harmony, cells = colnames(scRNA_harmony)[Idents(scRNA_harmony) != "unknown"])
saveRDS(scRNA_harmony,file="sc_anno.rds")

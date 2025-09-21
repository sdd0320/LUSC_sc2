Idents(scRNA_harmony)="stage_group_final"
table(scRNA_harmony@meta.data$stage_group_final)
sc1=subset(scRNA_harmony,stage_group_final=="I")
sc2=subset(scRNA_harmony,stage_group_final=="II")
sc3=subset(scRNA_harmony,stage_group_final=="III")
sc4=subset(scRNA_harmony,stage_group_final=="IV")
data.input1 <- GetAssayData(sc1,slot = "data")
data.input2 <- GetAssayData(sc2,slot = "data")
data.input3 <- GetAssayData(sc3,slot = "data")
data.input4 <- GetAssayData(sc4,slot = "data")
identity1 <- subset(sc1@meta.data, select = c("celltype", "stage_group_final"))
identity2 <- subset(sc2@meta.data, select = c("celltype", "stage_group_final"))
identity3 <- subset(sc3@meta.data, select = c("celltype", "stage_group_final"))
identity4 <- subset(sc4@meta.data, select = c("celltype", "stage_group_final"))
cellchat1 <- createCellChat(object = data.input1, meta = identity1,  group.by = "celltype")
cellchat2 <- createCellChat(object = data.input2, meta = identity2,  group.by = "celltype")
cellchat3 <- createCellChat(object = data.input3, meta = identity3,  group.by = "celltype")
cellchat4 <- createCellChat(object = data.input4, meta = identity4,  group.by = "celltype")

CellChatDB <- CellChatDB.human

showDatabaseCategory(CellChatDB)

colnames(CellChatDB$interaction)
CellChatDB$interaction[1:4,1:4]
head(CellChatDB$cofactor)
head(CellChatDB$complex)
head(CellChatDB$geneInfo)
unique(CellChatDB$interaction$annotation)

CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling","Cell-Cell Contact" ))
cellchat1@DB <- CellChatDB.use # set the used database in the object
cellchat2@DB <- CellChatDB.use 
cellchat3@DB <- CellChatDB.use 
cellchat4@DB <- CellChatDB.use 

cellchat1 <- subsetData(cellchat1)
cellchat2 <- subsetData(cellchat2)
cellchat3 <- subsetData(cellchat3)
cellchat4 <- subsetData(cellchat4)

cellchat1 <- identifyOverExpressedGenes(cellchat1, do.fast = FALSE)
cellchat2 <- identifyOverExpressedGenes(cellchat2, do.fast = FALSE)
cellchat3 <- identifyOverExpressedGenes(cellchat3, do.fast = FALSE)
cellchat4 <- identifyOverExpressedGenes(cellchat4, do.fast = FALSE)

cellchat1 <- identifyOverExpressedInteractions(cellchat1)
cellchat2 <- identifyOverExpressedInteractions(cellchat2)
cellchat3 <- identifyOverExpressedInteractions(cellchat3)
cellchat4 <- identifyOverExpressedInteractions(cellchat4)

cellchat1 <- smoothData(cellchat1, adj = PPI.human)
cellchat2 <- smoothData(cellchat2, adj = PPI.human)
cellchat3 <- smoothData(cellchat3, adj = PPI.human)
cellchat4 <- smoothData(cellchat4, adj = PPI.human)

cellchat1@idents <- droplevels(cellchat1@idents)
cellchat2@idents <- droplevels(cellchat2@idents)
cellchat3@idents <- droplevels(cellchat3@idents)
cellchat4@idents <- droplevels(cellchat4@idents)

cellchat1 <- computeCommunProb(cellchat1, type = "triMean",raw.use = FALSE) 
cellchat2 <- computeCommunProb(cellchat2, type = "triMean",raw.use = FALSE) 
cellchat3 <- computeCommunProb(cellchat3, type = "triMean",raw.use = FALSE) 
cellchat4 <- computeCommunProb(cellchat4, type = "triMean",raw.use = FALSE) 

cellchat1 <- filterCommunication(cellchat1, min.cells = 3)
cellchat2 <- filterCommunication(cellchat2, min.cells = 3)
cellchat3 <- filterCommunication(cellchat3, min.cells = 3)
cellchat4 <- filterCommunication(cellchat4, min.cells = 3)


cellchat1 <- computeCommunProbPathway(cellchat1)
cellchat2 <- computeCommunProbPathway(cellchat2)
cellchat3 <- computeCommunProbPathway(cellchat3)
cellchat4 <- computeCommunProbPathway(cellchat4)
setwd("..")
setwd("细胞通讯0810/")

df.net1 <- subsetCommunication(cellchat1)
df.net2 <- subsetCommunication(cellchat2)
df.net3 <- subsetCommunication(cellchat3)
df.net4 <- subsetCommunication(cellchat4)
library(qs)
qsave(cellchat1,"cellchat1.qs")
qsave(cellchat2,"cellchat2.qs")
qsave(cellchat3,"cellchat3.qs")
qsave(cellchat4,"cellchat4.qs")
save(df.net1,file = "df.net1.Rdata")
save(df.net2,file = "df.net2.Rdata")
save(df.net3,file = "df.net3.Rdata")
save(df.net4,file = "df.net4.Rdata")
write.csv(df.net1,"df.net1.csv")
write.csv(df.net2,"df.net2.csv")
write.csv(df.net3,"df.net3.csv")
write.csv(df.net4,"df.net4.csv")

cellchat1 <- aggregateNet(cellchat1)
cellchat2 <- aggregateNet(cellchat2)
cellchat3 <- aggregateNet(cellchat3)
cellchat4 <- aggregateNet(cellchat4)


groupSize1 <- as.numeric(table(cellchat1@idents))
groupSize2 <- as.numeric(table(cellchat2@idents))
groupSize3 <- as.numeric(table(cellchat3@idents))
groupSize4 <- as.numeric(table(cellchat4@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat1@net$count, vertex.weight = groupSize1,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat1@net$weight, vertex.weight = groupSize1, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat2@net$count, vertex.weight = groupSize2,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat2@net$weight, vertex.weight = groupSize2, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat3@net$count, vertex.weight = groupSize3,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat3@net$weight, vertex.weight = groupSize3, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat4@net$count, vertex.weight = groupSize4,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat4@net$weight, vertex.weight = groupSize4, 
                 weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")


mat1 <- cellchat1@net$weight
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat1)) {
  mat2 <- matrix(0, nrow = nrow(mat1), ncol = ncol(mat1), dimnames = dimnames(mat1))
  mat2[i, ] <- mat1[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize1, weight.scale = T, edge.weight.max = max(mat1), title.name = rownames(mat1)[i])
}

mat2 <- cellchat2@net$weight
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat2)) {
  mat5 <- matrix(0, nrow = nrow(mat2), ncol = ncol(mat2), dimnames = dimnames(mat2))
  mat5[i, ] <- mat2[i, ]
  netVisual_circle(mat5, vertex.weight = groupSize2, weight.scale = T, edge.weight.max = max(mat2), title.name = rownames(mat2)[i])
}


mat3 <- cellchat3@net$weight
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat3)) {
  mat2 <- matrix(0, nrow = nrow(mat3), ncol = ncol(mat3), dimnames = dimnames(mat3))
  mat2[i, ] <- mat3[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize3, weight.scale = T, edge.weight.max = max(mat3), title.name = rownames(mat3)[i])
}


mat4 <- cellchat4@net$weight
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat4)) {
  mat2 <- matrix(0, nrow = nrow(mat4), ncol = ncol(mat4), dimnames = dimnames(mat4))
  mat2[i, ] <- mat4[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize4, weight.scale = T, edge.weight.max = max(mat4), title.name = rownames(mat4)[i])
}


mat1 <- cellchat1@net$count
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat1)) {
  mat2 <- matrix(0, nrow = nrow(mat1), ncol = ncol(mat1), dimnames = dimnames(mat1))
  mat2[i, ] <- mat1[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize1, weight.scale = T, edge.weight.max = max(mat1), title.name = rownames(mat1)[i])
}


mat2 <- cellchat2@net$count
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat2)) {
  mat5 <- matrix(0, nrow = nrow(mat2), ncol = ncol(mat2), dimnames = dimnames(mat2))
  mat5[i, ] <- mat2[i, ]
  netVisual_circle(mat5, vertex.weight = groupSize2, weight.scale = T, edge.weight.max = max(mat2), title.name = rownames(mat2)[i])
}


mat3 <- cellchat3@net$count
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat3)) {
  mat2 <- matrix(0, nrow = nrow(mat3), ncol = ncol(mat3), dimnames = dimnames(mat3))
  mat2[i, ] <- mat3[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize3, weight.scale = T, edge.weight.max = max(mat3), title.name = rownames(mat3)[i])
}

mat4 <- cellchat4@net$count
par(mfrow = c(2,4), xpd=TRUE)
for (i in 1:nrow(mat4)) {
  mat2 <- matrix(0, nrow = nrow(mat4), ncol = ncol(mat4), dimnames = dimnames(mat4))
  mat2[i, ] <- mat4[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize4, weight.scale = T, edge.weight.max = max(mat4), title.name = rownames(mat4)[i])
}


levels(cellchat1@idents)
netVisual_bubble(cellchat1, sources.use = 4, targets.use = c(7), remove.isolate = FALSE)

netVisual_bubble(cellchat1, sources.use=4, targets.use=7,
                 signaling="SPP1", remove.isolate=TRUE)
netVisual_bubble(cellchat2, sources.use=4, targets.use=7,
                 signaling="SPP1", remove.isolate=TRUE)
netVisual_bubble(cellchat3, sources.use=4, targets.use=7,
                 signaling="SPP1", remove.isolate=TRUE)
netVisual_bubble(cellchat4, sources.use=4, targets.use=7,
                 signaling="SPP1", remove.isolate=TRUE)


cellchat1 <- netAnalysis_computeCentrality(cellchat1, slot.name = "netP")
cellchat2 <- netAnalysis_computeCentrality(cellchat2, slot.name = "netP")
cellchat3 <- netAnalysis_computeCentrality(cellchat3, slot.name = "netP")
cellchat4 <- netAnalysis_computeCentrality(cellchat4, slot.name = "netP")

netAnalysis_signalingRole_network(cellchat1, signaling = "SPP1", width = 8, height = 2.5, font.size = 10)


gg1 <- netAnalysis_signalingRole_scatter(cellchat1)
gg1.2 <- netAnalysis_signalingRole_scatter(cellchat2)
gg1.3 <- netAnalysis_signalingRole_scatter(cellchat3)
gg1.4 <- netAnalysis_signalingRole_scatter(cellchat4)

gg2 <- netAnalysis_signalingRole_scatter(cellchat1, 
                                         signaling = c("SPP1"))
gg1 + gg2


ht1 <- netAnalysis_signalingRole_heatmap(cellchat1, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat1, pattern = "incoming")
ht1 + ht2


library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)


genes <- c("SPP1", "ITGA8", "ITGB1")     
celltype_col <- "celltype.1"              
obj <- combin_chat              

stopifnot(all(genes %in% rownames(obj)))


df <- FetchData(obj, vars = c(genes, celltype_col)) %>%
  rename(celltype = !!celltype_col) %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expr") %>%
  mutate(gene = factor(gene, levels = genes))


p <- ggplot(df, aes(x = celltype, y = expr, fill = celltype)) +
  geom_violin(trim = TRUE, scale = "width", color = "black", linewidth = 0.25) +
  facet_grid(gene ~ ., switch = "y", scales = "free_y") +
  labs(x = NULL, y = "Expression", fill = NULL) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3)
  )

p


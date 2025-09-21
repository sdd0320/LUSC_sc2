markers <- FindMarkers(Mac_cells, ident.1 = "SPP1_mac", ident.2 = c("MT2A_mac", "FOLR2_mac", "MARCO_mac", "CCL4_mac","CXCL9_mac"))
data=markers
data$log2FC <- data$avg_log2FC
data$log2FC <- as.numeric(data$log2FC)
P=data$p_val_adj

data1 <- data%>% 
  mutate(change = as.factor(ifelse(P < 0.01 & abs(log2FC) > log2(1.5),
                                   ifelse(log2FC > log2(1.5) ,'Up','Down'),'No change')))


top_up <- data1[data1$change == "Up", ]
top_up <- top_up[order(top_up$log2FC), ][1:5, ]

top_down <- data1[data1$change == "Down", ]
top_down <- top_down[order(top_down$log2FC), ][1:5, ]


top_labels <- rbind(top_up, top_down)
top_labels$logP <- -log10(top_labels$p_val_adj)
degs.list=as.character(rownames(top_labels))
data_selected <- data1[degs.list,]
library(ggplot2)                         
library(ggrepel)
p=ggplot(data1,aes(log2FC,-log10(P)))+xlim(-10,10)+ylim(0,100)+
  geom_point(aes(color=change),size=0.8)+theme_classic()+
  scale_color_manual(values = c("blue","grey","red3"))+
  geom_hline(yintercept = -log10(0.01),linetype=4,size=0.3)+
  geom_vline(xintercept = c(-log2(1.5), log2(1.5)),linetype=4,size=0.3)+
  theme(title=element_text(size = 18),text = element_text(size=18))+
  labs(x="log2(foldchange)",y="-log10(p_value_adj)")
p



degdf1=filter(data1,p_val_adj<0.01 & log2FC>log2(1.5)|p_val_adj<0.01 & log2FC< -log2(1.5))
##BiocManager::install("org.Mm.eg.db")

library(org.Hs.eg.db)
library(clusterProfiler)
a=degdf1[degdf1$change=="Up",]
degs.list=rownames(a)
erich.go.BP = enrichGO(gene =degs.list,
                       OrgDb = org.Hs.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
dotplot(erich.go.BP,showCategory = 10 )
barplot(erich.go.BP,showCategory = 8)
erich.go.BP=erich.go.BP@result
write.table(erich.go.BP,"mac_go.BP.deg.up.txt",sep = "\t",col.names = NA)

b=degdf1[degdf1$change=="Down",]
degs.list=rownames(b)
erich.go.BP = enrichGO(gene =degs.list,
                       OrgDb = org.Hs.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
dotplot(erich.go.BP,showCategory = 10 )
barplot(erich.go.BP,showCategory = 8)
erich.go.BP=erich.go.BP@result
write.table(erich.go.BP,"mac_go.BP.deg.down.txt",sep = "\t",col.names = NA)


library(tidyverse)
library(BiocManager)
library(TCGAbiolinks)
cancer_type = "TCGA-LUSC"   
load("stad.gdc_2022.rda")
load("gene_annotation_2022.rda")
table(gene_annotation_2022$type)

counts <- expquery2@assays@data@listData[["unstranded"]]
colnames(counts) <- expquery2@colData@rownames
rownames(counts) <- expquery2@rowRanges@ranges@NAMES

counts <- as.data.frame(counts)
counts <- rownames_to_column(counts,var = 'ENSEMBL')
counts <- inner_join(counts,gene_annotation_2022,"ENSEMBL")
counts <- counts[!duplicated(counts$symbol),]
rownames(counts) <- NULL
counts <- counts %>% column_to_rownames("symbol") 

table(counts$type)
counts <- counts[counts$type == "protein_coding",]

counts <- counts[,-c(1,ncol(counts))]

ncol(counts)

colnames(counts) <- substring(colnames(counts),1,16)
counts <- counts[,!duplicated(colnames(counts))]
table(substring(colnames(counts),14,16))

counts01A <- counts[,substring(colnames(counts),14,16) == "01A"]

counts11A <- counts[,substring(colnames(counts),14,16) == c("11A")]
table(substring(colnames(counts01A),14,16))
table(substring(colnames(counts11A),14,16))


tpms <- expquery2@assays@data@listData[["tpm_unstrand"]]
colnames(tpms) <- expquery2@colData@rownames
rownames(tpms) <- expquery2@rowRanges@ranges@NAMES
tpms <- tpms %>% 
  as.data.frame() %>% 
  rownames_to_column("ENSEMBL") %>% 
  inner_join(gene_annotation_2022,"ENSEMBL") %>% 
  .[!duplicated(.$symbol),]
rownames(tpms) <- NULL
tpms <- tpms %>% column_to_rownames("symbol") 

tpms <- tpms[tpms$type == "protein_coding",]
tpms <- tpms[,-c(1,ncol(tpms))]

colnames(tpms) <- substring(colnames(tpms),1,16)
tpms <- tpms[,!duplicated(colnames(tpms))]

tpms01A <- tpms[,substring(colnames(tpms),14,16) == c("01A")]

tpms11A <- tpms[,substring(colnames(tpms),14,16) == c("11A")]


identical(rownames(counts01A),rownames(counts11A))
identical(rownames(tpms01A),rownames(tpms11A))
identical(rownames(counts01A),rownames(tpms01A))
identical(colnames(counts01A),colnames(tpms01A))


counts <- cbind(counts01A,counts11A)
table(substring(colnames(counts),14,16))
tpms <- cbind(tpms01A,tpms11A)


range(tpms)
range(tpms01A)
range(tpms11A)
tpms_log2 <- log2(tpms+1)
range(tpms_log2)
tpms01A_log2 <- log2(tpms01A+1)
range(tpms01A_log2)
tpms11A_log2 <- log2(tpms11A+1)
range(tpms11A_log2)

write.table(counts01A,"counts01A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(counts11A,"counts11A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(counts,"counts.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms_log2,"tpms_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms01A_log2,"tpms01A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpms11A_log2,"tpms11A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

library(tidyverse)
tpms01A_log2 <- read.table("tpms01A_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
tpms11A_log2 <- read.table("tpms11A_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
gene <- "SPP1"

a <- tpms01A_log2[gene,]
b <- tpms11A_log2[gene,]

a <- a %>% t() %>% as.data.frame()
b <- b %>% t() %>% as.data.frame()
write.csv(a, file = "SPP1_01A.csv")
write.csv(b, file = "SPP1_11A.csv")

a <- read.table("tpms_log2.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
a <- a %>% t() %>% as.data.frame()

a <- a %>%  mutate(group=factor(ifelse(substr(rownames(a),14,16) == "01A","Tumor","Normal"),levels = c("Normal","Tumor")))

library(ggpubr)
library(ggsci)
ggboxplot(a,
          x = "group", y = "SPP1",
          fill = "group") +
  scale_fill_lancet()+
  stat_compare_means(comparisons = list(c(1, 2)),
                     method = "wilcox.test",   
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                      symbols = c("***", "**", "*", "ns")))


library(survminer)
cut <- surv_cutpoint(surv_input,
                     time = "OS.time",
                     event = "OS",
                     variables = "SPP1")
summary(cut)


surv_grouped <- surv_categorize(cut)


surv$group <- surv_grouped[rownames(surv), "SPP1"]
table(surv$group)
library(survival)
library(survminer)

fit <- survfit(Surv(OS.time, OS) ~ group, data = surv)
ggsurvplot(fit,
           data = surv,
           pval = TRUE,
           risk.table = TRUE,
           palette = "jco")



library(data.table)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
#install.packages("arrow")
#BiocManager::install(c("AUCell", "RcisTarget"))
#BiocManager::install(c("GENIE3")) # Optional. Can be replaced by GRNBoost
#BiocManager::install(c("zoo", "mixtools", "rbokeh"))
#BiocManager::install(c("DT", "NMF", "ComplexHeatmap", "R2HTML", "Rtsne"))
#BiocManager::install(c("doMC", "doRNG"))
#devtools::install_github("aertslab/SCopeLoomR", build_vignettes = TRUE)
#devtools::install_github("aertslab/SCENIC") 
setwd("..")
setwd("Macrophage/")
scRNA=readRDS("mac.rds")
library(patchwork)
library(SCENIC)
library(harmony)
Idents(scRNA)="celltype.1"
table(scRNA$celltype.1)
scRNAsub=subset(scRNA, subset = celltype.1 %in% c("SPP1_mac"))
## GetAssayData()
exprMat <- GetAssayData(scRNAsub, slot = "data")

data(list="motifAnnotations_hgnc_v9", package="RcisTarget")
motifAnnotations_hgnc <- motifAnnotations_hgnc_v9

mydbDIR <- "SCENIC"
mydbs <- c( "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.feather","hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather")
names(mydbs) <- c("10kb","500bp")

scenicOptions <- initializeScenic(org="hgnc", 
                                  nCores=30,
                                  dbDir=mydbDIR, 
                                  dbs = mydbs,
                                  datasetTitle = "m")
saveRDS(scenicOptions, "int/scenicOptions.rds")

exprMat_dense <- as.matrix(exprMat)

genesKept <- geneFiltering(exprMat_dense, scenicOptions, 
                           minCountsPerGene = 3 * 0.01 * ncol(exprMat_dense), 
                           minSamples = ncol(exprMat_dense) * 0.01)
table(genesKept)
exprMat_filtered <- exprMat_dense[genesKept, ]
dim(exprMat_filtered)

runCorrelation(exprMat_filtered, scenicOptions)

exprMat_filtered_log <- log2(exprMat_filtered+1)

runGenie3(exprMat_filtered, scenicOptions, nParts = 20)
head("int/1.4_GENIE3_linkList.Rds")
head(readRDS("int/1.4_GENIE3_linkList.Rds") )

scenicOptions@settings$verbose <- TRUE
scenicOptions@settings$nCores <- 1
scenicOptions@settings$seed <- 123

scenicOptions <- runSCENIC_1_coexNetwork2modules(scenicOptions) 
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)  

runSCENIC_3_scoreCells(scenicOptions, exprMat=exprMat_filtered)


runSCENIC_4_aucell_binarize(scenicOptions, exprMat=exprMat_filtered) 




cellInfo <- data.frame(scRNAsub@meta.data)
colnames(cellInfo)[which(colnames(cellInfo)=="orig.ident")] <- "sample"
colnames(cellInfo)[which(colnames(cellInfo)=="seurat_clusters")] <- "clusters"
head(cellInfo) 
cellInfo <- cellInfo[,c("sample","clusters")]
saveRDS(cellInfo, file="int/cellInfo.Rds")


regulonAUC <- loadInt(scenicOptions, "aucell_regulonAUC")
regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)),]

rss <- calcRSS(AUC=getAUC(regulonAUC), cellAnnotation=cellInfo[colnames(regulonAUC), "clusters"])


str(rss)  
head(rss)
plotRSS_oneSet(rss, setName = "6")





library(GSVA)
library(msigdbr)
m_df<- msigdbr(species ="Homo sapiens",  category = "H" )
geneSets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
colnames(Mac_cells@meta.data)
table(Mac_cells$celltype.1)
Idents(Mac_cells)="celltype.1"

exp=AverageExpression(Mac_cells) 
exp=exp[["RNA"]]
exp=as.matrix(exp)
head(exp)
library(GSVA)
GSVA_hall <- gsvaParam(
  expr = as.matrix(exp),
  geneSets = geneSets
)
gsva_es <- gsva(GSVA_hall)

head(gsva_es)


rownames(gsva_es) <- gsub("^HALLMARK_", "", rownames(gsva_es))

p1=pheatmap::pheatmap(t(gsva_es), 
                      cluster_rows = FALSE,  
                      cluster_cols = TRUE,   
                      show_rownames = TRUE, 
                      show_colnames = TRUE,
                      scale = "column",  
                      color = colorRampPalette(c("#0044BB", "white", "red3"))(100))

ggsave(plot=p1,"p.pdf",width=10,height=5,dpi=300)

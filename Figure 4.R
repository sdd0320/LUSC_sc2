Idents(mac) <- "celltype.1"
table(mac@meta.data$celltype.1)
SPP1=subset(mac,celltype.1=="SPP1_mac")
table(SPP1@meta.data$stage_group_final)
Idents(SPP1)="stage_group_final"
markers <- FindMarkers(SPP1, ident.1 = "IV", ident.2 = "I", only.pos = FALSE)
top_markers <- markers %>%
  filter(avg_log2FC > 0, p_val < 0.05) %>%
  arrange(desc(avg_log2FC))
markers$change <- ifelse(
  markers$p_val < 0.05 & markers$avg_log2FC > 0, "up",
  ifelse(markers$p_val < 0.05 & markers$avg_log2FC < 0, "down", "notsig")
)
p=ggplot(markers, aes(avg_log2FC, -log10(p_val))) +xlim(-8,8)+ylim(0,25)+
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#999999") +
  geom_vline(xintercept = c(-log2(1), log2(1)), linetype = "dashed", color = "#999999") +
  geom_point(aes(color = change), size = 0.5, alpha = 0.5) +
  scale_colour_manual(values = c("notsig" = "grey", "up" = "red3", "down" = "blue")) +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = 'right')



spp1_signature_genes <- rownames(top_markers)
exp_surv_01A = read.table("exp_surv_01A.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
exp <- as.data.frame(exp_surv_01A)
gene_set <- intersect(spp1_signature_genes, colnames(exp))
library(GSVA)
library(GSEABase)
gene_sets <- list(SPP1_IVup = gene_set)  
exp=exp[,-c(1:3)]
exp_surv_clinical_01A <- read.table("exp_surv_clinical_01A.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
clinical.expr01A=exp_surv_clinical_01A[exp_surv_clinical_01A$gender == "male", ]
n=intersect(rownames(clinical.expr01A),rownames(exp_surv_01A))
clinical.expr01A=clinical.expr01A[n,]
exp_surv_01A=exp_surv_01A[n,]
exp <- as.data.frame(exp_surv_01A)
exp=exp[,-c(1:3)]
c=gene_set
length(intersect(c, colnames(exp_surv_01A)))
valid_genes <- intersect(c, colnames(exp_surv_01A))
# exp <- exp[, valid_genes]
gene_sets <- list(SPP1_IVup = valid_genes) 
gsvapar <- gsvaParam(t(as.matrix(exp)), gene_sets, maxDiff=TRUE)
gsva_score <- gsva(gsvapar)
score <- as.numeric(gsva_score[1,])
exp_surv_01A$futime <- exp_surv_01A$OS.time/365
exp_surv_01A$fustat <- exp_surv_01A$OS
cox_data <- data.frame(futime = exp_surv_01A$futime,
                       fustat = exp_surv_01A$fustat,
                       SPP1_score = score)
library(survival)
cox_model <- coxph(Surv(futime, fustat) ~ SPP1_score, data = cox_data)
summary(cox_model)
cox_data$group <- ifelse(cox_data$SPP1_score >= median(cox_data$SPP1_score), "High", "Low")
library(survminer)
fit <- survfit(Surv(futime, fustat) ~ group, data = cox_data)
ggsurvplot(fit, data = cox_data, pval = TRUE)

r.deg=top_markers
library(survival)
library(forestplot)
library(tidyverse)
exp_surv_01A = read.table("exp_surv_01A.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
exp_surv_01A <- as.data.frame(exp_surv_01A)
exp_surv_clinical_01A <- read.table("exp_surv_clinical_01A.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
clinical.expr01A=exp_surv_clinical_01A[exp_surv_clinical_01A$gender == "male", ]
n=intersect(rownames(clinical.expr01A),rownames(exp_surv_01A))
clinical.expr01A=clinical.expr01A[n,]
exp_surv_01A=exp_surv_01A[n,]
c=rownames(r.deg)
length(intersect(c, colnames(exp_surv_01A)))
valid_genes <- intersect(c, colnames(exp_surv_01A))
exp_deg_01A <- exp_surv_01A[, valid_genes]
a <- exp_surv_01A[,1:2]
identical(rownames(a),rownames(exp_deg_01A))
surv.expr <- cbind(a,exp_deg_01A)
Coxoutput <- NULL 

for(i in 3:ncol(surv.expr)){
  g <- colnames(surv.expr)[i]
  cox <- coxph(Surv(OS.time,OS) ~ surv.expr[,i], data = surv.expr) # 单变量cox模型
  coxSummary = summary(cox)
  
  Coxoutput <- rbind.data.frame(Coxoutput,
                                data.frame(gene = g,
                                           HR = as.numeric(coxSummary$coefficients[,"exp(coef)"])[1],
                                           z = as.numeric(coxSummary$coefficients[,"z"])[1],
                                           pvalue = as.numeric(coxSummary$coefficients[,"Pr(>|z|)"])[1],
                                           lower = as.numeric(coxSummary$conf.int[,3][1]),
                                           upper = as.numeric(coxSummary$conf.int[,4][1]),
                                           stringsAsFactors = F),
                                stringsAsFactors = F)
}

Coxoutput <- arrange(Coxoutput,pvalue)
gene_sig <- Coxoutput[which(Coxoutput$pvalue < 0.05),]

topgene <- gene_sig[1:10,]
tabletext <- cbind(c("Gene",topgene$gene),
                   c("HR",format(round(as.numeric(topgene$HR),3),nsmall = 3)),
                   c("lower 95%CI",format(round(as.numeric(topgene$lower),3),nsmall = 3)),
                   c("upper 95%CI",format(round(as.numeric(topgene$upper),3),nsmall = 3)),
                   c("pvalue",format(round(as.numeric(topgene$p),3),nsmall = 3)))
forestplot(labeltext=tabletext,
           mean=c(NA,as.numeric(topgene$HR)),
           lower=c(NA,as.numeric(topgene$lower)), 
           upper=c(NA,as.numeric(topgene$upper)),
           graph.pos=5,# 图在表中的列位置
           graphwidth = unit(.25,"npc"),# 图在表中的宽度比
           fn.ci_norm="fpDrawDiamondCI",# box类型选择钻石
           col=fpColors(box="#00A896", lines="#02C39A", zero = "black"),# box颜色
           
           boxsize=0.4,# box大小固定
           lwd.ci=1,
           ci.vertices.height = 0.1,ci.vertices=T,# 显示区间
           zero=1,# zero线横坐标
           lwd.zero=1.5,# zero线宽
           xticks = c(0.5,1,1.5),# 横坐标刻度根据需要可随意设置
           lwd.xaxis=2,
           xlab="Hazard ratios",
           txt_gp=fpTxtGp(label=gpar(cex=1.2),# 各种字体大小设置
                          ticks=gpar(cex=0.85),
                          xlab=gpar(cex=1),
                          title=gpar(cex=1.5)),
           hrzl_lines=list("1" = gpar(lwd=2, col="black"), # 在第一行上面画黑色实线
                           "2" = gpar(lwd=1.5, col="black"), # 在第一行标题行下画黑色实线
                           "12" = gpar(lwd=2, col="black")), # 在最后一行上画黑色实线
           lineheight = unit(.75,"cm"),# 固定行高
           colgap = unit(0.3,"cm"),
           mar=unit(rep(1.5, times = 4), "cm"),
           new_page = F
)
library(glmnet)
library(tidyverse)
library(ggplot2)
library(survival)
library(forestplot)
library(tidyverse)

gene_sig=colnames(exp_deg_01A)
rt <- cbind(exp_surv_01A[,1:2],exp_surv_01A[,gene_sig])
rt <- na.omit(rt)
rt <- rt %>% filter(rt$OS.time != 0)
rt <- cbind(rt$OS.time,rt$OS,rt[,3:ncol(rt)])
colnames(rt)[1] <- "futime"
colnames(rt)[2] <- "fustat"

set.seed(666) 
x <- as.matrix(rt[,c(3:ncol(rt))])
y <- data.matrix(Surv(rt$futime,rt$fustat))
fit <- glmnet(x, y, family = "cox", maxit = 1000)
plot(fit, xvar = "lambda", label = TRUE)

cvfit = cv.glmnet(x, y, family="cox", maxit = 1000)
plot(cvfit)

dev.off()

coef = coef(fit, s = cvfit$lambda.min)
index=which(coef != 0)
actCoef=coef[index]
lassoGene=row.names(coef)[index]
geneCoef=cbind(Gene=lassoGene,Coef=actCoef)
geneCoef   
write.csv(geneCoef,file = "geneCoef2.csv")

FinalGeneExp = rt[,lassoGene]
myFun = function(x){crossprod(as.numeric(x),actCoef)}
riskScore = apply(FinalGeneExp,1,myFun)
outCol = c("futime", "fustat", lassoGene)
risk = as.vector(ifelse(riskScore > median(riskScore), "high", "low"))
dat = cbind(rt[,outCol], riskScore=as.vector(riskScore), risk)
library(ggpubr)  
p <- ggboxplot(dat, x = "fustat", y = "riskScore",
               color = "fustat", palette = "jco",
               add = "jitter")
p <- p + stat_compare_means()   #  Add p-value
p 

library(pROC)
class(dat$fustat)
dat$fustat <- as.character(dat$fustat)
class(dat$fustat)
dat$Type <- ifelse(str_detect(dat$fustat, "0"), "alive","dead")
ROC1 <- roc(dat$Type, dat$riskScore,
            levels = c("alive", "dead"))
plot(ROC1,
     add = FALSE,   
     col = 'red',   
     legacy.axes = TRUE,   
     xlab = "1-Specificity",
     print.auc =TRUE,
     print.auc.x = 0.5,   
     print.auc.y = 0.5,   
     auc.polygon = TRUE,   
     auc.polygon.col = "#fff7f7",   
     grid = c(0.5, 0.2),   
     grid.col = c("black", "black"),   
     print.thres = TRUE)

dev.off()

rt <- dat
color=as.vector(rt$fustat)
color[color==1]="indianred1"
color[color==0]="lightseagreen"
plot(rt$futime, pch=19,
     xlab="Patients (increasing risk socre)", ylab="Survival time (Days)",
     col=color)
legend("topleft", c("Dead", "Alive"),bty="n",pch=19,col=c("indianred1","lightseagreen"),cex=1.2)
riskClass=rt[,"risk"]
lowLength=length(riskClass[riskClass=="low"])
highLength=length(riskClass[riskClass=="high"])
abline(v=lowLength,lty=2)
dev.off()


rt <- arrange(rt,riskScore)
riskClass=rt[,"risk"]
lowLength=length(riskClass[riskClass=="low"])
highLength=length(riskClass[riskClass=="high"])
line=rt[,"riskScore"]
line[line>10]=10
plot(line, type="p", pch=20,
     xlab="Patients (increasing risk socre)", ylab="Risk score",
     col=c(rep("lightseagreen",lowLength),rep("indianred1",highLength)) )
abline(h=median(rt$riskScore),v=lowLength,lty=2)
legend("topleft", c("High risk", "low Risk"),bty="n",pch=19,col=c("indianred1","lightseagreen"),cex=1.2)
dev.off()

lambda_min <- cvfit$lambda.min




Coxoutput <- NULL 
cox <- coxph(Surv(OS.time,OS) ~  age_at_index + ajcc_pathologic_stage + riskscore ,
             data = surv.expr) # 多变量cox模型
coxSummary = summary(cox)

Coxoutput <- rbind.data.frame(Coxoutput,
                              data.frame(characteristics = rownames(coxSummary$coefficients),
                                         HR = as.numeric(coxSummary$coefficients[,"exp(coef)"]),
                                         z = as.numeric(coxSummary$coefficients[,"z"]),
                                         pvalue = as.numeric(coxSummary$coefficients[,"Pr(>|z|)"]),
                                         lower = as.numeric(coxSummary$conf.int[,3]),
                                         upper = as.numeric(coxSummary$conf.int[,4]),
                                         stringsAsFactors = F),
                              stringsAsFactors = F)

write.table(Coxoutput, file = "mul_cox_results.txt",sep = "\t",row.names = F,col.names = T,quote = F)
topgene <- Coxoutput

tabletext <- cbind(c("characteristics",topgene$characteristics),
                   c("HR",format(round(as.numeric(topgene$HR),3),nsmall = 3)),
                   c("lower 95%CI",format(round(as.numeric(topgene$lower),3),nsmall = 3)),
                   c("upper 95%CI",format(round(as.numeric(topgene$upper),3),nsmall = 3)),
                   c("pvalue",format(round(as.numeric(topgene$p),3),nsmall = 3)))

pdf("forest1.pdf", width = 10, height = 7)
forestplot(labeltext=tabletext,
           mean=c(NA,as.numeric(topgene$HR)),
           lower=c(NA,as.numeric(topgene$lower)), 
           upper=c(NA,as.numeric(topgene$upper)),
           graph.pos=5,
           graphwidth = unit(.25,"npc"),
           fn.ci_norm="fpDrawDiamondCI",
           col=fpColors(box="#00A896", lines="#02C39A", zero = "black"),
           
           boxsize=0.4,
           lwd.ci=1,
           ci.vertices.height = 0.1,ci.vertices=T,
           zero=1,
           lwd.zero=1.5,
           xticks = c(0.5,1,1.5),
           lwd.xaxis=2,
           xlab="Hazard ratios",
           txt_gp=fpTxtGp(label=gpar(cex=1.2),
                          ticks=gpar(cex=0.85),
                          xlab=gpar(cex=1),
                          title=gpar(cex=1.5)),
           hrzl_lines=list("1" = gpar(lwd=2, col="black"), 
                           "2" = gpar(lwd=1.5, col="black"), 
                           "8" = gpar(lwd=2, col="black")), 
           lineheight = unit(.75,"cm"),
           colgap = unit(0.3,"cm"),
           mar=unit(rep(1.5, times = 4), "cm"),
           new_page = F
)
dev.off()

library(survival)
library(survminer)  
dat$fustat <- as.numeric(dat$fustat)

dat$futime_month <- dat$futime / 365
surv_object <- Surv(time = dat$futime_month, event = dat$fustat)
fit <- survfit(surv_object ~ risk, data = dat)
ggsurvplot(fit,
           data = dat,
           pval = TRUE,
           conf.int = TRUE, 
           risk.table = TRUE, 
           risk.table.col = "strata",
           palette = "jco", 
           legend.labs = c("High", "Low"), 
           size = 1,
           xlim = c(0,15), 
           break.time.by = 5, 
           legend.title = "",
           surv.median.line = "hv", 
           ylab = "Survival probability (%)", 
           xlab = "Time (years)", 
           risk.table.y.text = FALSE)

library(timeROC)


futime <- rt$futime    
fustat <- rt$fustat    
riskScore <- rt$riskScore  

rt$year=rt$futime/365
rt$year <- as.numeric(as.character(rt$year))
rt$fustat <- as.numeric(as.character(rt$fustat))
rt$riskScore <- as.numeric(as.character(rt$riskScore))

ROC3 <- timeROC(T=rt$year,   
                delta=rt$fustat,   
                marker=rt$riskScore,   
                cause=1,   
                weighting="marginal",   
                times=c(1, 3, 5),   
                iid=TRUE)
ROC3   

auc_vals <- round(ROC3$AUC, 3)  
legend_labels <- paste0(c("Year-1", "Year-3", "Year-5"), " (AUC = ", auc_vals, ")")


plot(ROC3, time = 1, col = "red", lwd=2)
plot(ROC3, time = 3, col = "green", add = TRUE, lwd=2)
plot(ROC3, time = 5, col = "blue", add = TRUE, lwd=2)


legend("bottomright",
       legend_labels,
       col = c("red", "green", "blue"),
       lty = 1, lwd = 2)

untar("GSE30219_RAW.tar", exdir = "GSE30219_RAW")
# 设置文件路径
library(affy)        
library(GEOquery)    
library(Biobase)     
library(dplyr)
cel_files <- list.files("GSE30219_RAW", pattern = "\\.CEL\\.gz$", full.names = TRUE)


raw_data <- ReadAffy(filenames = cel_files)

BiocManager::repositories()  
options(BioC_mirror = "https://bioconductor.org")


BiocManager::install("hgu133plus2cdf")
library(affy)
raw_data <- ReadAffy(filenames = list.files("GSE30219_RAW", pattern = "\\.CEL\\.gz$", full.names = TRUE))
expr_matrix <- exprs(rma(raw_data))  
BiocManager::install("hgu133plus2.db")
library(hgu133plus2.db)


probe2symbol <- toTable(hgu133plus2SYMBOL)


expr_df <- as.data.frame(expr_matrix)
expr_df$ProbeID <- rownames(expr_df)
expr_annot <- merge(probe2symbol, expr_df, by.x = "probe_id", by.y = "ProbeID")
range(expr_annot[,3:ncol(expr_annot)])


gse <- getGEO(filename = "GSE30219_series_matrix.txt.gz", GSEMatrix = TRUE, getGPL = FALSE)


pheno <- pData(gse)
head(pheno,5)  
colnames(pheno)
table(pheno$source_name_ch1)
table(pheno$characteristics_ch1.3)
table(pheno$characteristics_ch1.8)
clinical_info <- pheno %>%
  
  filter(source_name_ch1 == "Lung Tumour") %>%
  
  
  dplyr::select(
    geo_accession,
    histology = characteristics_ch1.3,
    gender = characteristics_ch1.2,
    age = characteristics_ch1.1,
    survival_time = characteristics_ch1.7,
    survival_status = characteristics_ch1.8
  ) %>%
  
  
  filter(grepl("SQC|SCC", histology)) %>%
  
  
  filter(!grepl("NTL", survival_status)) %>%
  
 
  mutate(
    histology = sub("histology: ", "", histology),
    gender = sub("gender: ", "", gender),
    age = as.numeric(sub("age at surgery: ", "", age)),
    survival_time = as.numeric(sub("follow-up time \\(months\\): ", "", survival_time)),
    status = ifelse(grepl("DEAD", survival_status), 1, 0)
  ) %>%  # filter(gender == "M")


head(clinical_info,5)
colnames(expr_annot) <- sub("_.*", "", colnames(expr_annot))
colnames(expr_annot) <- sub("_.*|\\..*", "", colnames(expr_annot))

shared_samples <- intersect(colnames(expr_annot), clinical_info$geo_accession)
expr <- expr_annot[, shared_samples]
expr$symbol <- expr_annot$symbol


expr_agg <- expr %>%
  group_by(symbol) %>%
  summarise_all(mean, na.rm = TRUE) %>%
  as.data.frame()
rownames(expr_agg) <- expr_agg$symbol
expr_agg$symbol <- NULL  
clinical_info <- clinical_info[clinical_info$geo_accession %in% shared_samples, ]
geneCoef=read.csv("/home/sdd/LUSC/data/0601/0727修改/0806/geneCoef_SPP1_IV_I_0_pval005.csv.csv")
geneCoef <- geneCoef_SPP1_IV_I_0_pval005

expr_t <- as.data.frame(t(expr_agg))  
geneCoef=as.data.frame(geneCoef)

geneCoef_filtered <- geneCoef[geneCoef$Gene %in% colnames(expr_t), ]


FinalGeneExp <- expr_t[, geneCoef_filtered$Gene]


geneCoef_filtered <- geneCoef_filtered[match(colnames(FinalGeneExp), geneCoef_filtered$Gene), ]

coef_vec <- as.numeric(geneCoef_filtered$Coef)


riskScore <- as.vector(as.matrix(FinalGeneExp) %*% coef_vec)


clinical_info$riskScore <- riskScore[match(clinical_info$geo_accession, rownames(FinalGeneExp))]


clinical_info$riskGroup <- ifelse(clinical_info$riskScore > median(clinical_info$riskScore), "High", "Low")
library(survival)
library(survminer)

surv_obj <- Surv(time = clinical_info$survival_time, event = as.numeric(clinical_info$status))
fit <- survfit(surv_obj ~ riskGroup, data = clinical_info)

ggsurvplot(fit, data = clinical_info, pval = TRUE, risk.table = TRUE,
           palette = c("blue", "red"), legend.title = "Risk Group")

rt <- clinical_info
rt$year=rt$survival_time/12
rt$fustat=rt$status
ROC3 <- timeROC(T=rt$year,   
                delta=rt$fustat,  
                marker=rt$riskScore,   
                cause=1,   
                weighting="marginal",   
                times=c(1, 3, 5),   
                iid=TRUE)
ROC3  
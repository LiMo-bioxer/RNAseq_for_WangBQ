
library(sva)
library(dplyr)
library(limma)
library(GEOquery)
library(readr)
library(openxlsx)         
library(FactoMineR)
library(factoextra)
library(gplots)
library(ggplot2)
library(RColorBrewer)
library(pheatmap)
library(biomaRt)
library(Rgraphviz)
library(DESeq2)
library(DOSE)
library(topGO)
library(pathview)
library(enrichplot)
library(clusterProfiler)

options(stringsAsFactors = FALSE)
rm(list=ls())


setwd("WangBQ/RNAseq")
dir.create('Result/In_vitro/Enrich')

##load data
countData <- read.xlsx("Data/In_vitro/1_genes_fpkm_expression.xlsx",rowNames = F,colNames = T)
dim(countData)

##Data preprocessing
#Extract samples
countData2 <- countData[,c(6,32:35,44:47,40:43)]

#Remove duplicate genes
countData3 <- countData2[!duplicated(countData2$gene_name), ]
rownames(countData3) <- countData3[,1]
countData3 <- countData3[,-1]

#rename
colnames(countData3) <- c("C1","C2","C3","C4","TGFB1","TGFB2","TGFB3","TGFB4",
                          "FaddT1","FaddT2","FaddT3","FaddT4")

#Remove genes that have an expression level of 0 in more than 20% of the sample
zero_counts <- apply(countData3 == 0, 1, sum)
countData4 <- countData3[-which(zero_counts > ncol(countData3)*0.2),]

#sample
countData5 <- countData4[,c(5:12)]
dir.create('Result/In_vitro/Enrich/FaddTvsT')

#group
group_list2 = c(rep('TGFB',4),rep('FaddT',4))
condition2 <- factor(group_list2,levels=c('TGFB','FaddT')) #强制control在前
coldata2 <- data.frame(row.names = colnames(countData5), condition2)
View(coldata2)


##Create a dds object
dds2 <- DESeqDataSetFromMatrix(countData = countData5, 
                              colData = coldata2, 
                              design = ~ condition2)

##Difference analysis
#Data check before analysis
dds2 <- DESeq(dds2)

#DESeq
results_genes <- results(dds2) 
results_genes <- results_genes[order(results_genes$padj),]
summary(results_genes)


#Set the threshold
resdata <- merge(as.data.frame(results_genes), 
                 as.data.frame(counts(dds2, normalized=TRUE)),
                 by="row.names",sort=FALSE)


resdata$threshold <- as.factor(ifelse(resdata$padj < 0.05 & abs(resdata$log2FoldChange) > 0.5, 
                                      ifelse(resdata$log2FoldChange > 0.5,"up","down"),"not"))


resdata$external_gene_name <-resdata$Row.names
all_gene_DESeq2 <- resdata
head(all_gene_DESeq2)


#save all result
write.csv(all_gene_DESeq2,file ="Result/In_vitro/Enrich/FaddTvsT/FaddTvsT_DESeq2_all.csv",row.names=F)



##Significantly different genes
diff_gene_DESeq2 <- subset(all_gene_DESeq2, padj < 0.05 & (log2FoldChange > 0.5 | log2FoldChange < -0.5))
diff_gene_DESeq2_up <- subset(all_gene_DESeq2, padj < 0.05 & log2FoldChange > 0.5)
diff_gene_DESeq2_down <- subset(all_gene_DESeq2, padj < 0.05 &  log2FoldChange < -0.5)

#save significant result
write.csv(diff_gene_DESeq2,'Result/In_vitro/Enrich/FaddTvsT/FaddTvsT_DESeq2_diff_genes.csv',row.names=F)


###Enrichment analysis
##GO
library(org.Mm.eg.db)
library(clusterProfiler)
erich.go.BP = enrichGO(gene = diff_gene_DESeq2_down$external_gene_name,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",   #BP、CC、MF改即可
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)

go.BP_pathway=erich.go.BP@result 
write.csv(go.BP_pathway,"Result/In_vitro/Enrich/FaddTvsT/FaddTvsT_Erich.go.BP_down_pathway.csv")


##KEGG
DEG.entrez_id = mapIds(x = org.Mm.eg.db,
                       keys =  diff_gene_DESeq2_down$external_gene_name,
                       keytype = "SYMBOL",
                       column = "ENTREZID")

erich.kegg.res <- enrichKEGG(gene = DEG.entrez_id,
                             organism = "mouse",  
                             keyType = "kegg",
                             pvalueCutoff = 1,
                             qvalueCutoff = 1)

kegg_pathway=erich.kegg.res@result
write.csv(kegg_pathway,"Result/In_vitro/Enrich/FaddTvsT/FaddTvsT_Erich.kegg_down_pathway.csv")



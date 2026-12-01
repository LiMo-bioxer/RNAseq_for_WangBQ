
library(openxlsx)         
library(magrittr)         
library(ComplexHeatmap)
library(RColorBrewer)
rm(list=ls())

setwd("WangBQ/RNAseq/Result/In_vivo")
dir.create('Heatmap')


##load pathway
res <- read.xlsx("WangBQ/RNAseq/Data/In_vivo/heatmap_down.xlsx", rowNames = T,colNames = T) %>% as.matrix()


##metadata
Group <- c(rep('C',3),rep('H',3))
Group <- factor(Group,levels=c('C','H')) 
annotation_col <- data.frame(Group)
rownames(annotation_col) <- colnames(res)

Geneset <- c(rep("Pro-fibrosis",5),rep("Pro-inflammatory",9))
Geneset <-  factor(Geneset,levels=c('Pro-fibrosis','Pro-inflammatory')) 
annotation_row <- data.frame(Geneset)
rownames(annotation_row) <- rownames(res)

my_color = colorRampPalette(c("Darkblue", "white","red"))(100)
my_color2 = colorRampPalette(rev(brewer.pal(n = 5, name ="RdBu")))(100)

##Visualization
expr_scaled <- t(scale(t(res)))

class <-  anno_block(
  gp = gpar(fill = c("#EEF2F2", "#B8C8E2", "#88C1EB"))
)

ha = HeatmapAnnotation(Group =class)

pdf("Heatmap/Downregulated_gene_pheatmap.pdf",width=4, height=6,compress=FALSE)  
Heatmap(expr_scaled, 
        col = my_color2,
        name = "zscore",
        top_annotation = ha,
        column_split = Group, 
        row_split = Geneset, 
        row_gap = unit(1, "mm"),
        column_gap = unit(1, "mm"),
        cluster_rows = F,
        cluster_columns =  F,
        show_row_names = T,
        show_column_names = F,
        row_names_side = "left",
        raster_by_magick = requireNamespace("magick", quietly = TRUE),
)
dev.off()
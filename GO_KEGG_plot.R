
library(openxlsx)     
library(dplyr)     
library(ggplot2)     
library(readxl)
library(tibble)
library(scales)
library(gground)
library(ggprism)
rm(list=ls())


setwd("WangBQ/RNAseq/Result")


#load data
infile <- file.path("GO_KEGG_pathway.xlsx")
stopifnot(file.exists(infile))


show_col("#FAD9D8")
pal <- c("#F5CFAC","#FAD9D8")
outdir  <- "WangBQ/RNAseq/Result"


plot_gokegg_bar <- function(sheet, title, outfile) {
  frame_plot_all <- data.frame(read_xlsx(infile, sheet = sheet))
  frame_plot_all <- frame_plot_all[!is.na(frame_plot_all[, 2]), ]
  
  frame_plot_all$Category <- factor(frame_plot_all$Category, levels = rev(c("GO", "KEGG")))
  frame_plot_all <- frame_plot_all %>% arrange(Category, desc(pvalue))
  frame_plot_all$Description <- factor(frame_plot_all$Description, levels = frame_plot_all$Description)
  frame_plot_all <- frame_plot_all %>% rowid_to_column("index")
  
  width <- 0.5
  xaxis_max <- max(-log10(frame_plot_all$pvalue)) + 1
  
  rect.data <- frame_plot_all %>%
    group_by(Category) %>%
    reframe(n = n()) %>%
    ungroup() %>%
    mutate(
      xmin = -3 * width,
      xmax = -2 * width,
      ymax = cumsum(n),
      ymin = lag(ymax, default = 0) + 0.6,
      ymax = ymax + 0.4
    )
  
  p <- frame_plot_all %>%
    ggplot(aes(-log10(pvalue), y = index, fill = Category)) +
    geom_round_col(aes(y = Description), width = 0.6, alpha = 0.8) +
    geom_text(aes(x = 0.2, label = Description), hjust = 0, size = 5, fontface = "bold") +
    geom_point(aes(x = -width, size = Count), shape = 21) +
    geom_text(aes(x = -width, label = Count), fontface = "bold") +
    scale_size_continuous(name = "Count", range = c(5, 10)) +
    geom_round_rect(
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Category),
      data = rect.data,
      radius = unit(1, "mm"),
      inherit.aes = FALSE
    ) +
    geom_text(
      aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = Category),
      data = rect.data,
      angle = 90,
      fontface = "bold",
      inherit.aes = FALSE
    ) +
    labs(y = NULL) +
    scale_fill_manual(name = "Category", values = pal) +
    scale_x_continuous(breaks = seq(0, xaxis_max, 2), expand = expansion(c(0, 0))) +
    theme_classic() + 
    theme(
      axis.text.y = element_blank(), 
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_text(hjust = 0.5,size = 16,face = "bold"),
      legend.title = element_text(hjust = 0),
      legend.text = element_text(hjust = 0)  
    ) +
    ggtitle(title)
  
  ggsave(outfile, p, width = 10, height = 10)
  message("Saved: ", outfile)
}



p1 <-plot_gokegg_bar(
  sheet = 1,
  title = "FaddT vs T, Downregulated",
  outfile = file.path(outdir, "GO_KEGG_down_pathway.pdf")
)


p2 <- plot_gokegg_bar(
  sheet = 2,
  title = "FaddT vs T, Upregulated",
  outfile = file.path(outdir, "GO_KEGG_up_pathway.pdf")
)




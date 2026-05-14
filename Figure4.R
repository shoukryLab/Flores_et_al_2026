#ANALYSIS OF MAIT CELL PROPORTION
#Differences in cell type proportions with Propeller
library(speckle)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

##Run test
results <- propeller(clusters = seurat_harmony@meta.data$cluster_names, 
          sample = seurat_harmony@meta.data$sample_id, 
          group = seurat_harmony@meta.data$condition) #All SR vs all CI (t-test)
results

library(writexl)
write_xlsx(results, "./results_propeller_CD8_SRvsCI.xlsx")


#COMPARISON OF MAIT CELL PROFILE
#Define markers
markers <- c("ZBTB16", "BCL2", "CCL4", "CCL4L2", "CXCR3", "FGL2", "GIMAP5", "HLA-E", "IL2RB", 
             "INPP4B", "KLRB1", "KLRC1", "KLRC2", "KLRC3", "KLRC4", "KLRD1", "NKG7", 
             "SLAMF7", "XCL1", "XCL2", 
             "AQP3", "AVPI1", "BLK", "CCR2", "CCR6", "CD7", "EMB", "ICOS", "IL17RE", 
             "IL1R1", "IL23R", "IL7R", "ITGAE", "MAF", "PXDC1", "RORC", "S100A4", 
             "SERPINB1", "TNFRSF25", 
             "GZMB", "GZMH", "GNLY", "IFNG", "TNF")

#Visualization
library(Seurat)
library(dplyr)
library(ggplot2)

seurat_harmony@meta.data <- seurat_harmony@meta.data %>%
  mutate(cl_cond_tp = paste(cluster_names, condition, timepoint, sep = "_"))
head(seurat_harmony)

Idents(object = seurat_harmony) <- "cl_cond_tp"

DotPlot(subset(seurat_harmony, idents = c("MAIT_SR_EA", "MAIT_CI_EA")), 
        features = markers, cols = c("seashell2", "darkorchid4")) + 
  RotatedAxis() + labs(x = "", y = "") +
  guides(colour = guide_colourbar(title = "Average\nExpression"),
         size = guide_legend(title = "Percent\nExpressed")) +
  theme(legend.title = element_text(face = "bold", size = 14), 
        axis.text.y = element_text(face = "bold", size = 14),
        axis.text.x = element_text(face = "bold", size = 14)) +
  scale_y_discrete(labels = c("MAIT_SR_EA" = "SR-EA", "MAIT_CI_EA" = "CI-EA"))

#SINGLE-CELL GENE SET ENRICHMENT ANALYSIS
#Load libraries
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Single-cell GSEA using ESCAPE
remotes::install_github("BorchLab/escape")

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("msigdb")

devtools::install_github("rcastelo/GSVA")

library(msigdb)
library(escape)

#Get gene sets
GS.hallmark <- getGeneSets(library = "H")

#Calculate enrichment score
seurat_harmony <- runEscape(seurat_harmony, 
                            method = "UCell",
                            gene.sets = GS.hallmark, 
                            groups = 5000, 
                            min.size = 0,
                            new.assay.name = "escape.UCell")

#Normalization
seurat_harmony <- performNormalization(seurat_harmony, 
                                       assay = "escape.UCell", 
                                       gene.sets = GS.hallmark, 
                                       scale.factor = seurat_harmony$nFeature_RNA)

#Visualization
heatmapEnrichment(seurat_harmony, 
                  group.by = "timepoint",
                  facet.by = "condition",
                  gene.set.use = "all",
                  assay = "escape.UCell_normalized",
                  palette = "Inferno")

saveRDS(seurat_harmony, "./seurat_CD8_AP_final.rds")

#Extract enrichment scores
escape_matrix <- GetAssayData(seurat_harmony, 
                              assay = "escape.UCell_normalized", 
                              layer = "data")

escape_df <- as.data.frame(t(escape_matrix)) #Transpose so cells are rows and gene sets are columns

escape_df$timepoint <- seurat_harmony$timepoint
escape_df$condition <- seurat_harmony$condition

library(dplyr)
escape_summary <- escape_df %>%
  group_by(timepoint, condition) %>%
  summarise(across(where(is.numeric), \(x) mean(x, na.rm = TRUE)))
library(writexl)
write_xlsx(escape_summary, "./GSEA_CD8_enrichment_scores.xlsx")


#GENE SIGNATURE SCORING
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
BiocManager::install("UCell")

#Load libraries
library(Seurat)
library(UCell)
library(ggplot2)
library(msigdbr)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Define signatures
markers <- list()

oxphos_genes <- msigdbr(species = "Homo sapiens", collection = "H", subcategory = NULL) %>%
  dplyr::filter(gs_name == "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
markers$OXPHOS <- unique(oxphos_genes$gene_symbol)

glycolysis_genes <- msigdbr(species = "Homo sapiens", collection = "H", subcategory = NULL) %>%
  dplyr::filter(gs_name == "HALLMARK_GLYCOLYSIS")
markers$Glycolysis <- unique(glycolysis_genes$gene_symbol)

hypoxia_genes <- msigdbr(species = "Homo sapiens", collection = "H", subcategory = NULL) %>%
  dplyr::filter(gs_name == "HALLMARK_HYPOXIA")
markers$Hypoxia <- unique(hypoxia_genes$gene_symbol)

#Run UCell
seurat_harmony <- AddModuleScore_UCell(seurat_harmony, features = markers)

#Visualization
signatures <- paste0(names(markers), "_UCell")

for (f in signatures) {
  p <- VlnPlot(seurat_harmony, features = f, group.by = "timepoint", split.by = "condition", 
               pt.size = 0, cols = c("CI" = "indianred1", "SR" = "dodgerblue3")) +
    ggtitle(paste(sub("_UCell", "", f), "Signature")) +
    labs(x = "", y = "Score") +
    theme(axis.text.x  = element_text(angle = 0, hjust = 0.5, size = 18, face = "bold"), 
          axis.title.y = element_text(size = 18, face = "bold"), 
          axis.text.y  = element_text(size = 16, face = "bold"), 
          legend.text  = element_text(size = 18, face = "bold"), 
          legend.key.size = unit(0.6, "cm"),
          plot.title = element_text(size = 18, face = "bold"))
  
  print(p)
}

#Pseudobulk for statistical analysis
library(dplyr)
library(ggplot2)
library(ggpubr)

meta <- seurat_harmony@meta.data
signatures <- paste0(names(markers), "_UCell")

for (sig in signatures) {
  
  #Mean-based pseudobulk
  pseudobulk_mean <- meta %>%
    group_by(sample_id, condition) %>%
    summarise(mean_score = mean(.data[[sig]], na.rm = TRUE), .groups = "drop")
  
  #Median-based pseudobulk
  pseudobulk_median <- meta %>%
    group_by(sample_id, condition) %>%
    summarise(median_score = median(.data[[sig]], na.rm = TRUE), .groups = "drop")
  
  #Statistical tests
  p_mean <- wilcox.test(mean_score ~ condition, data = pseudobulk_mean)$p.value
  p_median <- wilcox.test(median_score ~ condition, data = pseudobulk_median)$p.value
  
  #Mean plot
  p_mean <- ggplot(pseudobulk_mean, aes(x = condition, y = mean_score, color = condition)) +
    geom_jitter(width = 0.1, size = 3) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    stat_pvalue_manual(
      data.frame(group1 = "SR",
                 group2 = "CI",
                 y.position = max(pseudobulk_mean$mean_score) * 1.05,
                 label = ifelse(p_mean > 0.06, "ns", sprintf("p = %.3f", p_mean))),
      label = "label", tip.length = 0.1) +
    scale_color_manual(values = c("SR" = "dodgerblue1",
                                  "CI" = "indianred1")) +
    labs(title = paste("Mean", sub("_UCell", "", sig)), 
         x = "", 
         y = "Score") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
          axis.text.x = element_text(size = 18, face = "bold"),
          axis.title.y = element_text(size = 18, face = "bold"),
          axis.text.y = element_text(size = 16, face = "bold"),
          legend.position = "none")
  
  print(p_mean)
  
  #Median plot
  p_median <- ggplot(pseudobulk_median, aes(x = condition, y = median_score, color = condition)) +
    geom_jitter(width = 0.1, size = 3) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    stat_pvalue_manual(
      data.frame(group1 = "SR",
                 group2 = "CI",
                 y.position = max(pseudobulk_median$median_score) * 1.05,
                 label = ifelse(p_median > 0.06, "ns", sprintf("p = %.3f", p_median))),
      label = "label", tip.length = 0.1) +
    scale_color_manual(values = c("SR" = "dodgerblue1",
                                  "CI" = "indianred1")) +
    labs(title = paste("Median", sub("_UCell", "", sig)), 
         x = "", 
         y = "Score") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
          axis.text.x = element_text(size = 18, face = "bold"),
          axis.title.y = element_text(size = 18, face = "bold"),
          axis.text.y = element_text(size = 16, face = "bold"),
          legend.position = "none")
  
  print(p_median)
}

#OXPHOS signature per cluster
clusters <- levels(Idents(seurat_harmony))

plots <- list()
for (cl in clusters) {
  plots[[cl]] <- VlnPlot(seurat_harmony, features = "OXPHOS_UCell", group.by = "timepoint",
    split.by = "condition", idents = cl, pt.size = 0, 
    cols = c("CI" = "indianred1", "SR" = "dodgerblue3")) +
    ggtitle(paste("OXPHOS Signature - Cluster", cl)) +
    labs(x = "", y = "Score") +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 18, face = "bold"), 
          axis.title.y = element_text(size = 18, face = "bold"), 
          axis.text.y = element_text(size = 16, face = "bold"), 
          legend.text = element_text(size = 18, face = "bold"), 
          legend.key.size = unit(0.6, "cm"),
          plot.title = element_text(size = 18, face = "bold"))
}

plots[[5]]

#Correlation analyses
meta <- seurat_harmony@meta.data

cor.test(meta$OXPHOS_UCell[meta$condition == "SR"],
         meta$Exhaustion_UCell[meta$condition == "SR"],
         method = "spearman")

cor.test(meta$OXPHOS_UCell[meta$condition == "CI"],
         meta$Exhaustion_UCell[meta$condition == "CI"],
         method = "spearman")

library(ggplot2)
library(patchwork)

p_sr <- ggplot(meta[meta$condition == "SR", ], 
               aes(x = OXPHOS_UCell, y = Exhaustion_UCell)) +
  geom_point(alpha = 0.3, size = 0.1, color = "dodgerblue3") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  theme_classic() +
  labs(title = "SR", x = "OXPHOS score", y = "Exhaustion score") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.text.x = element_text(size = 14, face = "bold"),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"), 
        axis.text.y = element_text(size = 14, face = "bold"))

p_ci <- ggplot(meta[meta$condition == "CI", ], 
               aes(x = OXPHOS_UCell, y = Exhaustion_UCell)) +
  geom_point(alpha = 0.3, size = 0.1, color = "indianred1") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  theme_classic() +
  labs(title = "CI", x = "OXPHOS score", y = "Exhaustion score") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.text.x = element_text(size = 14, face = "bold"),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"), 
        axis.text.y = element_text(size = 14, face = "bold"))

p_sr + p_ci

saveRDS(seurat_harmony, "./seurat_CD8_AP_final.rds")

#EXPRESSION OF METABOLIC GENES
genes <- c("SLC2A1", "CPT1A", "CYCS", "SDHA", "G6PD")

for (gene in genes) {
  
  #Expression across clusters
  p1 <- FeaturePlot(seurat_harmony, features = gene, cols = c("honeydew", "darkorchid4"))
  
  print(p1)
  
  #Expression per group
  p2 <- VlnPlot(seurat_harmony, features = gene, group.by = "timepoint", split.by = "condition", 
          pt.size = 0, cols = c("CI" = "indianred1", "SR" = "dodgerblue3")) +
    theme(axis.title.x = element_blank(),
          axis.title.y = element_text(size = 16, face = "bold"),
          axis.text.x = element_text(angle = 0, size = 14, face = "bold", hjust = 0.5),
          axis.text.y  = element_text(size = 14),
          legend.text = element_text(size = 14, face = "bold"))
  
  print(p2)
}

#Statistical analysis
library(dplyr)
library(ggplot2)
library(ggpubr)

meta <- seurat_harmony@meta.data

##Add gene expression from assay to metadata
for (gene in genes) {
  meta[[gene]] <- FetchData(seurat_harmony, vars = gene)[[1]]
}

##Do analysis
for (gene in genes) {
  
  #Pseudobulk mean expression per sample
  pseudobulk_mean <- meta %>% 
    group_by(sample_id, condition) %>%
    summarise(mean_expr = mean(.data[[gene]], na.rm = TRUE), .groups = "drop")
  
  #Statistical test
  p_val <- wilcox.test(mean_expr ~ condition, data = pseudobulk_mean)$p.value
  print(paste("p-value for", gene, ":", p_val))
  
  #Plot
  p3 <- ggplot(pseudobulk_mean, aes(x = condition, y = mean_expr, color = condition)) + 
    geom_jitter(width = 0.1, size = 3) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    stat_pvalue_manual(
      data.frame(group1 = "SR", 
                 group2 = "CI", 
                 y.position = max(pseudobulk_mean$mean_expr) * 1.05, 
                 label = ifelse(p_val > 0.06, "ns", sprintf("p = %.3f", p_val))), 
      label = "label", tip.length = 0.1) + 
    scale_color_manual(values = c("SR" = "dodgerblue1",
                                  "CI" = "indianred1")) +
    labs(title = paste("Mean", gene, "expression"), 
         x = "", 
         y = paste(gene, "expression")) + 
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.title.y = element_text(size = 14, face = "bold"),
          axis.text.y = element_text(size = 12, face = "bold"),
          legend.position = "none")
  
  print(p3)
}

##Expression at early acute
subset_seurat <- subset(seurat_harmony, subset = timepoint == "EA")
meta <- subset_seurat@meta.data

for (gene in genes) {
  meta[[gene]] <- FetchData(subset_seurat, vars = gene)[[1]]
}

for (gene in genes) {
  
  #Pseudobulk mean expression per sample
  pseudobulk_mean <- meta %>% 
    group_by(sample_id, condition) %>%
    summarise(mean_expr = mean(.data[[gene]], na.rm = TRUE), .groups = "drop")
  
  #Statistical test
  p_val <- wilcox.test(mean_expr ~ condition, data = pseudobulk_mean)$p.value
  print(paste("p-value for", gene, ":", p_val))
  
  #Plot
  p3 <- ggplot(pseudobulk_mean, aes(x = condition, y = mean_expr, color = condition)) + 
    geom_jitter(width = 0.1, size = 3) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    stat_pvalue_manual(
      data.frame(group1 = "SR", 
                 group2 = "CI", 
                 y.position = max(pseudobulk_mean$mean_expr) * 1.05, 
                 label = ifelse(p_val > 0.06, "ns", sprintf("p = %.3f", p_val))), 
      label = "label", tip.length = 0.1) + 
    scale_color_manual(values = c("SR" = "dodgerblue1",
                                  "CI" = "indianred1")) +
    labs(title = paste("Mean", gene, "expression"), 
         x = "", 
         y = paste(gene, "expression")) + 
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.title.y = element_text(size = 14, face = "bold"),
          axis.text.y = element_text(size = 12, face = "bold"),
          legend.position = "none")
  
  print(p3)
}

#Expression of metabolic genes in exhausted cluster
for (gene in genes) {
  p4 <- VlnPlot(seurat_harmony, features = gene, group.by = "timepoint", 
          split.by = "condition", idents = "Exhausted", 
          pt.size = 0, cols = c("CI" = "indianred1", "SR" = "dodgerblue3")) + 
    ggtitle(paste(gene, "Expression - Exhausted Cluster")) +
    labs(x = "") + theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 16, face = "bold"),
                         axis.title.y = element_text(size = 18, face = "bold"),
                         axis.text.y = element_text(size = 14, face = "bold"),
                         legend.text = element_text(size = 14, face = "bold"),
                         legend.key.size = unit(0.6, "cm"))
  
  print(p4)
}

#TCR ANALYSIS
#Load libraries
library(scRepertoire)
library(ggplot2)
library(Seurat)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/VDJ/CD8")

#Load and process contig data
contig_list <- lapply(list.files(pattern = "AP-CD8-"), function(i){
  read.csv(
    paste0("./",i,"/filtered_contig_annotations.csv")
  )
})
names(contig_list) <- list.files(pattern = "AP-CD8-")
id <- c("1961" = "SR1", "5162" = "SR2", "3685" = "SR3", "4720" = "SR4", 
        "5302" = "CI1", "5108" = "CI2", "5098" = "CI3", "5075" = "CI4")
new_names <- sapply(names(contig_list), function(x) {
  number <- strsplit(x, "-")[[1]][1]
  code <- id[[number]]
  gsub(number, code, x)
})
names(contig_list) <- new_names
names(contig_list) <- gsub("-AP-CD8-", "-", names(contig_list))

head(contig_list[[1]])

#Combine contigs into clones
combined.TCR <- combineTCR(contig_list,
                           samples = names(contig_list),
                           removeNA = FALSE,
                           removeMulti = FALSE,
                           filterMulti = FALSE)

head(combined.TCR[[1]])

#Add variable
samples <- names(contig_list)
combined.TCR <- addVariable(combined.TCR,
                            variable.name = "condition",
                            variables = c(rep("SR", 9), rep("CI", 5), rep("SR", 3), "CI"))

timepoint_ids <- sapply(samples, function(x) {
  parts <- strsplit(x, "-")[[1]]
  parts[3]
})
combined.TCR <- addVariable(combined.TCR,
                            variable.name = "timepoint",
                            variables = timepoint_ids)

head(combined.TCR[[1]])

#Export the paired clonotypes
exportClones(combined.TCR, write.file = T, file.name = "clones_CD8_AP.csv")
saveRDS(combined.TCR, "./combined_TCR_CD8_AP.rds")

#Combine clones and Seurat object
seurat_harmony <- readRDS("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8/seurat_CD8_AP_final.rds")
DimPlot(seurat_harmony, reduction = "umap", label = T, pt.size = 0.3, label.size = 5) + NoLegend()
table(Idents(seurat_harmony))
head(seurat_harmony)

cell.barcodes <- rownames(seurat_harmony[[]])
cell.barcodes <- stringr::str_split(cell.barcodes, "_", simplify = TRUE)[, 1]
cell.barcodes <- paste0(seurat_harmony$orig.ident, "_", cell.barcodes)
seurat_harmony <- RenameCells(seurat_harmony, new.names = cell.barcodes)
head(seurat_harmony)

seurat_TCR <- combineExpression(combined.TCR, 
                                seurat_harmony, 
                                cloneCall="aa",
                                proportion = TRUE) 

saveRDS(seurat_TCR, "./seurat_TCR_CD8_AP.rds")

#Interconnection of clusters
library(circlize)
library(scales)
library(RColorBrewer)

##Assign colors to each cluster
n_clusters <- length(levels(Idents(seurat_harmony)))
cluster_colors <- brewer.pal(n_clusters, "Set3")
names(cluster_colors) <- levels(Idents(seurat_harmony))

##Subset per condition and timepoint
seurat_TCR$group <- paste0(seurat_TCR$condition, "_", seurat_TCR$timepoint)

subset_SREA <- subset(seurat_TCR, group == "SR_EA")
circles_SREA <- getCirclize(subset_SREA, group.by = "cluster_names")
chordDiagram(circles_SREA, self.link = 1, grid.col = cluster_colors, grid.border = "black")

subset_SRFU <- subset(seurat_TCR, group == "SR_FU")
circles_SRFU <- getCirclize(subset_SRFU, group.by = "cluster_names")
chordDiagram(circles_SRFU, self.link = 1, grid.col = cluster_colors, grid.border = "black")

subset_CIEA <- subset(seurat_TCR, group == "CI_EA")
circles_CIEA <- getCirclize(subset_CIEA, group.by = "cluster_names")
chordDiagram(circles_CIEA, self.link = 1, grid.col = cluster_colors, grid.border = "black")

subset_CIFU <- subset(seurat_TCR, group == "CI_FU")
circles_CIFU <- getCirclize(subset_CIFU, group.by = "cluster_names")
chordDiagram(circles_CIFU, self.link = 1, grid.col = cluster_colors, grid.border = "black")

#Alluvial plots highlighting top 10 clones per sample
##SR_EA
top10_SR_EA <- clonalCompare(combined.TCR, top.clones = 10, 
                             samples = c("SR1-E2-EA", "SR1-NS5A-EA",
                                         "SR2-NS3-EA", "SR2-NS4AB-EA",
                                         "SR3-NS4AB-EA", "SR3-NS5B-EA",
                                         "SR4-CORE-EA"),
                             cloneCall = "aa", graph = "alluvial",
                             exportTable = T,
                             relabel.clones = F)

library(dplyr)
top10_SR_EA <- top10_SR_EA %>%
  group_by(Sample) %>%
  arrange(desc(Proportion), .by_group = T) %>%
  slice_head(n = 10) %>%
  ungroup()
View(top10_SR_EA)

clon10 <- top10_SR_EA$clones
clon10 <- as.character(clon10)
clon10

alluvialClones(subset_SREA, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clon10) + 
  scale_fill_manual(values = c("grey", "#701069"))

##SR_FU
top10_SR_FU <- clonalCompare(combined.TCR, top.clones = 10, 
                             samples = c("SR1-E2-FU",
                                         "SR2-NS3-FU",
                                         "SR3-NS4AB-FU", "SR3-NS5B-FU",
                                         "SR4-CORE-FU"),
                             cloneCall = "aa", graph = "alluvial",
                             exportTable = T,
                             relabel.clones = F)

library(dplyr)
top10_SR_FU <- top10_SR_FU %>%
  group_by(Sample) %>%
  arrange(desc(Proportion), .by_group = T) %>%
  slice_head(n = 10) %>%
  ungroup()
View(top10_SR_FU)

clon10 <- top10_SR_FU$clones
clon10 <- as.character(clon10)
clon10

alluvialClones(subset_SRFU, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clon10) + 
  scale_fill_manual(values = c("grey", "#701069"))

##CI_EA
top10_CI_EA <- clonalCompare(combined.TCR, top.clones = 10, 
                             samples = c("CI1-NS5A-EA",
                                         "CI2-P7NS2-EA",
                                         "CI3-NS5B-EA",
                                         "CI4-NS5A-EA"),
                             cloneCall = "aa", graph = "alluvial",
                             exportTable = T,
                             relabel.clones = F)

library(dplyr)
top10_CI_EA <- top10_CI_EA %>%
  group_by(Sample) %>%
  arrange(desc(Proportion), .by_group = T) %>%
  slice_head(n = 10) %>%
  ungroup()
View(top10_CI_EA)

clon10 <- top10_CI_EA$clones
clon10 <- as.character(clon10)
clon10

alluvialClones(subset_CIEA, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clon10) + 
  scale_fill_manual(values = c("grey", "#701069"))

##CI_FU
top10_CI_FU <- clonalCompare(combined.TCR, top.clones = 10, 
                             samples = c("CI2-P7NS2-FU",
                                         "CI3-NS5B-FU"),
                             cloneCall = "aa", graph = "alluvial",
                             exportTable = T,
                             relabel.clones = F)

library(dplyr)
top10_CI_FU <- top10_CI_FU %>%
  group_by(Sample) %>%
  arrange(desc(Proportion), .by_group = T) %>%
  slice_head(n = 10) %>%
  ungroup()
View(top10_CI_FU)

clon10 <- top10_CI_FU$clones
clon10 <- as.character(clon10)
clon10

alluvialClones(subset_CIFU, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clon10) + 
  scale_fill_manual(values = c("grey", "#701069"))

#Gene expression profile over time
##Create a table of clonotype × timepoint
meta <- seurat_TCR@meta.data
ct_tab <- table(meta$CTaa, meta$timepoint)

##Find clonotypes present in both EA and FU
shared_clones <- rownames(ct_tab)[ ct_tab[, "EA"] > 0 & ct_tab[, "FU"] > 0 ]
length(shared_clones)  #How many shared clonotypes?

##Subset Seurat object to just shared clonotypes
shared_seurat <- subset(seurat_TCR, subset = CTaa %in% shared_clones)

##Compare gene expression of top 20 most expanded clones per condition
library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)

genes <- c("SELL", "CCR7", "LEF1", "TCF7",
           "KLRG1", "IL2RA", "TBX21", "IFNG", "TNF", "GZMB", "PRF1", "CCL3", "CCL4",
           "IL7R", "EOMES", "GZMK",
           "CX3CR1", "FGFBP2",
           "TOX", "PDCD1", "HAVCR2", "LAG3", "CTLA4", "TIGIT", "ENTPD1",
           "SLC4A10","TRAV1-2", "ZBTB16", "KLRB1",
           "FCGR3A")

df <- FetchData(shared_seurat, 
                vars = c(genes, "CTaa", "timepoint", "condition"))

avg_expr <- df %>%
  group_by(CTaa, condition, timepoint) %>%
  summarize(across(all_of(genes), mean, .names = "mean_{.col}"),
            .groups = "drop")

##Count cells per clonotype per condition
top_clones_cond <- df %>%
  group_by(condition, CTaa) %>% 
  summarise(n_cells = n(), .groups = "drop") %>%
  arrange(condition, desc(n_cells)) %>%
  group_by(condition) %>%
  slice_head(n = 20) %>%   #Top 20 within each condition
  ungroup()
library(writexl)
write_xlsx(top_clones_cond, "./top_clones_condition_CD8.xlsx")

##Extract the unique clonotype IDs
top_ctaas <- unique(top_clones_cond$CTaa)

##Filter avg_expr to only top clones
avg_expr_filtered <- avg_expr %>%
  filter(CTaa %in% top_ctaas)

##Heatmap
long <- avg_expr_filtered %>%
  pivot_longer(cols      = starts_with("mean_"),
               names_to  = "mean_gene",
               values_to = "mean_exp") %>%
  mutate(gene  = sub("^mean_", "", mean_gene),
         col   = paste(timepoint, gene, sep = "_"))

heatmap_df <- long %>%
  select(CTaa, col, mean_exp) %>%
  pivot_wider(names_from  = col,
              values_from = mean_exp) %>%
  column_to_rownames("CTaa")

anno_row <- top_clones_cond %>% 
  group_by(CTaa) %>% 
  summarize(Group = case_when(
    all(condition == "SR") & n() == 1    ~ "SR",
    all(condition == "CI") & n() == 1    ~ "CI",
    TRUE                                 ~ "Other"),
    .groups = "drop") %>%
  column_to_rownames("CTaa")

annotation_colors <- list(Group = c(`SR` = "dodgerblue1",
                                    `CI` = "indianred1"))

ordered_clones <- anno_row %>%
  arrange(factor(Group, levels = c("SR", "CI"))) %>%
  rownames()

library(gridExtra)
ea_df <- heatmap_df[, grepl("^EA_", colnames(heatmap_df))]
fu_df <- heatmap_df[, grepl("^FU_", colnames(heatmap_df))] #Split the expression data

colnames(ea_df) <- gsub("^EA_", "", colnames(ea_df))
colnames(fu_df) <- gsub("^FU_", "", colnames(fu_df)) #Clean column names

ea_heatmap <- pheatmap(ea_df[ordered_clones, ], 
                       cluster_rows = FALSE, 
                       cluster_cols = FALSE, 
                       scale = "row",
                       annotation_row = anno_row, 
                       annotation_colors = annotation_colors, 
                       silent = TRUE, 
                       main = "Early Acute",
                       breaks = seq(-3, 3, length.out = 101))

fu_heatmap <- pheatmap(fu_df[ordered_clones, ], 
                       cluster_rows = FALSE, 
                       cluster_cols = FALSE, 
                       scale = "row",
                       annotation_row = anno_row, 
                       annotation_colors = annotation_colors, 
                       silent = TRUE, 
                       main = "Follow-Up",
                       breaks = seq(-3, 3, length.out = 101))

grid.arrange(grobs = list(ea_heatmap[[4]], fu_heatmap[[4]]), ncol = 2)

##Lineplot
long$gene <- factor(long$gene, levels = genes)

ggplot() +
  # Individual clone lines
  geom_line(data = long, aes(x = timepoint, y = mean_exp, group = CTaa, color = condition),
            alpha = 0.4) +
  # Mean line for SR
  stat_summary(data = long %>% filter(condition == "SR"),
               aes(x = timepoint, y = mean_exp, group = 1),
               fun = mean, geom = "line", color = "dodgerblue4", linewidth = 1.2) +
  # Mean line for CI
  stat_summary(data = long %>% filter(condition == "CI"),
               aes(x = timepoint, y = mean_exp, group = 1),
               fun = mean, geom = "line", color = "indianred3", linewidth = 1.3) +
  facet_wrap(~ gene, scales = "free_y", ncol = 10) +
  scale_color_manual(values = c("SR" = "dodgerblue1", "CI" = "indianred1")) +
  theme_minimal() +
  labs(title = "Gene Expression Over Time by Clonotype",
       x = "Timepoint",
       y = "Mean Expression")

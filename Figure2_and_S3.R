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
circos.par(gap.after = 7)
par(font = 2)
chordDiagram(circles_SREA, 
             self.link = 1, 
             grid.col = cluster_colors, 
             grid.border = "black",
             annotationTrackHeight = c(0.08, 0.05),
             scale = FALSE)
circos.clear()

subset_SRFU <- subset(seurat_TCR, group == "SR_FU")
circles_SRFU <- getCirclize(subset_SRFU, group.by = "cluster_names")
circos.par(gap.after = 7)
chordDiagram(circles_SRFU, 
             self.link = 1, 
             grid.col = cluster_colors, 
             grid.border = "black",
             annotationTrackHeight = c(0.08, 0.05),
             scale = FALSE)
circos.clear()

subset_CIEA <- subset(seurat_TCR, group == "CI_EA")
circles_CIEA <- getCirclize(subset_CIEA, group.by = "cluster_names")
circos.par(gap.after = 7)
chordDiagram(circles_CIEA, 
             self.link = 1, 
             grid.col = cluster_colors, 
             grid.border = "black",
             annotationTrackHeight = c(0.08, 0.05),
             scale = FALSE)
circos.clear()

subset_CIFU <- subset(seurat_TCR, group == "CI_FU")
circles_CIFU <- getCirclize(subset_CIFU, group.by = "cluster_names")
circos.par(gap.after = 7)
chordDiagram(circles_CIEA, 
             self.link = 1, 
             grid.col = cluster_colors, 
             grid.border = "black",
             annotationTrackHeight = c(0.08, 0.05),
             scale = FALSE)
circos.clear()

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
  dplyr::select(CTaa, col, mean_exp) %>%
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
                       breaks = seq(-3, 3, length.out = 101),
                       fontsize = 14,
                       fontsize_row = 11,
                       fontsize_col = 11,
                       border_color = "grey60",     
                       cellwidth = NA,              
                       cellheight = NA)

fu_heatmap <- pheatmap(fu_df[ordered_clones, ], 
                       cluster_rows = FALSE, 
                       cluster_cols = FALSE, 
                       scale = "row",
                       annotation_row = anno_row, 
                       annotation_colors = annotation_colors, 
                       silent = TRUE, 
                       main = "Follow-Up",
                       breaks = seq(-3, 3, length.out = 101),
                       fontsize = 14,
                       fontsize_row = 11,
                       fontsize_col = 11,
                       border_color = "grey60",     
                       cellwidth = NA,              
                       cellheight = NA)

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
  facet_wrap(~ gene, scales = "free_y", ncol = 5) +
  scale_color_manual(values = c("SR" = "dodgerblue1", "CI" = "indianred1")) +
  theme_minimal() +
  labs(title = "Gene Expression Over Time by Clonotype",
       x = "Timepoint",
       y = "Mean Expression",
       color = "Condition")


#SEURAT OBJECT OF EA SAMPLES ONLY FOR RNA VELOCITY ANALYSIS
#Load libraries
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
library(harmony)
library(DoubletFinder)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")

#Load files
counts <- lapply(list.files(pattern = "AP-CD8-.*-EA"), function(i){
  Read10X(
    data.dir = paste0("./",i,"/sample_filtered_feature_bc_matrix/")
  )
})
names(counts) <- list.files(pattern = "AP-CD8-.*-EA")
id <- c("1961" = "SR1", "5162" = "SR2", "3685" = "SR3", "4720" = "SR4", 
        "5302" = "CI1", "5108" = "CI2", "5098" = "CI3", "5075" = "CI4")
new_names <- sapply(names(counts), function(x) {
  number <- strsplit(x, "-")[[1]][1]
  code <- id[[number]]
  gsub(number, code, x)
})
names(counts) <- new_names
names(counts) <- gsub("-AP-CD8-", "-", names(counts))

#Create Seurat objects
seurat_list <- lapply(1:length(counts), function(i){
  CreateSeuratObject(counts = counts[[i]], project = names(counts)[i])
})
names(seurat_list) <- names(counts)

#Quality control
##Mitochondrial genes
for (i in 1:length(seurat_list)) {
  seurat_list[[i]][["percent.mt"]] <- PercentageFeatureSet(seurat_list[[i]], "^MT-")
}

##Violin plots
for(i in 1:length(seurat_list)){
  plot <- VlnPlot(seurat_list[[i]], 
                  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  print(plot)
}

##Scatter plots
for(i in 1:length(seurat_list)){
  plot1 <- FeatureScatter(seurat_list[[i]], 
                          feature1 = "nCount_RNA", 
                          feature2 = "percent.mt")
  plot2 <- FeatureScatter(seurat_list[[i]], 
                          feature1 = "nCount_RNA", 
                          feature2 = "nFeature_RNA")
  print(plot1 + plot2)
}

##Remove cells
for (i in 1:length(seurat_list)) {
  seurat_list[[i]] <- subset(seurat_list[[i]], 
                             subset = nFeature_RNA > 250 & percent.mt < 5)
}

#Normalization
for (i in 1:length(seurat_list)) {
  seurat_list[[i]] <- NormalizeData(seurat_list[[i]])
}

#Feature selection
for (i in 1:length(seurat_list)) {
  seurat_list[[i]] <- FindVariableFeatures(seurat_list[[i]])
}

#Scaling
for (i in 1:length(seurat_list)) {
  seurat_list[[i]] <- ScaleData(seurat_list[[i]])
}

#PCA
for (i in 1:length(seurat_list)) {
  seurat_list[[i]] <- RunPCA(seurat_list[[i]], npcs = 50)
}

#Remove doublets with DoubletFinder
##Run parameter optimization with paramSweep
for(i in 1:length(seurat_list)){
  sweep_res <- paramSweep(seurat_list[[i]])
  
  summarizeSweep(sweep_res, GT = FALSE) -> sweep.stats
  bcmvn <- find.pK(sweep.stats) %>% 
    as.data.frame() 
  
  which.max(bcmvn$BCmetric) -> idx
  
  #Table with expected number of doublets
  dub10Xtable <- data.frame(
    "num_cells" = c(500, seq(from = 1000, to = 10000, by = 1000)),
    "dub_rate" = c(0.004, 0.008, 0.016, 0.024, 0.032, 0.04, 0.048,
                   0.056, 0.064, 0.072, 0.08)
  )
  
  #Find the entry that corresponds to the number of cells in each object
  diffs <- abs(
    ncol(seurat_list[[i]]) - dub10Xtable$num_cells
  )
  
  dub_rate <- dub10Xtable[which.min(diffs),]$dub_rate
  
  nExp <- round(ncol(seurat_list[[i]]) * dub_rate)
  
  #Default parameters defined by publication
  seurat_list[[i]] <- doubletFinder(seurat_list[[i]], pN = 0.25,
                                    pK = bcmvn$pK[idx] %>% as.character() %>% as.numeric(), 
                                    PCs = 1:10,
                                    nExp = nExp)
  
  DF.name <- colnames(seurat_list[[i]]@meta.data)[grepl("DF.classification", 
                                                        colnames(seurat_list[[i]]@meta.data))]
  
  seurat_list[[i]] <- seurat_list[[i]][, seurat_list[[i]]@meta.data[, DF.name] == "Singlet"]
  gc()
}

save(seurat_list, file = "all_CD8_AP_EA_no_doublets.Rdata")

#Integration with Harmony
##Merge the objects
seurat <- merge(x = seurat_list[[1]],
                y = seurat_list[-1])

seurat <- NormalizeData(seurat)
seurat <- FindVariableFeatures(seurat)

TCR_pattern <- "^TRA(J|V)|^TRB(J|V|D)"
TCR_genes <- setdiff(grep(TCR_pattern,rownames(seurat), value = T),
                     c(mait=c("TRAV1-2","TRAJ33", "TRAJ20", "TRAJ12"),
                       iNKT=c("TRAV10","TRAJ18", "TRBV25-1")))
vf_no_TCR <- setdiff(VariableFeatures(seurat), TCR_genes) #Exclude TCR genes except MAIT and iNKT
VariableFeatures(seurat) <- vf_no_TCR

seurat <- ScaleData(seurat)
seurat <- RunPCA(seurat, npcs = 50, features = VariableFeatures(seurat))
seurat <- RunUMAP(seurat, reduction = "pca", dims = 1:20)

DimPlot(seurat,reduction = "umap", group.by = "orig.ident")

##Integration
set.seed(2024)
seurat_harmony <- RunHarmony(seurat, 
                             group.by.vars = c("orig.ident"), 
                             max_iter = 30, 
                             early_stop = F, 
                             plot_convergence = T)

harmony_embeddings <- Embeddings(seurat_harmony, 'harmony')
harmony_embeddings[1:5, 1:5]

#Check PCA plot after integration
plot1 <- DimPlot(object = seurat_harmony, reduction = "harmony", 
                 pt.size = .1, group.by = "orig.ident")
plot2 <- VlnPlot(object = seurat_harmony, features = "harmony_1", 
                 group.by = "orig.ident", pt.size = .1)
plot1 + plot2

#UMAP and clustering
seurat_harmony <- RunUMAP(seurat_harmony, reduction = "harmony", dims = 1:20)
seurat_harmony <- FindNeighbors(seurat_harmony, reduction = "harmony", dims = 1:20) %>% 
  FindClusters(resolution = c(seq(0.2,1, by  = 0.1)))

library(clustree)
clustree(seurat_harmony)

seurat_harmony <- FindClusters(seurat_harmony, resolution = 0.5) #Make this resolution default

#Visualize clustering
library(RColorBrewer)
n_clusters <- length(levels(Idents(seurat_harmony)))
cluster_colors <- brewer.pal(n_clusters, "Set3")

DimPlot(seurat_harmony, reduction = "umap", label = T, cols = cluster_colors,
        pt.size = 0.3, label.size = 5)

table(seurat_harmony@meta.data$seurat_clusters, seurat_harmony@meta.data$orig.ident)

saveRDS(seurat_harmony, "./integrated_CD8_AP_EA_harmony.rds")

#Cell cluster annotation
##Dot plot of canonical markers
markers_CD8 <- c("SELL", "CCR7", "LEF1", "TCF7",
                 "KLRG1", "IL2RA", "TBX21", "IFNG", "TNF", "GZMB", "PRF1", "CCL3", "CCL4",
                 "IL7R", "EOMES", "GZMK",
                 "CX3CR1", "FGFBP2",
                 "TOX", "PDCD1", "HAVCR2", "LAG3", "CTLA4", "TIGIT", "ENTPD1",
                 "SLC4A10","TRAV1-2", "ZBTB16", "KLRB1",
                 "FCGR3A")

DotPlot(seurat_harmony, features = markers_CD8, assay = "RNA", cluster.idents = T, 
        cols = "RdYlBu") + RotatedAxis() + labs(x = "", y = "")

##Heatmap of marker genes per cluster
seurat_harmony <- JoinLayers(seurat_harmony)
all_markers_CD8_AP_EA <- FindAllMarkers(seurat_harmony, only.pos = F)
all_markers_CD8_AP_EA <- all_markers_CD8_AP_EA %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1 & p_val_adj < 0.05) 

saveRDS(all_markers_CD8_AP_EA, "./all_markers_CD8_AP_EA.rds")

table(all_markers_CD8_AP_EA$cluster)
View(all_markers_CD8_AP_EA)
library(writexl)
write_xlsx(all_markers_CD8_AP_EA, "./all_markers_CD8_AP_EA.xlsx")

top10 <- all_markers_CD8_AP_EA %>%  
  slice_head(n = 10) %>%
  ungroup()

DoHeatmap(seurat_harmony,features = top10$gene, size = 3)

#Add cluster names
library(magrittr)
seurat_harmony@meta.data %<>%
  mutate(
    cluster_names = case_when(
      seurat_clusters == 0 ~ "TEM",
      seurat_clusters == 1 ~ "EEC I",
      seurat_clusters == 2 ~ "Memory-like",
      seurat_clusters == 3 ~ "TEX-eff I",
      seurat_clusters == 4 ~ "SLEC",
      seurat_clusters == 5 ~ "TEMRA",
      seurat_clusters == 6 ~ "MAIT",
      seurat_clusters == 7 ~ "EEC II",
      seurat_clusters == 8 ~ "CCR7+",
      seurat_clusters == 9 ~ "TSCM",
      seurat_clusters == 10 ~ "TEX-eff II",
      seurat_clusters == 11 ~ "EEC III"
    )
  )
head(seurat_harmony)
Idents(seurat_harmony) <- "cluster_names"

saveRDS(seurat_harmony, "./integrated_CD8_AP_EA.rds")

#Plot heatmap with new cluster names
library(SingleCellExperiment)
library(scater)

sce <- as.SingleCellExperiment(seurat_harmony)
saveRDS(sce, "./sce_integrated_CD8_AP_EA.rds")

plotGroupedHeatmap(sce, features = markers_CD8, group = "cluster_names",
                   scale = T, center = T, zlim = c(-3, 3), 
                   angle_col = 90) 

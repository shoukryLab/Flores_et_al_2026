#ANALYSIS OF SCRNA-SEQ DATA
#Load libraries
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
library(harmony)
library(DoubletFinder)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")

#Load files
counts <- lapply(list.files(pattern = "AP-CD8-"), function(i){
  Read10X(
    data.dir = paste0("./",i,"/sample_filtered_feature_bc_matrix/")
  )
})
names(counts) <- list.files(pattern = "AP-CD8-")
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

save(seurat_list, file = "all_CD8_AP_no_doublets.Rdata")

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

seurat_harmony <- FindClusters(seurat_harmony, resolution = 0.6) #Make this resolution default

#Visualize clustering
library(RColorBrewer)
n_clusters <- length(levels(Idents(seurat_harmony)))
cluster_colors <- brewer.pal(n_clusters, "Set3")

DimPlot(seurat_harmony, reduction = "umap", label = T, cols = cluster_colors,
        pt.size = 0.3, label.size = 5)

table(seurat_harmony@meta.data$seurat_clusters, seurat_harmony@meta.data$orig.ident)

saveRDS(seurat_harmony, "./integrated_CD8_AP_harmony.rds")

#Cell cluster annotation
##Feature plots of canonical markers
selected_markers_CD8 <- c("KLRG1", "GZMB", "PRF1", "IL2RA", # Effector
                          "CX3CR1", # TEMRA
                          "SELL", # Naive
                          "IL7R", "CCR7", # Memory
                          "TOX", # Exhausted
                          "TRAV1-2") #MAIT

plots <- FeaturePlot(seurat_harmony, features = selected_markers_CD8, 
                     combine = FALSE,
                     cols = c("seashell2", "darkorchid4"))
plots <- lapply(plots, function(p) p + 
                  theme_void() + 
                  theme(plot.title = element_text(face = "bold"),
                        legend.text = element_text(size = 14))
)
plots[-length(plots)] <- lapply(plots[-length(plots)], function(p) p + 
                                  theme(legend.position = "none"))
wrap_plots(plots, ncol = 5)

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
all_markers_CD8_AP <- FindAllMarkers(seurat_harmony, only.pos = F)
all_markers_CD8_AP <- all_markers_CD8_AP %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1 & p_val_adj < 0.05) 

saveRDS(all_markers_CD8_AP, "./all_markers_CD8_AP.rds")

table(all_markers_CD8_AP$cluster)
View(all_markers_CD8_AP)
library(writexl)
write_xlsx(all_markers_CD8_AP, "./all_markers_CD8_AP.xlsx")

top10 <- all_markers_CD8_AP %>%  
  slice_head(n = 10) %>%
  ungroup()

DoHeatmap(seurat_harmony,features = top10$gene, size = 3)

#Add cluster names
library(magrittr)
seurat_harmony@meta.data %<>%
  mutate(
    cluster_names = case_when(
      seurat_clusters == 0 ~ "EEC I",
      seurat_clusters == 1 ~ "TEM",
      seurat_clusters == 2 ~ "Memory-like",
      seurat_clusters == 3 ~ "SLEC",
      seurat_clusters == 4 ~ "TEX-eff",
      seurat_clusters == 5 ~ "TEMRA",
      seurat_clusters == 6 ~ "MAIT",
      seurat_clusters == 7 ~ "EEC II",
      seurat_clusters == 8 ~ "TSCM",
      seurat_clusters == 9 ~ "CCR7+",
      seurat_clusters == 10 ~ "IL2RA+"
    )
  )
head(seurat_harmony)
Idents(seurat_harmony) <- "cluster_names"

saveRDS(seurat_harmony, "./integrated_CD8_AP_harmony.rds")

#Plot heatmap with new cluster names
library(SingleCellExperiment)
library(scater)

sce <- as.SingleCellExperiment(seurat_harmony)
saveRDS(sce, "./sce_integrated_CD8_AP.rds")

plotGroupedHeatmap(sce, features = markers_CD8, group = "cluster_names",
                   scale = T, center = T, zlim = c(-3, 3), 
                   angle_col = 90) 

#Dot plot of canonical markers
markers_CD8 <- c("EOMES", "KLRG1", "FCGR3A", "HAVCR2", "KLRB1", "ZBTB16", "TRAV1-2", "SLC4A10", 
                 "GZMK", "CCL4", "CCL3", "TBX21", "TIGIT", "ENTPD1", "TOX", "PRF1", "GZMB", 
                 "FGFBP2", "CX3CR1", "CTLA4", "LAG3", "PDCD1", "TNF", "IFNG", "IL2RA", 
                 "CCR7", "IL7R", "TCF7", "LEF1", "SELL")

DotPlot(seurat_harmony, features = markers_CD8, assay = "RNA", cluster.idents = F, 
        cols = "RdYlBu") + RotatedAxis() + labs(x = "", y = "") +
  scale_y_discrete(limits = c("SLEC", "TEM", "MAIT", "TSCM", "IL2RA+", "CCR7+", 
                              "EEC II", "EEC I", "Memory-like", "TEX-eff", "TEMRA")) +
  theme(axis.text.x = element_text(face = "bold"),  
        axis.text.y = element_text(face = "bold"))

#Cluster proportion across samples
##Define the correct order based on original cluster numbers
ordered_clusters <- c("EEC I", "TEM", "Memory-like",
                     "SLEC", "TEX-eff", "TEMRA",
                     "MAIT", "EEC II", "TSCM", "CCR7+", "IL2RA+")
Idents(seurat_harmony) <- factor(Idents(seurat_harmony), levels = ordered_clusters)
levels(Idents(seurat_harmony))

saveRDS(seurat_harmony, "./seurat_CD8_AP_final.rds")

##Calculate number of cells per cluster
nrow(seurat_harmony@meta.data) #Total number of cells
library(data.table)
library(magrittr)
meta_data <- seurat_harmony@meta.data %>% as.data.table
head(meta_data)
count_cells <- meta_data[, .N, by = c("orig.ident", "cluster_names")] #Count cells per combination of sample and cluster

cluster_order <- meta_data[, .(cluster_names = unique(cluster_names)), 
                           by = seurat_clusters][order(as.numeric(seurat_clusters))]$cluster_names
meta_data[, cluster_names := factor(cluster_names, levels = cluster_order)]

cells_per_cluster <- meta_data[, .N, by = c("cluster_names", "orig.ident")] %>% 
  dcast(cluster_names ~ orig.ident, value.var = "N")
cells_per_cluster <- as.data.frame(cells_per_cluster)
cells_per_cluster

library(writexl)
write_xlsx(cells_per_cluster, "./cells_per_cluster_CD8_AP.xlsx")

##Calculate the proportion of each cluster in each sample
numeric_columns <- cells_per_cluster[, -1]  #Exclude the first column "cluster_names"
cluster_proportions <- sweep(numeric_columns, 2, colSums(numeric_columns, na.rm = TRUE), "/")
cluster_proportions <- cbind(cluster_names = cells_per_cluster$cluster_names, cluster_proportions)
cluster_proportions
write_xlsx(cluster_proportions, "./cluster_proportions_CD8_AP.xlsx")

##Make a stacked bar plot
library(reshape2)
cluster_proportions <- melt(cluster_proportions) #Convert the data into long format

n_clusters <- length(levels(Idents(seurat_harmony)))
cluster_colors <- brewer.pal(n_clusters, "Set3")

library(ggplot2)
ggplot(cluster_proportions, aes(x = variable, y = value, fill = cluster_names)) +
  geom_bar(stat = "identity", color = "black", size = 0.75, width = 0.75, alpha = 0.85) +
  labs(x = "", y = "Proportion", fill = "Clusters") +
  scale_fill_manual(values = setNames(cluster_colors, levels(seurat_harmony))) +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
                          axis.title.y = element_text(size = 14, face = "bold"),
                          axis.text.y = element_text(size = 12, face = "bold"),
                          legend.title = element_text(size = 12, face = "bold"),
                          legend.text = element_text(size = 12, face = "bold"),
                          legend.key.size = unit(0.5, "cm"))

#Cluster proportion per group
seurat_harmony@meta.data$condition <- sapply(1:nrow(seurat_harmony@meta.data), function(i){
  if(seurat_harmony@meta.data$orig.ident[i] %>% grepl("SR",.)){
    "SR"
  } else {
    "CI"
  }
})

seurat_harmony@meta.data$timepoint <- sapply(1:nrow(seurat_harmony@meta.data), function(i){
  if(seurat_harmony@meta.data$orig.ident[i] %>% grepl("EA",.)){
    "EA"
  } else {
    "FU"
  }
})

##Proportion across all SR
SR_samples <- grep("SR", colnames(cells_per_cluster), value = TRUE)
SR_counts <- cells_per_cluster[, c("cluster_names", SR_samples)]
SR_counts$SR_total <- rowSums(SR_counts[,-1], na.rm = TRUE)
SR_counts$SR_proportion <- SR_counts$SR_total / sum(SR_counts$SR_total)

##Proportion across all CI
CI_samples <- grep("CI", colnames(cells_per_cluster), value = TRUE)
CI_counts <- cells_per_cluster[, c("cluster_names", CI_samples)]
CI_counts$CI_total <- rowSums(CI_counts[,-1], na.rm = TRUE)
CI_counts$CI_proportion <- CI_counts$CI_total / sum(CI_counts$CI_total)

##Combine SR and CI proportions and plot
total_proportions <- data.frame(
  cluster_names = cells_per_cluster$cluster_names,
  CI = CI_counts$CI_proportion,
  SR = SR_counts$SR_proportion
)
total_proportions
write_xlsx(total_proportions, "./total_proportions_CD8_AP.xlsx")

library(reshape2)
total_proportions <- melt(total_proportions, id.vars = "cluster_names") #Convert the data into long format

library(ggplot2)
ggplot(total_proportions, aes(x = variable, y = value, fill = cluster_names)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.75, width = 0.75, alpha = 0.85) +
  labs(x = "", y = "Proportion", fill = "Clusters") +
  scale_fill_manual(values = setNames(cluster_colors, levels(seurat_harmony))) +
  theme_classic() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 16, face = "bold"),
                          axis.title.y = element_text(size = 18, face = "bold"),
                          axis.text.y = element_text(size = 16, face = "bold"),
                          legend.title = element_text(size = 16, face = "bold"),
                          legend.text = element_text(size = 15, face = "bold"),
                          legend.key.size = unit(0.5, "cm"))

##Proportion per condition and timepoint
SR_EA_samples <- grep(c("SR.*EA"), colnames(cells_per_cluster), value = TRUE)
SR_EA_counts <- cells_per_cluster[, c("cluster_names", SR_EA_samples)]
SR_EA_counts$SR_EA_total <- rowSums(SR_EA_counts[,-1], na.rm = TRUE)
SR_EA_counts$SR_EA_proportion <- SR_EA_counts$SR_EA_total / sum(SR_EA_counts$SR_EA_total)

SR_FU_samples <- grep(c("SR.*FU"), colnames(cells_per_cluster), value = TRUE)
SR_FU_counts <- cells_per_cluster[, c("cluster_names", SR_FU_samples)]
SR_FU_counts$SR_FU_total <- rowSums(SR_FU_counts[,-1], na.rm = TRUE)
SR_FU_counts$SR_FU_proportion <- SR_FU_counts$SR_FU_total / sum(SR_FU_counts$SR_FU_total)

CI_EA_samples <- grep(c("CI.*EA"), colnames(cells_per_cluster), value = TRUE)
CI_EA_counts <- cells_per_cluster[, c("cluster_names", CI_EA_samples)]
CI_EA_counts$CI_EA_total <- rowSums(CI_EA_counts[,-1], na.rm = TRUE)
CI_EA_counts$CI_EA_proportion <- CI_EA_counts$CI_EA_total / sum(CI_EA_counts$CI_EA_total)

CI_FU_samples <- grep(c("CI.*FU"), colnames(cells_per_cluster), value = TRUE)
CI_FU_counts <- cells_per_cluster[, c("cluster_names", CI_FU_samples)]
CI_FU_counts$CI_FU_total <- rowSums(CI_FU_counts[,-1], na.rm = TRUE)
CI_FU_counts$CI_FU_proportion <- CI_FU_counts$CI_FU_total / sum(CI_FU_counts$CI_FU_total)

total_proportions <- data.frame(
  cluster_names = cells_per_cluster$cluster_names,
  CI_EA = CI_EA_counts$CI_EA_proportion,
  CI_FU = CI_FU_counts$CI_FU_proportion,
  SR_EA = SR_EA_counts$SR_EA_proportion,
  SR_FU = SR_FU_counts$SR_FU_proportion
)
total_proportions
write_xlsx(total_proportions, "./proportions_cond_time_CD8_AP.xlsx")

library(reshape2)
total_proportions <- melt(total_proportions, id.vars = "cluster_names") #Convert the data into long format

library(ggplot2)
ggplot(total_proportions, aes(x = variable, y = value, fill = cluster_names)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.75, width = 0.75, alpha = 0.85) +
  labs(x = "", y = "Proportion", fill = "Clusters") +
  scale_fill_manual(values = setNames(cluster_colors, levels(seurat_harmony))) +
  scale_x_discrete(labels = c("SR_EA" = "SR-EA", "SR_FU" = "SR-FU", "CI_EA" = "CI-EA", "CI_FU" = "CI-FU")) +
  theme_classic() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 16, face = "bold"),
                          axis.title.y = element_text(size = 18, face = "bold"),
                          axis.text.y = element_text(size = 16, face = "bold"),
                          legend.title = element_text(size = 16, face = "bold"),
                          legend.text = element_text(size = 15, face = "bold"),
                          legend.key.size = unit(0.5, "cm"))


#DIFFERENTIAL ABUNDANCE ANALYSIS
#Load libraries
library(Seurat)
library(SingleCellExperiment)
library(edgeR)
library(ggplot2)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Subset EA samples
seurat_EA <- subset(seurat_harmony, subset = timepoint == "EA")

#Convert Seurat to SingleCellExperiment
sce <- as.SingleCellExperiment(seurat_EA)
colnames(colData(sce))[colnames(colData(sce)) == "ident"] <- "cluster"

#Set abundances
abundances <- table(sce$cluster, sce$sample_id) 
abundances <- unclass(abundances) 
head(abundances)

#Performing DA analysis
extra.info <- colData(sce)[match(colnames(abundances), sce$sample_id),]
y.ab <- DGEList(abundances, samples=extra.info)
y.ab

keep <- filterByExpr(y.ab, group = y.ab$samples$condition)
y.ab <- y.ab[keep, , keep.lib.sizes = FALSE]
summary(keep)

y.ab$samples$condition <- factor(y.ab$samples$condition)
design <- model.matrix(~ condition, data = y.ab$samples)
design

y.ab <- estimateDisp(y.ab, design, trend="none")
summary(y.ab$common.dispersion)
plotBCV(y.ab, cex=1)

fit.ab <- glmQLFit(y.ab, design, robust=TRUE, abundance.trend=FALSE)
summary(fit.ab$var.prior)
summary(fit.ab$df.prior)
plotQLDisp(fit.ab, cex=1)

res <- glmQLFTest(fit.ab, coef=ncol(design))
summary(decideTests(res))
topTags(res)

res_df <- as.data.frame(topTags(res))
res_df <- cbind(Cluster = rownames(res_df), res_df)
rownames(res_df) <- NULL
library(writexl)
write_xlsx(res_df, "./DA_analysis_EA_SRvsCI_CD8_AP.xlsx")

#Visualization
##Barplot
res_df$SigStatus <- ifelse(res_df$FDR < 0.05,
                           ifelse(res_df$logFC > 0, "Up in SR", "Up in CI"),
                           "Not Significant")

res_df$SigStatus <- factor(res_df$SigStatus, levels = c("Up in SR", "Not Significant", "Up in CI"))

ggplot(res_df, aes(x = reorder(Cluster, logFC), y = logFC, fill = SigStatus)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up in CI" = "indianred1",
                               "Not Significant" = "gray70",
                               "Up in SR" = "dodgerblue1")) +
  theme_minimal() +
  labs(title = "Differential Abundance at Early Acute", 
       x = "", 
       y = "Log2 Fold Change (SR vs CI)", 
       fill = "") +
  theme(axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 13, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 15, face = "bold"))


#GENE SIGNATURE SCORING
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
BiocManager::install("UCell")

#Load libraries
library(Seurat)
library(UCell)
library(ggplot2)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Define signatures
markers <- list()
markers$Polyfunctionality <- c("TNF", "IFNG", "IL2", "GZMK", "GZMA", "GZMB", "GZMH", "GZMM", "GNLY")
markers$Exhaustion <- c("TOX", "PDCD1", "HAVCR2", "LAG3", "CTLA4", "TIGIT")

#Run UCell
seurat_harmony <- AddModuleScore_UCell(seurat_harmony, features = markers)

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
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          axis.text.x = element_text(size = 15, face = "bold"),
          axis.title.y = element_text(size = 15, face = "bold"),
          axis.text.y = element_text(size = 14, face = "bold"),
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
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          axis.text.x = element_text(size = 15, face = "bold"),
          axis.title.y = element_text(size = 15, face = "bold"),
          axis.text.y = element_text(size = 14, face = "bold"),
          legend.position = "none")
  
  print(p_median)
}

saveRDS(seurat_harmony, "./seurat_CD8_AP_final.rds")


#ANNOTATION OF AIM POSITIVE AND AIM NEGATIVE SAMPLES
#Load libraries
library(Seurat)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")

#Load file
seurat_harmony <- readRDS("./integrated_AP_AN_harmony.rds")

#Visualize clustering
DimPlot(seurat_harmony, reduction = "umap", label = T, pt.size = 0.3, label.size = 5)

table(seurat_harmony@meta.data$seurat_clusters, seurat_harmony@meta.data$orig.ident)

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
all_markers_CD8_AP_AN <- FindAllMarkers(seurat_harmony, only.pos = F)
all_markers_CD8_AP_AN <- all_markers_CD8_AP_AN %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1 & p_val_adj < 0.05) 

saveRDS(all_markers_CD8_AP_AN, "./all_markers_CD8_AP_AN.rds")

table(all_markers_CD8_AP_AN$cluster)
View(all_markers_CD8_AP_AN)
library(writexl)
write_xlsx(all_markers_CD8_AP_AN, "./all_markers_CD8_AP_AN.xlsx")

top10 <- all_markers_CD8_AP_AN %>%  
  slice_head(n = 10) %>%
  ungroup()

DoHeatmap(seurat_harmony,features = top10$gene, size = 3)

#Add cluster names
library(magrittr)
seurat_harmony@meta.data %<>%
  mutate(
    cluster_names = case_when(
      seurat_clusters == 0 ~ "EEC",
      seurat_clusters == 1 ~ "TSCM I",
      seurat_clusters == 2 ~ "TEM I",
      seurat_clusters == 3 ~ "TEMRA",
      seurat_clusters == 4 ~ "TCM I",
      seurat_clusters == 5 ~ "TSCM II",
      seurat_clusters == 6 ~ "SLEC",
      seurat_clusters == 7 ~ "TEX-eff",
      seurat_clusters == 8 ~ "TEM II",
      seurat_clusters == 9 ~ "TCM II",
      seurat_clusters == 10 ~ "MAIT",
      seurat_clusters == 11 ~ "TCM III",
      seurat_clusters == 12 ~ "TEM III",
      seurat_clusters == 13 ~ "TSCM III"
    )
  )
head(seurat_harmony)
Idents(seurat_harmony) <- "cluster_names"

saveRDS(seurat_harmony, "./integrated_CD8_AP_AN.rds")

#Plot heatmap with new cluster names
library(SingleCellExperiment)
library(scater)

sce <- as.SingleCellExperiment(seurat_harmony)
saveRDS(sce, "./sce_integrated_CD8_AP_AN.rds")

plotGroupedHeatmap(sce, features = markers_CD8, group = "cluster_names",
                   scale = T, center = T, zlim = c(-3, 3), 
                   angle_col = 90) 

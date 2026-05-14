##ANALYSIS OF SCRNA-SEQ DATA FROM SR AND REINFECTED POST-DAA
#Load libraries
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
library(harmony)
library(DoubletFinder)

setwd("~/Documents/Postdoc CRCHUM/ScRNAseq analysis/CD8_DAA_SR-SR")

#Load files
counts <- lapply(list.files(pattern = "AP-CD8-"), function(i){
  Read10X(
    data.dir = paste0("./",i,"/sample_filtered_feature_bc_matrix/")
  )
})

names(counts) <- list.files(pattern = "AP-CD8-")
id <- c("1961" = "SR1", "5162" = "SR2", "3685" = "SR3", "4720" = "SR4",
        "1880" = "DAA-CI1", "4859" = "DAA-CI2", "5185" = "DAA-CI3")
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

save(seurat_list, file = "CD8_DAA_SR-SR_AP_no_doublets.Rdata")

####Integration with Harmony
load("CD8_DAA_SR-SR_AP_no_doublets.Rdata") ### if starting from this point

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
set.seed(2025)
seurat_harmony <- RunHarmony(seurat, 
                             group.by.vars = c("orig.ident"), 
                             max_iter = 30, 
                             early_stop = F, 
                             plot_convergence = T)

harmony_embeddings <- Embeddings(seurat_harmony, 'harmony')
harmony_embeddings[1:5, 1:5]

#checkpoint
saveRDS(seurat_harmony, file = "seurat_harmony_CD8_DAA_SR-SR_integrated.rds")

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
#resolution = 0.3 seems to be optimal, giving 9 clusters
seurat_harmony <- FindClusters(seurat_harmony, resolution = 0.3) #Make this resolution default
#Save R object
saveRDS(seurat_harmony, "./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")

##FIGURE 6A - UMAP BY CLUSTER
#load object
seurat_harmony<-readRDS("./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")
#Assign colors to clusters
library(RColorBrewer)
custom_colors <- c(
  "0" = "#77aadd",
  "1" = "#ee8866",  
  "2" = "#eedd88",  
  "3" = "#ffaabb",  
  "4" = "#99ddff",
  "5" = "#44bb99",
  "6" = "#bbcc33",
  "7" = "#aaaa00",
  "8" = "#555555"  
)

#Plot UMAP colored by cluster
DimPlot(seurat_harmony, reduction = "umap", label = T, pt.size = 0.6, label.size = 4) +
  scale_color_manual(values = custom_colors) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

saveRDS(seurat_harmony, "./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")


##FIGURE 6B - DIFFERENTIAL ABUNDANCE ANALYSIS
#Load libraries
library(Seurat)
library(SingleCellExperiment)
library(edgeR)
library(ggplot2)

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("edgeR")


#load R object
seurat_harmony <- readRDS("./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")

#Convert Seurat to SingleCellExperiment
seurat_harmony <- JoinLayers(seurat_harmony)
sce <- as.SingleCellExperiment(seurat_harmony)
colnames(colData(sce))[colnames(colData(sce)) == "ident"] <- "cluster"

length(sce$cluster)
length(sce$orig.ident)

#change cluster numbers by names
colnames(colData(sce))[colnames(colData(sce)) == "ident"] <- "cluster"

# Replace cluster IDs with names
cluster_names <- c(
  "0" = "Memory-like",
  "1" = "EEC I",
  "2" = "EEC II",
  "3" = "TEX-eff",
  "4" = "TEMRA",
  "5" = "MAIT",
  "6" = "TSCM",
  "7" = "SLEC",
  "8" = "CCR7+"
)

sce$cluster <- cluster_names[as.character(sce$cluster)]
sce$condition <- ifelse(grepl("^DAA", sce$orig.ident), "DAA", "SR")

#Set abundances
abundances <- table(sce$cluster, sce$orig.ident) 
abundances <- unclass(abundances) 
abundances

#Performing the DA analysis
extra.info <- colData(sce)[match(colnames(abundances), sce$orig.ident),]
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


#Visualization 
#Barplots
res_df$SigStatus <- ifelse(res_df$FDR < 0.05,
                           ifelse(res_df$logFC > 0, "Up in SR", "Up in DAA"),
                           "Not Significant")

res_df$SigStatus <- factor(res_df$SigStatus, levels = c("Up in SR", "Not Significant", "Up in DAA"))
head(rownames(res_df))

colnames(res_df)#to know the name of the column containing the cluster name

library(writexl)
write_xlsx(res_df, "./DA_analysis_SR-SRvsDAA_CD8_AP.xlsx")

ggplot(res_df, aes(x = reorder(Cluster, logFC), y = logFC, fill = SigStatus)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Up in SR" = "dodgerblue1",
                               "Not Significant" = "gray70",
                               "Up in DAA" = "#ff7300")) +
  theme_minimal() +
  labs(title = "Differential Abundance", 
       x = "", 
       y = "Log2 Fold Change (SR vs DAA)", 
       fill = "") +
  theme(axis.text.x = element_text(size = 12),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 13, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 15, face = "bold"))

###FIGURE 6C,6D and 6F - GENE SIGNATURE SCORING
#Install UCell
if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")
BiocManager::install("UCell")

#Load libraries
library(Seurat)
library(UCell)
library(ggplot2)
library(msigdbr)
library(dplyr)

#Define signatures
markers <- list()

markers$Exhaustion <- c("TOX", "PDCD1", "HAVCR2", "LAG3", "CTLA4", "TIGIT")

markers$Polyfunctionality <- c("TNF", "IFNG", "IL2", "GZMA", "GZMB", "GZMH","GZMK", "GZMM", "GNLY")

oxphos_genes <- msigdbr(species = "Homo sapiens", collection = "H", subcategory = NULL) %>%
  dplyr::filter(gs_name == "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
markers$OXPHOS <- unique(oxphos_genes$gene_symbol)

#Load object
seurat_harmony<-readRDS("./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")
seurat_harmony$condition <- ifelse(grepl("^DAA", seurat_harmony$orig.ident), "DAA", "SR")

#Run UCell
seurat_harmony <- AddModuleScore_UCell(seurat_harmony, features = markers)
head(seurat_harmony)

#Visualization
signatures <- paste0(names(markers), "_UCell")

for (f in signatures) {
  p <- VlnPlot(seurat_harmony, features = f, group.by = "orig.ident", split.by = "condition",
               pt.size = 0, cols = c("DAA" = "#ff7300", "SR" = "dodgerblue1")) +
    ggtitle(paste(sub("_UCell", "", f), "Signature")) +
    labs(x = "", y = "Score") +
    theme(axis.text.x  = element_text(angle = 0, hjust = 0.5, size = 16, face = "bold"),
          axis.title.y = element_text(size = 18, face = "bold"),
          axis.text.y  = element_text(size = 14, face = "bold"),
          legend.text  = element_text(size = 14, face = "bold"),
          legend.key.size = unit(0.6, "cm"))
  
  print(p)
}

for (f in signatures) {
  p <- VlnPlot(seurat_harmony, features = f, group.by = "condition",
               pt.size = 0, cols = c("DAA" = "#ff7300", "SR" = "dodgerblue3")) +
    ggtitle(paste(sub("_UCell", "", f), "Signature")) +
    labs(x = "", y = "Score") +
    theme(axis.text.x  = element_text(angle = 0, hjust = 0.5, size = 16, face = "bold"),
          axis.title.y = element_text(size = 18, face = "bold"),
          axis.text.y  = element_text(size = 14, face = "bold"),
          legend.text  = element_text(size = 14, face = "bold"),
          legend.key.size = unit(0.6, "cm"))
  
  print(p)
}

#Pseudobulk for statistical analysis
install.packages("ggpubr")
library(dplyr)
library(ggplot2)
library(ggpubr)


meta <- seurat_harmony@meta.data
signatures <- paste0(names(markers), "_UCell")
signatures

for (sig in signatures) {
  
  #Mean-based pseudobulk
  pseudobulk_mean <- meta %>%
    group_by(orig.ident, condition) %>%
    summarise(mean_score = mean(.data[[sig]], na.rm = TRUE), .groups = "drop")
  
  #Median-based pseudobulk
  pseudobulk_median <- meta %>%
    group_by(orig.ident, condition) %>%
    summarise(median_score = median(.data[[sig]], na.rm = TRUE), .groups = "drop")
  
  #Statistical tests
  p_mean <- wilcox.test(mean_score ~ condition, data = pseudobulk_mean)$p.value
  p_median <- wilcox.test(median_score ~ condition, data = pseudobulk_median)$p.value
  
  #Mean plot
  p_mean <- ggplot(pseudobulk_mean, aes(x = condition, y = mean_score, color = condition)) +
    geom_jitter(width = 0.1, size = 3) +
    geom_boxplot(alpha = 0.3, outlier.shape = NA) +
    stat_pvalue_manual(
      data.frame(group1 = "DAA",
                 group2 = "SR",
                 y.position = max(pseudobulk_mean$mean_score) * 1.05,
                 label = ifelse(p_mean > 0.07, "ns", sprintf("p = %.3f", p_mean))),
      label = "label", tip.length = 0.1) +
    scale_color_manual(values = c("DAA" = "#ff7300",
                                  "SR" = "dodgerblue1")) +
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
      data.frame(group1 = "DAA",
                 group2 = "SR",
                 y.position = max(pseudobulk_median$median_score) * 1.05,
                 label = ifelse(p_median > 0.07, "ns", sprintf("p = %.3f", p_median))),
      label = "label", tip.length = 0.1) +
    scale_color_manual(values = c("DAA" = "#ff7300",
                                  "SR" = "dodgerblue1")) +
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


##FIGURE 6G - FEATURE PLOT IL32
FeaturePlot(seurat_harmony, features = "IL32",
            cols = c("gray96", "darkorchid4")) +
  ggtitle("IL32")+
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

##FIGURE 6H - IL32 EXPRESSION
library(dplyr)
library(ggplot2)
library(ggpubr)

##Add IL32 expression from assay to metadata
meta <- seurat_harmony@meta.data
meta$IL32 <- FetchData(seurat_harmony, vars = "IL32")$IL32


##Pseudobulk mean expression per sample
pseudobulk_mean <- meta %>% 
  group_by(orig.ident, condition) %>%
  summarise(mean_expr = mean(IL32, na.rm = TRUE), .groups = "drop")

##Statistical test
p_val <- wilcox.test(mean_expr ~ condition, data = pseudobulk_mean)$p.value

##Plot
ggplot(pseudobulk_mean, aes(x = condition, y = mean_expr, color = condition)) + 
  geom_jitter(width = 0.1, size = 3) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA) +
  stat_pvalue_manual(
    data.frame(group1 = "SR", 
               group2 = "DAA", 
               y.position = max(pseudobulk_mean$mean_expr) * 1.05, 
               label = ifelse(p_val > 0.06, "ns", sprintf("p = %.3f", p_val))), 
    label = "label", tip.length = 0.1) + 
  scale_color_manual(values = c("SR" = "dodgerblue1",
                                "DAA" = "#ff7300")) +
  labs(title = "Mean IL32 expression", 
       x = "", 
       y = "IL32 expression") + 
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.text.x = element_text(size = 15, face = "bold"),
        axis.title.y = element_text(size = 15, face = "bold"),
        axis.text.y = element_text(size = 14, face = "bold"),
        legend.position = "none")


##FIGURE 6I - MAIT DOTPLOT
#markers for MAIT dotplot
markers_MAIT <- c("ZBTB16", "BCL2", "CCL4", "CCL4L2", "CXCR3", "FGL2", "GIMAP5", "HLA-E", "IL2RB", 
                  "INPP4B", "KLRB1", "KLRC1", "KLRC2", "KLRC3", "KLRC4", "KLRD1", "NKG7", 
                  "SLAMF7", "XCL1", "XCL2", 
                  "AQP3", "AVPI1", "BLK", "CCR2", "CCR6", "CD7", "EMB", "ICOS", "IL17RE", 
                  "IL1R1", "IL23R", "IL7R", "ITGAE", "MAF", "PXDC1", "RORC", "S100A4", 
                  "SERPINB1", "TNFRSF25","SLC7A5",
                  "GZMB", "GZMH", "GNLY", "IFNG", "TNF")

seurat_MAIT <- subset(seurat_harmony, subset= seurat_clusters == "5")
head(seurat_MAIT)
n_features <- length(markers_MAIT)
p <- DotPlot(seurat_MAIT, features = markers_MAIT, cluster.idents = T, group.by = "condition",
             cols = c("seashell2", "#68228B")) + RotatedAxis() + labs(x = "", y = "")+
  guides(colour = guide_colourbar(title = "Average\nExpression"),
         size = guide_legend(title = "Percent\nExpressed")) +
  theme(legend.title = element_text(face = "bold", size = 14), 
        axis.text.x = element_text(face = "bold", size = 14),
        axis.text.y = element_text(face = "bold", size = 14)
  )

p
ggsave("Dotplot_MAIT.png", plot = p, width = 0.4 * n_features, height = 4, dpi = 600)


##FIGURE S6

##FIGURE S6A - HEATMAP CANONICAL CD8 MARKERS
library(scater)
library(SingleCellExperiment)

seurat_harmony <- JoinLayers(seurat_harmony)
sce <- as.SingleCellExperiment(seurat_harmony)
saveRDS(sce, "./sce_CD8_DAA_SR-SR_AP_clustering_r_0-3.rds")

markers_CD8 <- c("SELL", "CCR7", "LEF1", "TCF7",
                 "KLRG1", "IL2RA", "TBX21", "IFNG", "TNF", "GZMB", "PRF1", "CCL3", "CCL4",
                 "IL7R", "EOMES", "GZMK",
                 "CX3CR1", "FGFBP2",
                 "TOX", "PDCD1", "HAVCR2", "LAG3", "CTLA4", "TIGIT", "ENTPD1",
                 "SLC4A10","TRAV1-2", "ZBTB16", "KLRB1",
                 "FCGR3A")

#Plot and store heatmap
n_features <- length(markers_CD8)
p <- plotGroupedHeatmap(
  sce,
  features = markers_CD8,
  group = "cluster_names",
  scale = TRUE,
  center = TRUE,
  zlim = c(-3, 3)
)

ggsave("CD8_heatmap_r_0-3_cluster_names.png", plot = p, width = 8, height = 0.3 * n_features, dpi = 600)

##FIGURE S6B - UMAP BY CONDITION
#Downsampling to color UMAP by condition
#Set minimum number of cells across all samples
min_cells <- min(table(seurat_harmony$orig.ident))
head(seurat_harmony)

#Sample the same number of cells per sample
set.seed(123)  # for reproducibility
cells_to_keep <- unlist(lapply(unique(seurat_harmony$orig.ident), function(sample) {
  sample(Cells(seurat_harmony)[seurat_harmony$orig.ident == sample], min_cells)
}))

seurat_harmony_downsampled <- subset(seurat_harmony, cells = cells_to_keep)

#add condition column
head(seurat_harmony@meta.data)
seurat_harmony$condition <- ifelse(grepl("^DAA", seurat_harmony$orig.ident), "DAA", "SR")
seurat_harmony_downsampled$condition <- ifelse(grepl("^DAA", seurat_harmony$orig.ident), "DAA", "SR")

#Plot UMAP colored by condition
DimPlot(seurat_harmony_downsampled, group.by = "condition", label = FALSE)+
  theme(
    axis.title = element_blank(),     # remove axis titles
    axis.text = element_blank(),      # remove axis tick labels
    axis.line = element_blank(),        # remove axis lines (the actual x and y lines)
    axis.ticks = element_blank(),     # remove axis ticks
    panel.grid = element_blank()      # remove gridlines
  ) + 
  ggtitle("SR vs DAA")+
  scale_color_manual(values = c("DAA" = "#ff7300", "SR" = "dodgerblue1"))

##FIGURE S6C - CLUSTER PROPORTION BY SAMPLE
#Add cluster names
library(magrittr)
seurat_harmony@meta.data %<>%
  mutate(
    cluster_names = case_when(
      seurat_clusters == 0 ~ "Memory-like",
      seurat_clusters == 1 ~ "EEC I",
      seurat_clusters == 2 ~ "EEC II",
      seurat_clusters == 3 ~ "TEX-eff",
      seurat_clusters == 4 ~ "TEMRA",
      seurat_clusters == 5 ~ "MAIT",
      seurat_clusters == 6 ~ "TSCM",
      seurat_clusters == 7 ~ "SLEC",
      seurat_clusters == 8 ~ "CCR7+"
    )
  )
head(seurat_harmony)
Idents(seurat_harmony) <- "cluster_names"

#order clusters
ordered_clusters <- c("Memory-like", "EEC I", "EEC II",
                      "TEX-eff", "TEMRA",
                      "MAIT", "TSCM", "SLEC", "CCR7+")
Idents(seurat_harmony) <- factor(Idents(seurat_harmony), levels = ordered_clusters)
levels(Idents(seurat_harmony))

##Calculate number of cells per cluster
nrow(seurat_harmony@meta.data) #Total number of cells = 27125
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
cells_per_cluster


write_xlsx(cells_per_cluster, "./cells_per_cluster_CD8_DAA_SR-SR_AP_0-3.xlsx")

#Calculate the proportion of each cluster in each sample
numeric_columns <- cells_per_cluster[, -1]  #Exclude the first column "seurat_clusters"
cluster_proportions <- sweep(numeric_columns, 2, colSums(numeric_columns, na.rm = TRUE), "/")
cluster_proportions <- cbind(cluster_names = cells_per_cluster$cluster_names, cluster_proportions)
cluster_proportions
write_xlsx(cluster_proportions, "./cluster_proportions_CD8_DAA_SR-SR_AP_0-3.xlsx")

#Make a stacked bar plot
library(reshape2)
cluster_proportions <- melt(cluster_proportions) #Convert the data into long format

#plot with custom colours as UMAP
cluster_colors <- setNames(
  c(
    "#77aadd",  # Memory-like
    "#ee8866",  # EEC I
    "#eedd88",  # EEC II
    "#ffaabb",  # TEX-eff
    "#99ddff",  # TEMRA
    "#44bb99",  # MAIT
    "#bbcc33",  # TSCM
    "#aaaa00",  # SLEC
    "#555555"   # CCR7+
  ),
  ordered_clusters
)

library(ggplot2)
ggplot(cluster_proportions, aes(x = variable, y = value, fill = cluster_names)) +
  geom_bar(stat = "identity", color = "black", size = 0.3, width = 0.75, alpha = 0.85) +
  scale_fill_manual(values = cluster_colors) +
  labs(x = "", y = "Proportion", fill = "Clusters") +
  theme_classic() + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10, face = "bold"),
    legend.key.size = unit(0.4, "cm")
  )



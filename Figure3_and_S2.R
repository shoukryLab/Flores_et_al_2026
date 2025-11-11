#PSEUDOBULK AND DIFFERENTIAL EXPRESSION ANALYSIS
#Load libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(edgeR)
library(Matrix)
library(purrr)
library(magrittr)
library(reshape2)
library(S4Vectors)
library(tibble)
library(apeglm)
library(png)
library(DESeq2)
library(tidyverse)
library(RColorBrewer)
library(ggrepel)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Subset Seurat object
head(seurat_harmony)
subset_seurat <- subset(seurat_harmony, subset = timepoint == "EA")

#Create single cell experiment object
library(SingleCellExperiment)
sce <- as.SingleCellExperiment(subset_seurat)

#Identify groups for aggregation of counts
groups <- colData(sce)[, c("cluster_names", "sample_id")]

#Vector of cluster names
sce$cluster_names <- factor(sce$cluster_names)
cluster_ids <- purrr::set_names(levels(sce$cluster_names))
cluster_ids

#Vector of sample names
sce$sample_id <- factor(sce$sample_id)
sample_ids <- purrr::set_names(levels(sce$sample_id))
sample_ids

#Determine the number of cells per sample
table(sce$sample_id)
n_cells <- as.numeric(table(sce$sample_id))

#Determine how to reoder the samples (rows) of the metadata to match the order of sample names in sample_ids vector
m <- match(sample_ids, sce$sample_id)

#Create the sample level metadata by combining the reordered metadata with the number of cells corresponding to each sample
ei <- data.frame(colData(sce)[m, ], 
                 n_cells, row.names = NULL) %>% 
  dplyr::select(-c("seurat_clusters", "percent.mt", "ident"), 
                -contains("RNA"), -contains("pANN"), -contains("DF"), -contains("UCell"))
ei

#remotes::install_github("cvarrichio/Matrix.utils")
library(Matrix.utils)

#Aggregate across cluster-sample groups
pb <- aggregate.Matrix(t(counts(sce)), 
                       groupings = groups, fun = "sum") 
class(pb)
dim(pb)
pb[1:10, 1:6]

#Not every cluster is present in all samples; create a vector that represents how to split samples
splitf <- sapply(stringr::str_split(rownames(pb), 
                                    pattern = "_",  
                                    n = 2), 
                 `[`, 1)
splitf

#Turn into a list and split the list into components for each cluster and transform, 
#so rows are genes and columns are samples and make rownames as the sample IDs
pb <- split.data.frame(pb, 
                       factor(splitf)) %>%
  lapply(function(u) 
    set_colnames(t(u), 
                 stringr::str_extract(rownames(u), "(?<=_)[^_]+")))

str(pb) #Explore the different components of list

#Print out the table of cells in each cluster-sample group
table(sce$cluster_names, sce$sample_id)

#Get sample names for each of the cell type clusters
get_sample_ids <- function(x){
  pb[[x]] %>%
    colnames()
}

de_samples <- map(1:length(cluster_ids), get_sample_ids) %>%
  unlist()

#Get cluster IDs for each of the samples
samples_list <- map(1:length(cluster_ids), get_sample_ids)
samples_list

get_cluster_ids <- function(x){
  rep(names(pb)[x], 
      each = length(samples_list[[x]]))
}

de_cluster_ids <- map(1:length(cluster_ids), get_cluster_ids) %>%
  unlist()
de_cluster_ids

#Create a data frame with the sample IDs, cluster IDs and condition
gg_df <- data.frame(cluster_id = de_cluster_ids,
                    sample_id = de_samples)

gg_df <- left_join(gg_df, ei[, c("sample_id", "condition")]) 

metadata <- gg_df %>%
  dplyr::select(cluster_id, sample_id, condition) 

metadata
metadata$cluster_id <- factor(metadata$cluster_id)
metadata$sample_id <- factor(metadata$sample_id)
metadata$condition <- factor(metadata$condition)

#Subsetting dataset to clusters of interest
##Generate vector of cluster IDs
clusters <- levels(metadata$cluster_id)
clusters
clusters <- setdiff(clusters, "IL2RA+") #Remove cluster because it does not have cells from CI

##Extract the cells in clusters of interest
for(i in 1:length(clusters)){
  
  #Subset the metadata to only the cells in cluster of interest
  cluster_metadata <- metadata[which(metadata$cluster_id == clusters[[i]]), ]
  head(cluster_metadata)
  
  #Assign the rownames of the metadata to be the sample IDs
  rownames(cluster_metadata) <- cluster_metadata$sample_id
  head(cluster_metadata)
  
  #Subset the counts to only the cells in cluster of interest
  counts <- pb[[clusters[[i]]]]
  
  #Check that all of the row names of the metadata are the same and in the same order as the column names of the counts
  all(rownames(cluster_metadata) == colnames(counts))
  
  #Create DESeq2 object
  dds <- DESeqDataSetFromMatrix(counts, 
                                colData = cluster_metadata, 
                                design = ~ condition)
  
  #Quality Control - sample level
  ##Transform counts for data visualization
  rld <- rlog(dds, blind=TRUE)
  
  ##Plot PCA
  DESeq2::plotPCA(rld, intgroup = "condition") +
    theme_classic()
  
  #Hierarchical clustering
  ##Extract the rlog matrix from the object and compute pairwise correlation values
  rld_mat <- assay(rld)
  rld_cor <- cor(rld_mat)
  
  ##Plot heatmap
  library(pheatmap)
  pheatmap(rld_cor, annotation = cluster_metadata[, c("condition"), drop=F])
  
  #Running DESeq2
  ##Run DESeq2 differential expression analysis
  dds <- DESeq(dds)
  
  saveRDS(dds, paste0("./dds_cluster_", clusters[[i]], ".rds"))
  
  #Plot dispersion estimates
  plotDispEsts(dds)
  
  #Output results of Wald test for contrast for SR vs CI
  levels(cluster_metadata$condition)[2]
  levels(cluster_metadata$condition)[1]
  
  contrast <- c("condition", levels(cluster_metadata$condition)[2], levels(cluster_metadata$condition)[1])
  
  resultsNames(dds)
  res <- results(dds, 
                 contrast = contrast,
                 alpha = 0.05)
  
  res <- lfcShrink(dds, coef = 2, res = res)
  
  #Turn the results object into a tibble for use with tidyverse functions
  res_tbl <- res %>%
    data.frame() %>%
    rownames_to_column(var="gene") %>%
    as_tibble()
  res_tbl
  
  library(writexl)
  write_xlsx(res_tbl, paste0("./DE_CD8_EA_SR_vs_CI", clusters[[i]],"_all_genes.xlsx"))
  
  #Table of results for significant genes
  ##Set thresholds
  padj_cutoff <- 0.05
  
  ##Subset the significant results
  sig_res <- dplyr::filter(res_tbl, padj < padj_cutoff) %>%
    dplyr::arrange(padj)
  
  ##Check significant genes output
  sig_res
  
  write_xlsx(sig_res, paste0("./DE_CD8_EA_SR_vs_CI", clusters[[i]],"_sig_genes.xlsx"))
  
  #Volcano plot
  ##Obtain logical vector where TRUE values denote padj values < 0.05 and fold change > 1.5 in either direction
  res_table_thres <- sig_res %>% 
    mutate(threshold = padj < 0.05 & abs(log2FoldChange) >= 0.58)
  
  ##Plot
  library(tidyverse)
  library(RColorBrewer)
  library(ggrepel)
  
  bulk_de <- res_tbl %>%
    arrange(padj)
  
  head(bulk_de, n = 10)
  
  bulk_de$diffexpressed <- "NO"
  bulk_de$diffexpressed[bulk_de$log2FoldChange > 0.6 & bulk_de$padj < 0.05] <- "UP"
  bulk_de$diffexpressed[bulk_de$log2FoldChange < -0.6 & bulk_de$padj < 0.05] <- "DOWN"
  
  head(bulk_de, n = 10)
  
  bulk_de <- bulk_de %>%
    mutate(de_label = ifelse(rank(padj) <= 50, gene, NA))
  
  volcano <- ggplot(data = bulk_de, aes(x = log2FoldChange, y = -log10(padj), col = diffexpressed, label = de_label)) +
    geom_vline(xintercept = c(-0.6, 0.6), col = "gray", linetype = 'dashed') +
    geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') +
    geom_point(size = 1.5) +
    scale_color_manual(values = c("indianred1", "grey", "dodgerblue3"),
                       labels = c("Downregulated", "Not significant", "Upregulated")) +
    geom_text_repel(max.overlaps = Inf, size = 3.5, show.legend = F) +
    ggtitle(paste0(clusters[[i]])) +
    labs(x = expression(bold(log[2]~"Fold Change")),
         y = expression(bold(-log[10]~"Adjusted p-value"))) +
    theme_classic() +
    theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
          axis.title.x = element_text(size = 14),  
          axis.title.y = element_text(size = 14),  
          axis.text.x  = element_text(size = 12),                 
          axis.text.y  = element_text(size = 12),
          legend.position = "none")
  print(volcano)
}


#IL32 EXPRESSION
#IL32 expression across clusters
FeaturePlot(seurat_harmony, features = "IL32", cols = c("honeydew", "darkorchid4"))

#IL32 expression per group
VlnPlot(seurat_harmony, features = "IL32", group.by = "timepoint", split.by = "condition", 
        pt.size = 0, cols = c("CI" = "indianred1", "SR" = "dodgerblue3")) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(angle = 0, size = 14, face = "bold", hjust = 0.5),
        axis.text.y  = element_text(size = 14),
        legend.text = element_text(size = 14, face = "bold"))

#Statistical analysis
library(dplyr)
library(ggplot2)
library(ggpubr)

meta <- seurat_harmony@meta.data
  
##Add IL32 expression from assay to metadata
meta$IL32 <- FetchData(seurat_harmony, vars = "IL32")$IL32
  
##Pseudobulk mean expression per sample
pseudobulk_mean <- meta %>% 
  group_by(sample_id, condition) %>%
  summarise(mean_expr = mean(IL32, na.rm = TRUE), .groups = "drop")
  
##Statistical test
p_val <- wilcox.test(mean_expr ~ condition, data = pseudobulk_mean)$p.value
  
##Plot
ggplot(pseudobulk_mean, aes(x = condition, y = mean_expr, color = condition)) + 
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
  labs(title = "Mean IL32 expression", 
       x = "", 
       y = "IL32 expression") + 
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        legend.position = "none")


##Figure S8 - Pseudobulk and differential expression with DESeq2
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
library(SingleCellExperiment)
library(Matrix.utils)

setwd("~/Documents/Postdoc CRCHUM/ScRNAseq analysis/CD8_DAA_SR-SR")

seurat_harmony<-readRDS("./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")

##Add sample_id to Seurat object
head(seurat_harmony)
seurat_harmony$sample_id <- seurat_harmony$orig.ident

##Add condition
seurat_harmony@meta.data$condition <- sapply(1:nrow(seurat_harmony@meta.data), function(i){
  if(seurat_harmony@meta.data$orig.ident[i] %>% grepl("SR",.)){
    "SR"
  } else {
    "DAA"
  }
})

#Add cluster names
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

##Create single cell experiment object
seurat_harmony <- JoinLayers(seurat_harmony)
sce <- as.SingleCellExperiment(seurat_harmony)

##Identify groups for aggregation of counts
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

##Generate vector of cluster IDs
clusters <- levels(metadata$cluster_id)
clusters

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
  
  #Output results of Wald test for contrast for SR vs DAA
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
  write_xlsx(res_tbl, paste0("./DE_CD8_SR_vs_DAA", clusters[[i]],"_all_genes.xlsx"))
  
  #Table of results for significant genes
  ##Set thresholds
  padj_cutoff <- 0.05
  
  ##Subset the significant results
  sig_res <- dplyr::filter(res_tbl, padj < padj_cutoff) %>%
    dplyr::arrange(padj)
  
  ##Check significant genes output
  sig_res
  
  write_xlsx(sig_res, paste0("./DE_CD8_SR_vs_DAA", clusters[[i]],"_sig_genes.xlsx"))
  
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
    scale_color_manual(values = c("#ff7300", "grey", "dodgerblue3"),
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

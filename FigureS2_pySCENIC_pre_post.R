#EXPORT EXPRESSION MATRIX FOR PYSCENIC
#Load libraries
library(Seurat)
library(Matrix)
library(dplyr)
library(data.table)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Filter, prepare matrix and export 25k-cell subset for regulon inference
##Settings
out_dir     <- path.expand("~/scenic_data")
n_target    <- 25000
sample_col  <- "sample_id"
cluster_col <- "cluster_names"
min_frac    <- 0.01 #genes detected in >= 1% of cells

##Get raw counts
counts <- GetAssayData(seurat_harmony, assay = "RNA", layer = "counts")

##Genes detected in >= 1% of cells or in the TF list
tfs   <- readLines(file.path(out_dir, "hs_hgnc_tfs.txt"))
n_det <- Matrix::rowSums(counts > 0)

keep   <- (n_det >= min_frac * ncol(counts)) | (rownames(counts) %in% tfs)
counts <- counts[keep, ]

cat("Genes kept:", nrow(counts), "\n") #expected: 11474
writeLines(rownames(counts), file.path(out_dir, "genes_kept.txt"))

##Stratified subsampling by sample x cluster with proportional allocation
meta <- seurat_harmony@meta.data
meta$cell <- rownames(meta)

set.seed(2026)
cells <- meta %>%
    group_by(.data[[sample_col]], .data[[cluster_col]]) %>%
    slice_sample(prop = n_target / nrow(meta)) %>%
    pull(cell)

cat("Cells in subset:", length(cells), "\n")
  
##Export 25k-cell subset
m <- as.matrix(t(counts[, cells]))
fwrite(as.data.frame(m),
       file = file.path(out_dir, "expr_subset25k.csv"),
       row.names = TRUE)
writeLines(cells, file.path(out_dir, "cells_subset25k.txt"))
rm(m); gc()

#Filter, prepare matrix and export all cells for regulon activity scoring (AUCell)
out_dir  <- path.expand("~/scenic_data")
min_frac <- 0.01

counts <- GetAssayData(seurat_harmony, assay = "RNA", layer = "counts")

tfs   <- readLines(file.path(out_dir, "hs_hgnc_tfs.txt"))
n_det <- Matrix::rowSums(counts > 0)

keep  <- (n_det >= min_frac * ncol(counts)) | (rownames(counts) %in% tfs)
counts <- counts[keep, ]

cat("Genes kept:", nrow(counts), "\n") #expected: 11474

m <- as.matrix(t(counts))
fwrite(as.data.frame(m),
       file = file.path(out_dir, "expr_all.csv"),
       row.names = TRUE)
writeLines(colnames(counts), file.path(out_dir, "cells_all.txt"))
rm(m); gc()


#ANALYSIS OF PYSCENIC RESULTS
#Load libraries
library(Seurat)
library(data.table)
library(Matrix)
library(pheatmap)

setwd("~/Documents/scRNA-seq/scRNA-seq_AIM_analysis/GEX/CD8")
seurat_harmony <- readRDS("./seurat_CD8_AP_final.rds")

#Import AUCell scores as a new assay
auc <- as.data.frame(fread(path.expand("~/scenic_data/aucell_all.csv")))
rownames(auc) <- auc$Cell
auc$Cell <- NULL
stopifnot(all(colnames(seurat_harmony) %in% rownames(auc)))
auc <- auc[colnames(seurat_harmony), ] #same cell order as the object

seurat_harmony[["SCENIC"]] <- CreateAssayObject(data = t(as.matrix(auc)))
dim(GetAssayData(seurat_harmony, assay = "SCENIC", layer = "data"))  #246 x n cells

#Regulon activity per cluster
cluster_col <- "cluster_names"

mat    <- GetAssayData(seurat_harmony, assay = "SCENIC", layer = "data")
cl_vec <- as.character(seurat_harmony@meta.data[[cluster_col]])

res <- rbindlist(lapply(sort(unique(cl_vec)), function(cl) {
  in_cl <- cl_vec == cl
  data.table(cluster  = cl,
             regulon  = rownames(mat),
             mean_in  = Matrix::rowMeans(mat[, in_cl]),
             mean_out = Matrix::rowMeans(mat[, !in_cl]))
}))
res[, diff := mean_in - mean_out]
fwrite(res[order(cluster, -diff)], path.expand("~/scenic_data/regulons_by_cluster.csv"))

#Heatmap top 5 regulons per cluster
top5 <- res[order(-diff), head(.SD, 5), by = cluster]
mean_act <- dcast(res, regulon ~ cluster, value.var = "mean_in")
mean_act <- as.matrix(mean_act, rownames = "regulon")
sel <- mean_act[unique(top5$regulon), , drop = FALSE]
pheatmap(t(scale(t(sel))), cluster_cols = FALSE,
         main = "Mean regulon activity per cluster (z-score)")

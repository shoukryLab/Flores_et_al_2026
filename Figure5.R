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
                                seur_obj, 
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
clon10 <- as.character(clones)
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
top10_CI_EA <- top10_CI_EA %>% arrange(desc(Proportion))
View(top10_CI_EA)

clones <- top10_CI_EA$clones
clones <- as.character(clones)
#remove_mait <- "CAVMDSNYQLIW_CSARGTSGRARFFQETQYF"
#remove_mait2 <- "CAVKNSNYQLIW_CASSQEASSGANVLTF"
#clones <- clones[!grepl(remove_mait, clones)]
#clones <- clones[!grepl(remove_mait2, clones)]
clones

alluvialClones(subset_CIEA, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clones) + 
  scale_fill_manual(values = c("grey", colorblind_vector[3]))

##CI_FU
top10_CI_FU <- clonalCompare(combined.TCR, top.clones = 10, 
                             samples = c("CI2-P7NS2-FU",
                                         "CI3-NS5B-FU"),
                             cloneCall = "aa", graph = "alluvial",
                             exportTable = T,
                             relabel.clones = F)

library(dplyr)
top10_CI_FU <- top10_CI_FU %>% arrange(desc(Proportion))
View(top10_CI_FU)

clones <- top10_CI_FU$clones
clones <- as.character(clones)
#remove_mait <- "CAVMDSNYQLIW_CSARGTSGRARFFQETQYF"
#remove_mait2 <- "CAVKNSNYQLIW_CASSQEASSGANVLTF"
#clones <- clones[!grepl(remove_mait, clones)]
#clones <- clones[!grepl(remove_mait2, clones)]
clones

alluvialClones(subset_CIFU, 
               cloneCall = "aa", 
               y.axes = c("sample_id", "ident"), 
               color = clones) + 
  scale_fill_manual(values = c("grey", colorblind_vector[3]))




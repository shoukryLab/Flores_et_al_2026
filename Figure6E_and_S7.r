#FIGURE 6E - scTCR analysis of AIM+ CD8 T cells DAA and SR
#Load libraries
library(scRepertoire)
library(ggplot2)
library(Seurat)
library(ggraph)
library(dplyr)
library(RColorBrewer)
library(tidyr)

setwd("~/Documents/Postdoc CRCHUM/ScRNAseq analysis/CD8_VDJ")

#Load and process contig data
contig_list <- lapply(list.files(pattern = "AP-CD8-"), function(i){
  read.csv(
    paste0("./",i,"/filtered_contig_annotations.csv")
  )
})
names(contig_list) <- list.files(pattern = "AP-CD8-")
id <- c("1961" = "SR1", "5162" = "SR2", "3685" = "SR3", "4720" = "SR4",
        "1880" = "DAA-CI1", "4859" = "DAA-CI2", "5185" = "DAA-CI3")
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

tail(combined.TCR[[7]])

#Add variable
samples <- names(contig_list)
combined.TCR <- addVariable(combined.TCR,
                            variable.name = "condition",
                            variables = c(rep("DAA", 1), rep("SR",5), rep("DAA",1), rep("SR",2),
                                          rep("DAA",1)))


head(combined.TCR[[1]])
length(combined.TCR)

#Export the paired clonotypes
exportClones(combined.TCR, write.file = T, file.name = "clones_CD8_DAA_SR.csv")
saveRDS(combined.TCR, "./combined_TCR_CD8_DAA_SR_AP.rds")

#Combine clones and Seurat object
#Load seurat Object
seurat_harmony<-readRDS("./integrated_CD8_DAA_SR-SR_AP_harmony_0_3.rds")

#Add condition columnn
seurat_harmony$condition <- ifelse(grepl("^DAA", seurat_harmony$orig.ident), "DAA", "SR")

cell.barcodes <- rownames(seurat_harmony[[]])
cell.barcodes <- stringr::str_split(cell.barcodes, "_", simplify = TRUE)[, 1]
cell.barcodes <- paste0(seurat_harmony$orig.ident, "_", cell.barcodes)
seurat_harmony <- RenameCells(seurat_harmony, new.names = cell.barcodes)
head(seurat_harmony)

seurat_TCR <- combineExpression(combined.TCR, 
                                seurat_harmony, 
                                cloneCall="aa",
                                proportion = TRUE) 
head(seurat_TCR)
#Export combined object
saveRDS(seurat_TCR, "./seurat_TCR_CD8_DAA_SR_AP.rds")

#Subset seurat TCR object by condition
seurat_DAA <- subset(seurat_TCR, subset= condition == "DAA")
seurat_SR <- subset(seurat_TCR, subset= condition == "SR")

#Interconnection of clusters
library(circlize)
library(scales)

#Add cluster names
library(magrittr)
seurat_SR@meta.data %<>%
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
head(seurat_SR)
Idents(seurat_SR) <- "cluster_names"

seurat_DAA@meta.data %<>%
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
head(seurat_DAA)
Idents(seurat_DAA) <- "cluster_names"

##FIGURE 6E
##Assign colors to each cluster
cluster_colors <- c(
  "Memory-like" = "#77aadd",
  "EEC I" = "#ee8866",  
  "EEC II" = "#eedd88",  
  "TEX-eff" = "#ffaabb",  
  "TEMRA" = "#99ddff",
  "MAIT" = "#44bb99",
  "TSCM" = "#bbcc33",
  "SLEC" = "#aaaa00",
  "CCR7+" = "#555555"  
)

cluster_order <- names(cluster_colors) 

Idents(seurat_DAA) <- factor(
  seurat_DAA$cluster_names,
  levels = cluster_order
)

Idents(seurat_SR) <- factor(
  seurat_SR$cluster_names,
  levels = cluster_order
)


##SR
circles_SR <- getCirclize(seurat_SR, group.by = "cluster_names")
circos.clear()
circos.par(gap.degree = 3)

par(cex = 1.2)  # increase globally

chordDiagram(
  circles_SR,
  order = cluster_order,
  grid.col = cluster_colors[cluster_order],
  self.link = 1,
  directional = 1,
  direction.type = "arrows",
  link.arr.type = "big.arrow"
)


##DAA
circles_DAA <- getCirclize(seurat_DAA, group.by = "cluster_names")
circos.clear()
circos.par(gap.degree = 3)
par(cex = 1.2) 
chordDiagram(
  circles_DAA,
  order = cluster_order,
  grid.col = cluster_colors[cluster_order],
  self.link = 1,
  directional = 1,
  direction.type = "arrows",
  link.arr.type = "big.arrow"
)

#Figure 7SA
##Highlight clones in UMAP
library(ggsci) #palettes scientifiques
#DAA1
seurat_DAA <- highlightClones(seurat_DAA, 
                              cloneCall= "aa", 
                              sequence = c("NA_CASSFDSGGYEQYF", 
                                           "CVVNKMAGTALIF_CASSDNPGLAGELFF",
                                           "CAATGRLYNQGGKLIF_CASSLKRGWLGGELFF",
                                           "CAVGTHSGGSNYKLTF_CASSFDSGGYEQYF",
                                           "CAARTNTGNQFYF_CASSLWGGSNTGELFF",
                                           "CAEIGILTGGGNKLTF_CASSLGGGGADTQYF",
                                           "CAVEGVNARLMF_CASRGGEFLGNEQFF",
                                           "NA_CASSLGVNSLAYNEQFF",
                                           "CAARFTGTASKLTF_CASSEYKAGQYEQYF",
                                           "	CAARFTGTASKLTF;CALSRRKVVPRTGTASKLTF_CASSEYKAGQYEQYF"))
DimPlot(seurat_DAA, group.by = "highlight", pt.size = 1.3, alpha=0.9) + 
  guides(color = guide_legend(nrow = 4, byrow = TRUE)) + 
  scale_color_brewer(palette= "Paired", na.value = "lightgrey")+
  ggplot2::theme_minimal(base_size = 14) +
  theme(
    plot.title = element_blank(),
    legend.position = "bottom",
    
    legend.text = element_text(size = 7),     
    legend.title = element_blank(),
    
    legend.key.size = unit(0.3, "cm"),        
    legend.spacing.x = unit(0.1, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    
    panel.grid = element_blank(),
    axis.title = element_text(size=10),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_line()
  )+
  labs(x = "UMAP 1", y = "UMAP 2")

#DAA2
seurat_DAA <- highlightClones(seurat_DAA, 
                              cloneCall= "aa", 
                              sequence = c("CARNAGNMLTF_CATKKTTGVANEKLFF", 
                                           "NA_CATKKTTGVANEKLFF",
                                           "CAETPSPSYDKVIF_CSARDPSGLAGGIGETQYF",
                                           "CAESINNAGNMLTF_CSATTSASSTDTQYF",
                                           "CARNTGNQFYF_CASSKVSGTGTYGYTF",
                                           "CARNAGNMLTF_NA",
                                           "NA_CSATTSASSTDTQYF",
                                           "CAESMSNQGGKLIF_CASSLAGREELFF",
                                           "CAIIGSNDYKLSF_CASSGRAFYNEQFF",
                                           "NA_CASSSTARPSSYNEQFF"))

DimPlot(seurat_DAA, group.by = "highlight", pt.size = 1.3, alpha=0.9) + 
  guides(color = guide_legend(nrow = 4, byrow = TRUE)) + 
  scale_color_brewer(palette= "Paired", na.value = "lightgrey")+
  ggplot2::theme_minimal(base_size = 14) +
  theme(
    plot.title = element_blank(),
    legend.position = "bottom",
    
    legend.text = element_text(size = 7),     
    legend.title = element_blank(),
    
    legend.key.size = unit(0.3, "cm"),        
    legend.spacing.x = unit(0.1, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    
    panel.grid = element_blank(),
    axis.title = element_text(size=10),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_line()
  )+
  labs(x = "UMAP 1", y = "UMAP 2")

#DAA3
seurat_DAA <- highlightClones(seurat_DAA, 
                              cloneCall= "aa", 
                              sequence = c("CAMREGMDSNYQLIW_CASSFYRGDTQYF", 
                                           "NA_CASSFYRGDTQYF",
                                           "CAENIPRGTSYDKVIF_CASSHGVHYEQYF",
                                           "NA_CASSLLHPNEQFF",
                                           "NA_CASSHGVHYEQYF",
                                           "NA_CASSLTGTTEAFF",
                                           "NA_CASSQEASETSYEQYF",
                                           "CAASIYGNQFYF_CASSIPRQGARQPQHF",
                                           "CAPRRGSYIPTF_CASSSSYEQYF",
                                           "NA_CASSPSSGTGELFF"))

DimPlot(seurat_DAA, group.by = "highlight", pt.size = 1.3, alpha=0.9) + 
  guides(color = guide_legend(nrow = 4, byrow = TRUE)) + 
  scale_color_brewer(palette= "Paired", na.value = "lightgrey")+
  ggplot2::theme_minimal(base_size = 14) +
  theme(
    plot.title = element_blank(),
    legend.position = "bottom",
    
    legend.text = element_text(size = 7),     
    legend.title = element_blank(),
    
    legend.key.size = unit(0.3, "cm"),        
    legend.spacing.x = unit(0.1, "cm"),
    legend.spacing.y = unit(0.1, "cm"),
    
    panel.grid = element_blank(),
    axis.title = element_text(size=10),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_line()
  )+
  labs(x = "UMAP 1", y = "UMAP 2")


#FIGURE S7B
#Gene expression profile of top 20 clonotypes
##Create a table of clonotype × timepoint
meta <- seurat_TCR@meta.data
ct_tab <- table(meta$CTaa, meta$condition)

##Find clonotypes present in both EA and FU
clones_names <- rownames(ct_tab)
length(clones_names)


##Subset Seurat object to remove cells without TCR data
sub_seurat <- subset(seurat_TCR, subset = CTaa %in% clones_names)
head(sub_seurat)
head(seurat_TCR)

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

df <- FetchData(sub_seurat, 
                vars = c(genes, "CTaa", "condition"))

avg_expr <- df %>%
  group_by(CTaa, condition) %>%
  summarize(across(all_of(genes), mean, .names = "mean_{.col}"),
            .groups = "drop")

##Count cells per clonotype per condition
to_remove <- c("CAVMDSNYQLIW_CSARGTSGRARFFQETQYF", "CAVKNSNYQLIW_CASSQEASSGANVLTF")

top_clones_cond <- df %>%
  filter(!CTaa %in% to_remove) %>%  
  group_by(condition, CTaa) %>% 
  summarise(n_cells = n(), .groups = "drop") %>%
  arrange(condition, desc(n_cells)) %>%
  group_by(condition) %>%
  slice_head(n = 20) %>%   #Top 20 within each condition
  ungroup()
length(unique(top_clones_cond$CTaa))

library(writexl)
write_xlsx(top_clones_cond, "./top_clones_condition_CD8_DAA-SR.xlsx")

##Extract the unique clonotype IDs
top_ctaas <- unique(top_clones_cond$CTaa)

##Filter avg_expr to only top clones
avg_expr_filtered <- avg_expr %>%
  filter(CTaa %in% top_ctaas)

##Heatmap
avg_expr_long <- avg_expr_filtered %>%
  pivot_longer(
    cols = starts_with("mean_"),
    names_to = "gene",
    values_to = "expression"
  ) %>%
  mutate(gene = gsub("^mean_", "", gene)) 

##
mat <- avg_expr_long %>%
  select(CTaa, gene, expression) %>%
  pivot_wider(names_from  = gene,
              values_from = expression) %>%
  column_to_rownames("CTaa")

# Row annotation for condition
anno_row <- top_clones_cond %>% 
  group_by(CTaa) %>% 
  summarize(Group = case_when(
    all(condition == "SR") & n() == 1    ~ "SR",
    all(condition == "DAA") & n() == 1    ~ "DAA",
    TRUE                                 ~ "Other"),
    .groups = "drop") %>%
  column_to_rownames("CTaa")

colnames(anno_row)
# Color for annotation
anno_colors <- list(
  Group = c(SR = "dodgerblue1", DAA = "#ff7300")
)
# order clones by condition
ordered_clones <- anno_row %>%
  arrange(factor(Group, levels = c("SR", "DAA"))) %>%
  rownames()

unique(anno_row$condition) 

pheatmap(mat[ordered_clones, ],
         scale = "column",
         annotation_row = anno_row,
         annotation_colors = anno_colors,
         cluster_rows = F,
         cluster_cols = FALSE,        # Preserve biological gene grouping
         show_rownames = TRUE,
         fontsize_row = 7,
         fontsize_col = 8,
         angle_col = 45,
         color = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         main = "Top 20 Clonotypes per Condition — Gene Expression",
         cellwidth = 10,       # Width of each cell
         cellheight = 10,      # Height of each cell
         margins = c(50, 100))


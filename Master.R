library("leiden")
library("reticulate")
library("DESeq2")
#use_condaenv("scrnaseq", required = TRUE) #for scvi, do not load the leiden package after loading this, as another python version will be initialized
library("sceasy")
`%>%` <- magrittr::`%>%`
library("DoubletFinder")
library("qs")
library("Seurat")
library("future")
library("patchwork")
library("tidyverse")
library("boot")
library("writexl")
library("readr")
library("readxl")
library("MAST")
library("limma")
library("cowplot")
library("AUCell")
library("RCurl")
library("scCustomize")
library("SoupX")
library("glmGamPoi")
library("harmony")
library("pheatmap")
library("metap")
library("rtracklayer")
library("data.table")
set.seed(12345)

#D2AM dataset
seurat_object_all_joined <- qread("/faststorage/project/am_single_cell_seq/Dataset/D2AM/R/seurat_object_all_joined.rds", nthreads = 8)

#IAV dataset
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- qread("cellranger_viralmitoregressed_viralgenesomitted_IAVinIFNremoved_cellbender_info.rds", nthreads = 8)

#Control cells from both SeV and IAV datasets. Used for manual annotation of control cells.
merged <- qread("/faststorage/project/am_single_cell_seq/Dataset/all_donors/integrated_control_cells_from_IAV_SeV_dataset.rds", nthreads = 8)

cb_seurat_split_merged <- qread("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/cellbender_seurat_merged_all_samples.rds", nthreads = 8)
cb_seurat_split_merged_nobadAM102 <- qread("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/cellbender_seurat_merged_without_badAM102.rds", nthreads = 8)

# Save count matrices etc. ####
# Save seurat_all_filtered count matrices
counts <- seurat_all_filtered[["RNA"]]$counts %>% data.frame()
SCT_normalized_counts <- seurat_all_filtered[["SCT"]]$data %>% data.frame()
SCT_corrected_counts <- seurat_all_filtered[["SCT"]]$counts %>% data.frame()
control_cells_raw_counts <- subset(seurat_all_filtered, subset = treatment == "control")[["RNA"]]$counts %>% data.frame()
control_cells_SCT_corrected_counts <- subset(seurat_all_filtered, subset = treatment == "control")[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_normalized_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/SCT_normalized_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = control_cells_raw_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/seurat_all_filtered/control_cells_raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = control_cells_SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/seurat_all_filtered/control_cells_SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save IFNL1_ISG_clustering count matrices
counts <- IFNL1_custom_clustering[["RNA"]]$counts %>% data.frame()
SCT_normalized_counts <- IFNL1_custom_clustering[["SCT"]]$data
SCT_corrected_counts <- IFNL1_custom_clustering[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNL1_ISG_clustering/raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_normalized_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNL1_ISG_clustering/SCT_normalized_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNL1_ISG_clustering/SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save IFNA2_ISG_clustering count matrices
counts <- IFNA2_custom_clustering[["RNA"]]$counts %>% data.frame()
SCT_normalized_counts <- IFNA2_custom_clustering[["SCT"]]$data
SCT_corrected_counts <- IFNA2_custom_clustering[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNA2_ISG_clustering/raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_normalized_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNA2_ISG_clustering/SCT_normalized_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/IFNA2_ISG_clustering/SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save cb_seurat_split_merged_nobadAM102
counts <- cb_seurat_split_merged_nobadAM102[["RNA"]]$counts %>% data.frame()
SCT_corrected_counts <- cb_seurat_split_merged_nobadAM102[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/cb_seurat_split_merged_nobadAM102/raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/cb_seurat_split_merged_nobadAM102/SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save seurat_all_filtered_viralgenesomitted
counts <- seurat_all_filtered_viralgenesomitted[["RNA"]]$counts %>% data.frame()
SCT_corrected_counts <- seurat_all_filtered_viralgenesomitted[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/seurat_all_filtered_viralgenesomitted/raw_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/count_matrices_and_other_raw_exports_from_seurat/seurat_all_filtered_viralgenesomitted/SCT_corrected_count_matrix.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save merged
counts <- merged[["RNA"]]$counts %>% data.frame()
SCT_corrected_counts <- merged[["SCT"]]$counts %>% data.frame()
write.table(x = counts, file = "/faststorage/project/am_single_cell_seq/results/all_donors/count_matrices_and_other_raw_exports_from_seurat/control_cells_all_donors_raw_counts.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)
write.table(x = SCT_corrected_counts, file = "/faststorage/project/am_single_cell_seq/results/all_donors/count_matrices_and_other_raw_exports_from_seurat/control_cells_all_donors_SCT_counts.csv", quote = F, sep = ",", dec = ".", row.names = T, col.names = T)

# Save metadata
meta_viral_genes_omitted <- seurat_all_filtered_viralgenesomitted@meta.data
write.table(x = meta_viral_genes_omitted, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/metadata/seurat_all_filtered_viralgenesomitted.csv", quote = F, sep = ";", dec = ",", row.names = T, col.names = T)
### Load data sets ---- 
# Cellranger ----
AM101_control_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM1_test/outs/per_sample_outs/AM101_control/count/sample_filtered_feature_bc_matrix.h5")
AM101_IFNA2_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM1_test/outs/per_sample_outs/AM101_IFNA2/count/sample_filtered_feature_bc_matrix.h5")
AM101_IFNL1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM1_test/outs/per_sample_outs/AM101_IFNL1/count/sample_filtered_feature_bc_matrix.h5")
AM101_delNS1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM3_test/outs/per_sample_outs/AM101_delNS1/count/sample_filtered_feature_bc_matrix.h5")
AM101_IAV_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM3_test/outs/per_sample_outs/AM101_IAV/count/sample_filtered_feature_bc_matrix.h5")
AM102_control_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM2_test/outs/per_sample_outs/AM102_control/count/sample_filtered_feature_bc_matrix.h5")
AM102_IFNA2_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM2_test/outs/per_sample_outs/AM102_IFNA2/count/sample_filtered_feature_bc_matrix.h5")
AM102_IFNL1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM2_test/outs/per_sample_outs/AM102_IFNL1/count/sample_filtered_feature_bc_matrix.h5")
AM102_delNS1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM3_test/outs/per_sample_outs/AM102_delNS1/count/sample_filtered_feature_bc_matrix.h5")
AM102_IAV_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM3_test/outs/per_sample_outs/AM102_IAV/count/sample_filtered_feature_bc_matrix.h5")
AM107_control_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM4_test/outs/per_sample_outs/AM107_control/count/sample_filtered_feature_bc_matrix.h5")
AM107_IFNA2_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM4_test/outs/per_sample_outs/AM107_IFNA2/count/sample_filtered_feature_bc_matrix.h5")
AM107_IFNL1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM4_test/outs/per_sample_outs/AM107_IFNL1/count/sample_filtered_feature_bc_matrix.h5")
AM107_delNS1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM6_test/outs/per_sample_outs/AM107_delNS1/count/sample_filtered_feature_bc_matrix.h5")
AM107_IAV_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM6_test/outs/per_sample_outs/AM107_IAV/count/sample_filtered_feature_bc_matrix.h5")
AM108_control_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM5_test/outs/per_sample_outs/AM108_control/count/sample_filtered_feature_bc_matrix.h5")
AM108_IFNA2_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM5_test/outs/per_sample_outs/AM108_IFNA2/count/sample_filtered_feature_bc_matrix.h5")
AM108_IFNL1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM5_test/outs/per_sample_outs/AM108_IFNL1/count/sample_filtered_feature_bc_matrix.h5")
AM108_delNS1_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM6_test/outs/per_sample_outs/AM108_delNS1/count/sample_filtered_feature_bc_matrix.h5")
AM108_IAV_matrix <- Read10X_h5("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/alignment_output/GEM6_test/outs/per_sample_outs/AM108_IAV/count/sample_filtered_feature_bc_matrix.h5")

### Create seurat objects with gene expression data ----
#Make cellranger objects
obj_AM101_control <- CreateSeuratObject(AM101_control_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM101_IFNA2 <- CreateSeuratObject(AM101_IFNA2_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM101_IFNL1 <- CreateSeuratObject(AM101_IFNL1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM101_delNS1 <- CreateSeuratObject(AM101_delNS1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM101_IAV <- CreateSeuratObject(AM101_IAV_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM102_control <- CreateSeuratObject(AM102_control_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM102_IFNA2 <- CreateSeuratObject(AM102_IFNA2_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM102_IFNL1 <- CreateSeuratObject(AM102_IFNL1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM102_delNS1 <- CreateSeuratObject(AM102_delNS1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM102_IAV <- CreateSeuratObject(AM102_IAV_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM107_control <- CreateSeuratObject(AM107_control_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM107_IFNA2 <- CreateSeuratObject(AM107_IFNA2_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM107_IFNL1 <- CreateSeuratObject(AM107_IFNL1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM107_delNS1 <- CreateSeuratObject(AM107_delNS1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM107_IAV <- CreateSeuratObject(AM107_IAV_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM108_control <- CreateSeuratObject(AM108_control_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM108_IFNA2 <- CreateSeuratObject(AM108_IFNA2_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM108_IFNL1 <- CreateSeuratObject(AM108_IFNL1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM108_delNS1 <- CreateSeuratObject(AM108_delNS1_matrix$`Gene Expression`, min.cells = 5, min.features = 200)
obj_AM108_IAV <- CreateSeuratObject(AM108_IAV_matrix$`Gene Expression`, min.cells = 5, min.features = 200)

obj_AM101_control <- CreateSeuratObject(AM101_control_matrix$`Gene Expression`)
obj_AM101_IFNA2 <- CreateSeuratObject(AM101_IFNA2_matrix$`Gene Expression`)
obj_AM101_IFNL1 <- CreateSeuratObject(AM101_IFNL1_matrix$`Gene Expression`)
obj_AM101_delNS1 <- CreateSeuratObject(AM101_delNS1_matrix$`Gene Expression`)
obj_AM101_IAV <- CreateSeuratObject(AM101_IAV_matrix$`Gene Expression`)
obj_AM102_control <- CreateSeuratObject(AM102_control_matrix$`Gene Expression`)
obj_AM102_IFNA2 <- CreateSeuratObject(AM102_IFNA2_matrix$`Gene Expression`)
obj_AM102_IFNL1 <- CreateSeuratObject(AM102_IFNL1_matrix$`Gene Expression`)
obj_AM102_delNS1 <- CreateSeuratObject(AM102_delNS1_matrix$`Gene Expression`)
obj_AM102_IAV <- CreateSeuratObject(AM102_IAV_matrix$`Gene Expression`)
obj_AM107_control <- CreateSeuratObject(AM107_control_matrix$`Gene Expression`)
obj_AM107_IFNA2 <- CreateSeuratObject(AM107_IFNA2_matrix$`Gene Expression`)
obj_AM107_IFNL1 <- CreateSeuratObject(AM107_IFNL1_matrix$`Gene Expression`)
obj_AM107_delNS1 <- CreateSeuratObject(AM107_delNS1_matrix$`Gene Expression`)
obj_AM107_IAV <- CreateSeuratObject(AM107_IAV_matrix$`Gene Expression`)
obj_AM108_control <- CreateSeuratObject(AM108_control_matrix$`Gene Expression`)
obj_AM108_IFNA2 <- CreateSeuratObject(AM108_IFNA2_matrix$`Gene Expression`)
obj_AM108_IFNL1 <- CreateSeuratObject(AM108_IFNL1_matrix$`Gene Expression`)
obj_AM108_delNS1 <- CreateSeuratObject(AM108_delNS1_matrix$`Gene Expression`)
obj_AM108_IAV <- CreateSeuratObject(AM108_IAV_matrix$`Gene Expression`)

### Populate each seurat object with HTO data and other metadata ----
obj_AM101_control[["HTO"]] <- CreateAssayObject(AM101_control_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM101_control)])
obj_AM101_IFNA2[["HTO"]] <- CreateAssayObject(AM101_IFNA2_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM101_IFNA2)])
obj_AM101_IFNL1[["HTO"]] <- CreateAssayObject(AM101_IFNL1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM101_IFNL1)])
obj_AM101_delNS1[["HTO"]] <- CreateAssayObject(AM101_delNS1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM101_delNS1)])
obj_AM101_IAV[["HTO"]] <- CreateAssayObject(AM101_IAV_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM101_IAV)])
obj_AM102_control[["HTO"]] <- CreateAssayObject(AM102_control_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM102_control)])
obj_AM102_IFNA2[["HTO"]] <- CreateAssayObject(AM102_IFNA2_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM102_IFNA2)])
obj_AM102_IFNL1[["HTO"]] <- CreateAssayObject(AM102_IFNL1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM102_IFNL1)])
obj_AM102_delNS1[["HTO"]] <- CreateAssayObject(AM102_delNS1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM102_delNS1)])
obj_AM102_IAV[["HTO"]] <- CreateAssayObject(AM102_IAV_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM102_IAV)])
obj_AM107_control[["HTO"]] <- CreateAssayObject(AM107_control_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM107_control)])
obj_AM107_IFNA2[["HTO"]] <- CreateAssayObject(AM107_IFNA2_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM107_IFNA2)])
obj_AM107_IFNL1[["HTO"]] <- CreateAssayObject(AM107_IFNL1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM107_IFNL1)])
obj_AM107_delNS1[["HTO"]] <- CreateAssayObject(AM107_delNS1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM107_delNS1)])
obj_AM107_IAV[["HTO"]] <- CreateAssayObject(AM107_IAV_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM107_IAV)])
obj_AM108_control[["HTO"]] <- CreateAssayObject(AM108_control_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM108_control)])
obj_AM108_IFNA2[["HTO"]] <- CreateAssayObject(AM108_IFNA2_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM108_IFNA2)])
obj_AM108_IFNL1[["HTO"]] <- CreateAssayObject(AM108_IFNL1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM108_IFNL1)])
obj_AM108_delNS1[["HTO"]] <- CreateAssayObject(AM108_delNS1_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM108_delNS1)])
obj_AM108_IAV[["HTO"]] <- CreateAssayObject(AM108_IAV_matrix[["Multiplexing Capture"]][,colnames(x = obj_AM108_IAV)])

#Donor
obj_AM101_control$donor <- "AM101"
obj_AM101_IFNA2$donor <- "AM101"
obj_AM101_IFNL1$donor <- "AM101"
obj_AM101_delNS1$donor <- "AM101"
obj_AM101_IAV$donor <- "AM101"
obj_AM102_control$donor <- "AM102"
obj_AM102_IFNA2$donor <- "AM102"
obj_AM102_IFNL1$donor <- "AM102"
obj_AM102_delNS1$donor <- "AM102"
obj_AM102_IAV$donor <- "AM102"
obj_AM107_control$donor <- "AM107"
obj_AM107_IFNA2$donor <- "AM107"
obj_AM107_IFNL1$donor <- "AM107"
obj_AM107_delNS1$donor <- "AM107"
obj_AM107_IAV$donor <- "AM107"
obj_AM108_control$donor <- "AM108"
obj_AM108_IFNA2$donor <- "AM108"
obj_AM108_IFNL1$donor <- "AM108"
obj_AM108_delNS1$donor <- "AM108"
obj_AM108_IAV$donor <- "AM108"

#Treatment
obj_AM101_control$treatment <- "control"
obj_AM101_IFNA2$treatment <- "IFNA2"
obj_AM101_IFNL1$treatment <- "IFNL1"
obj_AM101_delNS1$treatment <- "delNS1"
obj_AM101_IAV$treatment <- "IAV"
obj_AM102_control$treatment <- "control"
obj_AM102_IFNA2$treatment <- "IFNA2"
obj_AM102_IFNL1$treatment <- "IFNL1"
obj_AM102_delNS1$treatment <- "delNS1"
obj_AM102_IAV$treatment <- "IAV"
obj_AM107_control$treatment <- "control"
obj_AM107_IFNA2$treatment <- "IFNA2"
obj_AM107_IFNL1$treatment <- "IFNL1"
obj_AM107_delNS1$treatment <- "delNS1"
obj_AM107_IAV$treatment <- "IAV"
obj_AM108_control$treatment <- "control"
obj_AM108_IFNA2$treatment <- "IFNA2"
obj_AM108_IFNL1$treatment <- "IFNL1"
obj_AM108_delNS1$treatment <- "delNS1"
obj_AM108_IAV$treatment <- "IAV"

#GEM
obj_AM101_control$GEM_nr <- "GEM1"
obj_AM101_IFNA2$GEM_nr <- "GEM1"
obj_AM101_IFNL1$GEM_nr <- "GEM1"
obj_AM101_delNS1$GEM_nr <- "GEM3"
obj_AM101_IAV$GEM_nr <- "GEM3"
obj_AM102_control$GEM_nr <- "GEM2"
obj_AM102_IFNA2$GEM_nr <- "GEM2"
obj_AM102_IFNL1$GEM_nr <- "GEM2"
obj_AM102_delNS1$GEM_nr <- "GEM3"
obj_AM102_IAV$GEM_nr <- "GEM3"
obj_AM107_control$GEM_nr <- "GEM4"
obj_AM107_IFNA2$GEM_nr <- "GEM4"
obj_AM107_IFNL1$GEM_nr <- "GEM4"
obj_AM107_delNS1$GEM_nr <- "GEM6"
obj_AM107_IAV$GEM_nr <- "GEM6"
obj_AM108_control$GEM_nr <- "GEM5"
obj_AM108_IFNA2$GEM_nr <- "GEM5"
obj_AM108_IFNL1$GEM_nr <- "GEM5"
obj_AM108_delNS1$GEM_nr <- "GEM6"
obj_AM108_IAV$GEM_nr <- "GEM6"

#Intended treatment
obj_AM101_control$intended_treatment <- "AM101_control"
obj_AM101_IFNA2$intended_treatment <- "AM101_IFNA2"
obj_AM101_IFNL1$intended_treatment <- "AM101_IFNL1"
obj_AM101_delNS1$intended_treatment <- "AM101_delNS1"
obj_AM101_IAV$intended_treatment <- "AM101_IAV"
obj_AM102_control$intended_treatment <- "AM102_control"
obj_AM102_IFNA2$intended_treatment <- "AM102_IFNA2"
obj_AM102_IFNL1$intended_treatment <- "AM102_IFNL1"
obj_AM102_delNS1$intended_treatment <- "AM102_delNS1"
obj_AM102_IAV$intended_treatment <- "AM102_IAV"
obj_AM107_control$intended_treatment <- "AM107_control"
obj_AM107_IFNA2$intended_treatment <- "AM107_IFNA2"
obj_AM107_IFNL1$intended_treatment <- "AM107_IFNL1"
obj_AM107_delNS1$intended_treatment <- "AM107_delNS1"
obj_AM107_IAV$intended_treatment <- "AM107_IAV"
obj_AM108_control$intended_treatment <- "AM108_control"
obj_AM108_IFNA2$intended_treatment <- "AM108_IFNA2"
obj_AM108_IFNL1$intended_treatment <- "AM108_IFNL1"
obj_AM108_delNS1$intended_treatment <- "AM108_delNS1"
obj_AM108_IAV$intended_treatment <- "AM108_IAV"

## Group objects in different lists for easier processing
objects <- c(obj_AM101_control, obj_AM101_IFNA2, obj_AM101_IFNL1, obj_AM101_delNS1, obj_AM101_IAV, 
             obj_AM102_control, obj_AM102_IFNA2, obj_AM102_IFNL1, obj_AM102_delNS1, obj_AM102_IAV, 
             obj_AM107_control, obj_AM107_IFNA2, obj_AM107_IFNL1, obj_AM107_delNS1, obj_AM107_IAV, 
             obj_AM108_control, obj_AM108_IFNA2, obj_AM108_IFNL1, obj_AM108_delNS1, obj_AM108_IAV)

# all donors workflow ----
seurat_all_unfiltered <- merge(objects[[1]], 
                               y=c(objects[[2]], objects[[3]], objects[[4]], objects[[5]], objects[[6]],
                                   objects[[7]], objects[[8]], objects[[9]], objects[[10]], objects[[11]],
                                   objects[[12]], objects[[13]], objects[[14]], objects[[15]], objects[[16]],
                                   objects[[17]], objects[[18]], objects[[19]], objects[[20]]),
                               add.cell.id = c("AM101_control", "AM101_IFNA2", "AM101_IFNL1", "AM101_delNS1", "AM101_IAV",
                                               "AM102_control", "AM102_IFNA2", "AM102_IFNL1", "AM102_delNS1", "AM102_IAV",
                                               "AM107_control", "AM107_IFNA2", "AM107_IFNL1", "AM107_delNS1", "AM107_IAV",
                                               "AM108_control", "AM108_IFNA2", "AM108_IFNL1", "AM108_delNS1", "AM108_IAV"))

### Adding QC parameters ----
#Add percentage of mitochondrial content
for (i in 1:length(objects)) {
  objects[[i]] <- PercentageFeatureSet(objects[[i]], pattern = "^MT-", col.name = "percent.mt")
}

#Add percentage of viral content
for (i in 1:length(objects)) {
  objects[[i]] <- PercentageFeatureSet(objects[[i]], pattern = "^FLUAV", col.name = "percent.viral")
}

#Add percentage of ribosomal content
for (i in 1:length(objects)) {
  objects[[i]] <- PercentageFeatureSet(objects[[i]], pattern = "^RP[SL]", col.name = "percent.ribo")
} 

#Add "novelty score" (log10 of number of genes per cell divided by log10 of number of UMIs per cell)
for (i in 1:length(objects)) {
  objects[[i]]$log10GenesPerUmi <- log10(objects[[i]]$nFeature_RNA)/log10(objects[[i]]$nCount_RNA)
}

for (i in 1:length(objects)) {
  print(paste0("objects[[",i,"]] is ", unique(objects[[i]]$intended_treatment)))
}

VlnPlot(objects[[1]], assay = "HTO", features = "nCount_RNA", pt.size = 0.1, log = T)
RidgePlot(objects[[2]], assay = "HTO", features = rownames(objects[[2]][["HTO"]]))

### Filtering data sets to remove tails of nCount_RNA, nFeature_RNA and percent.mt histograms ----
objects[[1]] <- subset(objects[[1]], subset = nCount_RNA < 22000 & nCount_RNA >4000 & nFeature_RNA > 1500 & nFeature_RNA < 5200 & percent.mt < 5) #AM101 control
objects[[2]] <- subset(objects[[2]], subset = nCount_RNA < 22000 & nCount_RNA >4500 & nFeature_RNA > 1400 & nFeature_RNA < 5000 & percent.mt < 5) #AM101 IFNA2
objects[[3]] <- subset(objects[[3]], subset = nCount_RNA < 22000 & nCount_RNA >5000 & nFeature_RNA > 1400 & nFeature_RNA < 5200 & percent.mt < 5) #AM101 IFNL1
objects[[4]] <- subset(objects[[4]], subset = nCount_RNA < 30000 & nCount_RNA >4000 & nFeature_RNA > 1500 & nFeature_RNA < 6000 & percent.mt < 5) #AM101 delNS1
objects[[5]] <- subset(objects[[5]], subset = nCount_RNA < 30000 & nCount_RNA >4500 & nFeature_RNA > 1500 & nFeature_RNA < 5800 & percent.mt < 5) #AM101 IAV
objects[[6]] <- subset(objects[[6]], subset = nCount_RNA < 8000 & nCount_RNA >900 & nFeature_RNA > 700 & nFeature_RNA < 3000 & percent.mt < 5) #AM102 control
objects[[7]] <- subset(objects[[7]], subset = nCount_RNA < 8000 & nCount_RNA >900 & nFeature_RNA > 700 & nFeature_RNA < 3000 & percent.mt < 5) #AM102 IFNA2
objects[[8]] <- subset(objects[[8]], subset = nCount_RNA < 8000 & nCount_RNA >900 & nFeature_RNA > 700 & nFeature_RNA < 2900 & percent.mt < 5) #AM102 IFNL1
objects[[9]] <- subset(objects[[9]], subset = nCount_RNA < 34000 & nCount_RNA >3000 & nFeature_RNA > 1500 & nFeature_RNA < 6500 & percent.mt < 5) #AM102 delNS1
objects[[10]] <- subset(objects[[10]], subset = nCount_RNA < 30000 & nCount_RNA >4000 & nFeature_RNA > 1500 & nFeature_RNA < 6300 & percent.mt < 5) #AM102 IAV
objects[[11]] <- subset(objects[[11]], subset = nCount_RNA < 60000 & nCount_RNA >9000 & nFeature_RNA > 3000 & nFeature_RNA < 8200 & percent.mt < 5) #AM107 control
objects[[12]] <- subset(objects[[12]], subset = nCount_RNA < 60000 & nCount_RNA >10000 & nFeature_RNA > 3000 & nFeature_RNA < 8000 & percent.mt < 5) #AM107 IFNA2
objects[[13]] <- subset(objects[[13]], subset = nCount_RNA < 60000 & nCount_RNA >10000 & nFeature_RNA > 3000 & nFeature_RNA < 8000 & percent.mt < 5) #AM107 IFNL1
objects[[14]] <- subset(objects[[14]], subset = nCount_RNA < 60000 & nCount_RNA >14500 & nFeature_RNA > 3000 & nFeature_RNA < 8200 & percent.mt < 5) #AM107 delNS1
objects[[15]] <- subset(objects[[15]], subset = nCount_RNA < 60000 & nCount_RNA >13000 & nFeature_RNA > 3500 & nFeature_RNA < 8000 & percent.mt < 5) #AM107 IAV
objects[[16]] <- subset(objects[[16]], subset = nCount_RNA < 65000 & nCount_RNA >7500 & nFeature_RNA > 3000 & nFeature_RNA < 8600 & percent.mt < 5) #AM108 control
objects[[17]] <- subset(objects[[17]], subset = nCount_RNA < 67500 & nCount_RNA >12000 & nFeature_RNA > 2800 & nFeature_RNA < 8100 & percent.mt < 5) #AM108 IFNA2
objects[[18]] <- subset(objects[[18]], subset = nCount_RNA < 67500 & nCount_RNA >8000 & nFeature_RNA > 3000 & nFeature_RNA < 8000 & percent.mt < 5) #AM108 IFNL1
objects[[19]] <- subset(objects[[19]], subset = nCount_RNA < 62500 & nCount_RNA >11000 & nFeature_RNA > 3500 & nFeature_RNA < 7600 & percent.mt < 5) #AM108 delNS1
objects[[20]] <- subset(objects[[20]], subset = nCount_RNA < 55000 & nCount_RNA >11500 & nFeature_RNA > 3400 & nFeature_RNA < 7500 & percent.mt < 5) #AM108 IAV

# Calculate cell cycle scores and evaluate cell cycle impact on the dataset ----
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

#Clone object list, compute cell cycle score on normalized data and paste to unnormalized object list:
objects_norm <- objects
#normalize RNA count data
for (i in 1:length(objects_norm)) {
  objects_norm[[i]] <- NormalizeData(objects_norm[[i]])
}
for (i in 1:length(objects_norm)) {
  objects_norm[[i]] <- FindVariableFeatures(objects_norm[[i]])
}
for (i in 1:length(objects_norm)) {
  objects_norm[[i]] <- ScaleData(objects_norm[[i]])
}
#compute cell cycle scores
for (i in 1:length(objects_norm)) {
  objects_norm[[i]] <- CellCycleScoring(objects_norm[[i]], s.features = s.genes, g2m.features = g2m.genes)
}
#transfer meta.data dataframe to original object list
for (i in 1:length(objects)) {
  objects[[i]]@meta.data <- objects_norm[[i]]@meta.data
}

# Merge data sets ----
# All samples
seurat_all_filtered <- merge(objects[[1]], y=c(objects[[2]], objects[[3]], objects[[4]], objects[[5]], 
                                               objects[[6]], objects[[7]], objects[[8]], objects[[9]], objects[[10]], 
                                               objects[[11]], objects[[12]], objects[[13]], objects[[14]], objects[[15]], 
                                               objects[[16]], objects[[17]], objects[[18]], objects[[19]], objects[[20]]),
                             add.cell.id = c(unique(objects[[1]]$intended_treatment), unique(objects[[2]]$intended_treatment), unique(objects[[3]]$intended_treatment), unique(objects[[4]]$intended_treatment), unique(objects[[5]]$intended_treatment), 
                                             unique(objects[[6]]$intended_treatment), unique(objects[[7]]$intended_treatment), unique(objects[[8]]$intended_treatment), unique(objects[[9]]$intended_treatment), unique(objects[[10]]$intended_treatment), 
                                             unique(objects[[11]]$intended_treatment), unique(objects[[12]]$intended_treatment), unique(objects[[13]]$intended_treatment), unique(objects[[14]]$intended_treatment), unique(objects[[15]]$intended_treatment), 
                                             unique(objects[[16]]$intended_treatment), unique(objects[[17]]$intended_treatment), unique(objects[[18]]$intended_treatment), unique(objects[[19]]$intended_treatment), unique(objects[[20]]$intended_treatment)))

# Without AM102 control, AM102 IFNA2, AM102 IFNL1
seurat_all_filtered <- merge(objects[[1]], y=c(objects[[2]], objects[[3]], objects[[4]], objects[[5]], 
                                               objects[[9]], objects[[10]], 
                                               objects[[11]], objects[[12]], objects[[13]], objects[[14]], objects[[15]],
                                               objects[[16]], objects[[17]], objects[[18]], objects[[19]], objects[[20]]),
                             add.cell.id = c(unique(objects[[1]]$intended_treatment), unique(objects[[2]]$intended_treatment), unique(objects[[3]]$intended_treatment), unique(objects[[4]]$intended_treatment), unique(objects[[5]]$intended_treatment), 
                                             unique(objects[[9]]$intended_treatment), unique(objects[[10]]$intended_treatment), 
                                             unique(objects[[11]]$intended_treatment), unique(objects[[12]]$intended_treatment), unique(objects[[13]]$intended_treatment), unique(objects[[14]]$intended_treatment), unique(objects[[15]]$intended_treatment), 
                                             unique(objects[[16]]$intended_treatment), unique(objects[[17]]$intended_treatment), unique(objects[[18]]$intended_treatment), unique(objects[[19]]$intended_treatment), unique(objects[[20]]$intended_treatment)))

# Cell cycle QC workflow by hbctraining https://hbctraining.github.io/scRNA-seq_online/lessons/06_SC_SCT_normalization.html ----
seurat_all_filtered_cc <- NormalizeData(seurat_all_filtered)# Normalizing data, just to check for variation in the data - not the final normalization I will use (that will be SCTransform)
seurat_all_filtered_cc[["RNA"]] <- JoinLayers(seurat_all_filtered_cc[["RNA"]]) #cellcyclescoring does not accept multi layer objects, so layers are joined here
seurat_all_filtered_cc <- CellCycleScoring(seurat_all_filtered_cc, s.features = s.genes, g2m.features = g2m.genes)#calculate score and put it in metadata
seurat_all_filtered_cc <- FindVariableFeatures(seurat_all_filtered_cc, nfeatures = 5000) #identifies the 2000 most variable genes across datasets
seurat_all_filtered_cc <- ScaleData(seurat_all_filtered_cc) #Scales data so all cells "contain" the same number of UMIs
seurat_all_filtered_cc <- RunPCA(seurat_all_filtered_cc) #calculate PCAs to look at separation based on different parameters, little difference between the three cycles, no need to regress out cell cycle scores

#Generate plots for cell cycle qc
ranked_variable_genes <- VariableFeatures(seurat_all_filtered_cc)
top_genes <- ranked_variable_genes[1:15]#get top 15 variable genes
p1 <- VariableFeaturePlot(seurat_all_filtered_cc) %>% LabelPoints(points = top_genes, repel = T) #plot of variable genes, 7 viral genes present, so percent.viral needs to be regressed out
p2 <- DimPlot(seurat_all_filtered_cc, group.by = "Phase", split.by = "Phase") #plot and color+split according to cell cycle phase
FeaturePlot(seurat_all_filtered_cc, features = c("S.Score", "G2M.Score"), order = T)#feature plot with cellcycles highlighted

#save cell cycle plot and variable features plot
ggsave2(file = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/cell_cycle_pca.pdf", plot = p2)
ggsave2(file = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/variable_features.pdf", plot = p1)

# Mitochondrial content evaluation by PCA plot ----
#get quartile values for mitochondrial content
summary(seurat_all_filtered@meta.data$percent.mt)

# Turn percent.mt into categorical factor vector based on quartile values
seurat_all_unfiltered_cc@meta.data$mitoFr <- cut(seurat_all_filtered_cc@meta.data$percent.mt, 
                                                 breaks=c(-Inf, 1.741, 2.403, 2.971, Inf), 
                                                 labels=c("Q1 (<1,741%)","Q2 (1,741%<X<2,403%)","Q3 (2,403%<X<2.971%)", "Q4 (>2.971%)"))
#Plot PCA plots split by mitochondrial content quartiles
p3 <- DimPlot(seurat_all_filtered_cc, group.by = "donor", split.by = "mitoFr", pt.size = 0.5) + ggtitle("Mitochondrial content quartiles")
p3

ggsave2(file = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/PCA_mitochondrial_quartiles_filtered_treatment.pdf", height = 5, width = 14)
ggsave2(file = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/PCA_mitochondrial_quartiles_filtered_treatment.pdf", plot = p3, width = 14)
ggsave2(file = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/PCA_mitochondrial_quartiles_unfiltered_treatment.pdf", plot = p4, width = 14)

# QC plots ----
plots_ncount = list()
plots_nfeature = list()
plots_percent.mt = list()
plots_percent.ribo = list()
plots_combined = list()

#Generate plots for UMIs per cell, genes per cell, mitochondrial content per cell, ribosomal content per cell
for (i in 1:length(objects)) {
  p1 <- ggplot(data = objects[[i]][["nCount_RNA"]]) +
    geom_histogram(aes(x=nCount_RNA), binwidth = 500, fill = "#69b3a2", color = "#e9ecef") +
    ggtitle(paste0(unique(objects[[i]]$intended_treatment), " UMIs per cell"))
  p1 <- p1 + scale_x_continuous(breaks = scales::pretty_breaks(n = 20))
  plots_ncount[[i]] <- p1
  
  p2 <- ggplot(data = objects[[i]][["nFeature_RNA"]]) +
    geom_histogram(aes(x=nFeature_RNA), binwidth = 100, fill = "#69b3a2", color = "#e9ecef") +
    ggtitle(paste0(unique(objects[[i]]$intended_treatment), " genes per cell"))
  p2 <- p2 + scale_x_continuous(breaks = scales::pretty_breaks(n = 25))
  plots_nfeature[[i]] <- p2
  
  p3 <- ggplot(data = objects[[i]][["percent.mt"]]) + 
    geom_histogram(aes(x=percent.mt), binwidth = 1, fill = "#69b3a2", color = "#e9ecef") +
    ggtitle(paste0(unique(objects[[i]]$intended_treatment), " mitochondrial content in %"))
  p3 <- p3 + scale_x_continuous(breaks = scales::pretty_breaks(n = 20))
  plots_percent.mt[[i]] <- p3
  
  p4 <- ggplot(data = objects[[i]][["percent.ribo"]]) +
    geom_histogram(aes(x=percent.ribo), binwidth = 1, fill = "#69b3a2", color = "#e9ecef") +
    ggtitle(paste0(unique(objects[[i]]$intended_treatment), " ribosomal content in %"))
  p4 <- p4 + scale_x_continuous(breaks = scales::pretty_breaks(n = 20))
  plots_percent.ribo[[i]] <- p4
}

#Print the ncount plots to a single .pdf file and save
pdf("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/plots_ncount.pdf", width = 14)
for (i in 1:length(objects)) {
  print(plots_ncount[[i]])
}
dev.off() #saves the plot and makes R ready to create another .pdf file

#Print the cfeature (genes/cell) plots to a single .pdf file and save
pdf("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/plots_nfeature.pdf", width = 14)
for (i in 1:length(objects)) {
  print(plots_nfeature[[i]])
}
dev.off() #saves the plot and makes R ready to create another .pdf file

#Print the mitochondrial content plots to a single .pdf file and save
pdf("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/plots_percent.mt.pdf", width = 14)
for (i in 1:length(objects)) {
  print(plots_percent.mt[[i]])
} 
dev.off() #saves the plot and makes R ready to create another .pdf file

#Print the ribosomal content plots to a single .pdf file and save
pdf("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/plots_percent.ribo.pdf", width = 14)
for (i in 1:length(objects)) {
  print(plots_percent.ribo[[i]])
} 
dev.off() #saves the plot and makes R ready to create another .pdf file



## Remove doublets identified by doubletfinder (not sure if this should be done as cellranger already removes HTO doublets) ----
doubletcells <- readLines("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/qc/doubletfinder/doubletcells_identified_in_cellranger_data.txt")
doubletcells_cells <- doubletcells[doubletcells %in% colnames(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved)]

# cells_to_keep <- setdiff(colnames(seurat_all_filtered), doubletcells)
# seurat_all_filtered_singlets <- seurat_all_filtered[,cells_to_keep]

DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", cells.highlight = doubletcells) + ggtitle("Red cells are doublets identified using Doubletfinder")
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/proposed_doublets_UMAP.pdf")
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/proposed_doublets_UMAP.tiff")

seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$doubletStatus <- "Singlet"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$doubletStatus[doubletcells] <- "Doublet"

all_gems <- merge(GEM_objects[[1]], y = c(GEM_objects[[2]], 
                                          GEM_objects[[3]], 
                                          GEM_objects[[4]], 
                                          GEM_objects[[5]], 
                                          GEM_objects[[6]]))

doublets_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, doubletStatus == "Doublet"), c("nFeature_RNA", "nCount_RNA", "donor", "treatment"))
singlets_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, doubletStatus == "Singlet"), c("nFeature_RNA", "nCount_RNA", "donor", "treatment"))
doublets_data$group <- "Doublet"
singlets_data$group <- "Singlet"

doublets_data <- FetchData(all_gems)

doubsinglets_data <- rbind(singlets_data, doublets_data) %>% as_tibble()
colnames(doubsinglets_data) <- c("Genes/cell", "UMIs/cell", "Donor", "Treatment", "Doublet status")
head(doubsinglets_data)

(p1 <- ggplot(doubsinglets_data, aes(x = `Genes/cell`, fill = `Doublet status`)) +
    geom_density(alpha = 0.2) + 
    scale_fill_manual(values = c("blue", "red")) +
    theme_minimal() +
    xlim(0,9000) +
    ggtitle("Distribution of genes/cell - Proposed doublets (blue) vs. singlets (red)"))

(p2 <- ggplot(doubsinglets_data, aes(x = `UMIs/cell`, fill = `Doublet status`)) +
    geom_density(alpha = 0.2) + 
    scale_fill_manual(values = c("blue", "red")) +
    theme_minimal() +
    xlim(0,70000) +
    ggtitle("Distribution of UMIs/cell - Proposed doublets (blue) vs. singlets (red)"))

p3 <- ggplot(doubsinglets_data, aes(x = `Genes/cell`, fill = `Doublet status`)) +
  geom_density(alpha = 0.2) + 
  scale_fill_manual(values = c("blue", "red")) +
  theme_minimal() +
  ggtitle("Distribution of genes/cell - Proposed doublets (blue) vs. singlets (red)") +
  facet_wrap(~ `Treatment`)

p4 <- ggplot(doubsinglets_data, aes(x = `UMIs/cell`, fill = `Doublet status`)) +
  geom_density(alpha = 0.2) + 
  scale_fill_manual(values = c("blue", "red")) +
  theme_minimal() +
  ggtitle("Distribution of UMIs/cell - Proposed doublets (blue) vs. singlets (red)") +
  facet_wrap(~ `Treatment`)

ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/doubletFinder/Distribution_of_genes_per_cell_doublets_vs_singlets.pdf", plot = p1, height = 4, width = 6)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/doubletFinder/Distribution_of_UMIs_per_cell_doublets_vs_singlets.pdf", plot = p2, height = 4, width = 6)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_genes_per_cell_doublets_vs_singlets_treatment.pdf", plot = p3)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_UMIs_per_cell_doublets_vs_singlets_treatment.pdf", plot = p4)

ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_genes_per_cell_doublets_vs_singlets_donor.tiff", plot = p1)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_UMIs_per_cell_doublets_vs_singlets_donor.tiff", plot = p2)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_genes_per_cell_doublets_vs_singlets_treatment.tiff", plot = p3)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/qc/Distribution_of_UMIs_per_cell_doublets_vs_singlets_treatment.tiff", plot = p4)


#Split and rejoin layers like this:
#seurat_all[["RNA"]] <- JoinLayers(seurat_all[["RNA"]], assay = "RNA") #to split layers and maintain v5 object architecture, use [["assay]] after every objection mention, and include "assay = "assay"" as one of the parameters
#seurat_all[["RNA"]] <- split(seurat_all[["RNA"]], assay = "RNA", f = seurat_all$intended_treatment) #to split layers and maintain v5 object architecture, use [["assay]] after every objection mention, and include "assay = "assay"" as one of the parameters

### normalization, PCA, integration ----
## NormalizeData, FindVariableFeatures, ScaleData, RunPCA ----
seurat_control_virus <- NormalizeData(seurat_control_virus)
seurat_control_virus <- FindVariableFeatures(seurat_control_virus)
seurat_control_virus <- ScaleData(seurat_control_virus)
seurat_control_virus <- RunPCA(seurat_control_virus)
seurat_control_virus <- FindNeighbors(seurat_control_virus, dims = 1:dims, reduction = "pca")
seurat_control_virus <- FindClusters(seurat_control_virus, algorithm = 4, method = "igraph", cluster.name = "unintegrated.clusters")
seurat_control_virus <- RunUMAP(seurat_control_virus, dims = 1:dims, reduction = "pca")

seurat_all_filtered <- NormalizeData(seurat_all_filtered)
seurat_all_filtered <- FindVariableFeatures(seurat_all_filtered)
seurat_all_filtered <- ScaleData(seurat_all_filtered)


DimPlot(seurat_control_virus, group.by = "treatment", reduction = "umap.harmony")
FeaturePlot(seurat_control_virus, features = "percent.viral", min.cutoff = "q10", max.cutoff = "q99", reduction = "umap.harmony", pt.size = 1, order = T)
alldonors_onlyvirus <- subset(seurat_control_virus, subset = percent.viral > 0)
unique(alldonors_onlyvirus@meta.data$HTO_maxID) #get entries of the meta.data table requested (here treatment)

#The different integration methods specified in seurats vignette https://satijalab.org/seurat/articles/seurat5_integration#perform-streamlined-one-line-integrative-analysis
#Harmony
seurat_control_virus <- IntegrateLayers(seurat_control_virus, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose = F)
seurat_control_virus <- FindNeighbors(seurat_control_virus, reduction = "harmony", dims = 1:dims)
seurat_control_virus <- FindClusters(seurat_control_virus, algorithm = 4, method = "igraph", cluster.name = "harmony.clusters")
seurat_control_virus <- RunUMAP(seurat_control_virus, reduction = "harmony", dims = 1:dims, reduction.name = "umap.harmony")

#RPCA
seurat_control_virus <- IntegrateLayers(seurat_control_virus, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca", verbose = F)
seurat_control_virus <- FindNeighbors(seurat_control_virus, reduction = "integrated.rpca", dims = 1:dims)
seurat_control_virus <- FindClusters(seurat_control_virus, algorithm = 4, method = "igraph", cluster.name = "rpca.clusters")
seurat_control_virus <- RunUMAP(seurat_control_virus, reduction = "integrated.rpca", dims = 1:dims, reduction.name = "umap.rpca")

#CCA
seurat_control_virus <- IntegrateLayers(seurat_control_virus, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca", verbose = F)
seurat_control_virus <- FindNeighbors(seurat_control_virus, reduction = "integrated.cca", dims = 1:dims)
seurat_control_virus <- FindClusters(seurat_control_virus, algorithm = 4, method = "igraph", cluster.name = "cca.clusters")
seurat_control_virus <- RunUMAP(seurat_control_virus, reduction = "integrated.cca", dims = 1:dims, reduction.name = "umap.cca")

#MNN (doesn't work?)
seurat_control_virus <- IntegrateLayers(seurat_control_virus, method = FastMNNIntegration, orig.reduction = "pca", new.reduction = "integrated.mnn", verbose = F)
seurat_control_virus <- FindNeighbors(seurat_control_virus, reduction = "integrated.mnn", dims = 1:dims)
seurat_control_virus <- FindClusters(seurat_control_virus, algorithm = 4, method = "igraph", cluster.name = "mnn.clusters")
seurat_control_virus <- RunUMAP(seurat_control_virus, reduction = "integrated.mnn", dims = 1:dims, reduction.name = "umap.mnn")

# SCTransformation and harmony integration with joined RNA-assay layers USE FOR CODE FOR SCIENCE SIGNALLING RESUBMISSION ----
seurat_all_filtered[["RNA"]] <- JoinLayers(seurat_all_filtered[["RNA"]], assay = "RNA") #Join layers since this is recommended by the harmony documentation
seurat_all_filtered <- SCTransform(seurat_all_filtered, vars.to.regress = c("percent.mt", "percent.viral"), method = "poisson", variable.features.n = 5000, return.only.var.genes = FALSE) #Regress mitochondrial and viral content
variable_features <- VariableFeatures(seurat_all_filtered)
variable_features_viralgenesomitted <- variable_features[!grepl("FLUAV", variable_features)] #Remove viral features from variable features so they don't influence PCA & UMAP
seurat_all_filtered <- RunPCA(seurat_all_filtered, features = variable_features_viralgenesomitted)
pct <- seurat_all_filtered[["pca"]]@stdev / sum(seurat_all_filtered[["pca"]]@stdev) * 100 #Find PCs where 90% of variance is explained, or where the change in variance from one PC to the next is 0.1% or less
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
min.pc <- min(co1, co2)
seurat_all_filtered <- RunUMAP(seurat_all_filtered, dims = 1:min.pc)
seurat_all_filtered <- FindNeighbors(seurat_all_filtered, dims = 1:min.pc)
seurat_all_filtered <- FindClusters(seurat_all_filtered, method = "igraph", algorithm = 4, cluster.name = "clusters.unintegrated") #Unintegrated clusters
seurat_all_filtered <- RunHarmony(seurat_all_filtered, group.by.vars = c("donor"), 
                                  reduction = "pca", assay.use = "SCT", reduction.save = "harmony_donor", kmeans_init_nstart=20, kmeans_init_iter_max=5000,
                                  ncores = 8, plot_convergence = T, lambda = NULL) #Integrate datasets by donor
pct <- seurat_all_filtered[["harmony_donor"]]@stdev / sum(seurat_all_filtered[["harmony_donor"]]@stdev) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
min.pc.harmony <- min(co1, co2)
seurat_all_filtered <- RunUMAP(seurat_all_filtered, reduction = "harmony_donor", dims = 1:min.pc, reduction.name = "umap.harmony_donor") #Use same dims as before integration
seurat_all_filtered <- FindNeighbors(seurat_all_filtered, reduction = "harmony_donor", dims = 1:min.pc)
seurat_all_filtered <- FindClusters(seurat_all_filtered, method = "igraph", algorithm = 4, cluster.name = "clusters.harmony_donor", resolution = 0.6)

DimPlot(seurat_all_filtered, reduction = "umap", group.by = "treatment")
DimPlot(seurat_all_filtered, reduction = "umap.harmony_donor", group.by = "treatment")

DimPlot(seurat_all_filtered, reduction = "umap", group.by = "donor")
DimPlot(seurat_all_filtered, reduction = "umap.harmony_donor", group.by = "donor")

# Remove IFN/untreated cells that have IAV transcripts in them ----
#Find cells in IFNL1/IFNA2/untreated treatment group with 1 or more transcripts in one of the viral genes. These counts appear after SCTransform, bugged?? Remove since they cannot have occured during tissue culture & stim
viral_genes <- grep("^FLUAV", rownames(seurat_all_filtered_viralgenesomitted), value = T)
length(viral_genes)
IAV_pos_IFN_CTRL_cells <- FetchData(seurat_all_filtered_viralgenesomitted, vars = c("treatment", viral_genes[1], viral_genes[2], viral_genes[3], viral_genes[4], viral_genes[5], viral_genes[6], viral_genes[7], viral_genes[8], viral_genes[9], viral_genes[10]), 
                                    assay = "RNA", layer = "counts")
IAV_pos_IFN_CTRL_cells <- IAV_pos_IFN_CTRL_cells[IAV_pos_IFN_CTRL_cells$treatment %in% c("IFNL1", "control", "IFNA2"),]
IAV_pos_IFN_CTRL_cells_pos <- IAV_pos_IFN_CTRL_cells[which(rowSums(IAV_pos_IFN_CTRL_cells[,-1]) > 0),]

#Where are they IAV positive IFNL1 cells in the UMAP?
DimPlot(seurat_all_filtered_viralgenesomitted, reduction = "umap.harmony_donor", cells.highlight = rownames(IAV_pos_IFN_CTRL_cells_pos))

#Remove the cells
cells_to_remove <- rownames(IAV_pos_IFN_CTRL_cells_pos)
cells_to_keep <- setdiff(Cells(seurat_all_filtered_viralgenesomitted), cells_to_remove)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- seurat_all_filtered_viralgenesomitted_control_IFN[,cells_to_keep]

#Calculation of new PCA & UMAP after removal of these cells
variable_features <- VariableFeatures(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved)
variable_features_viralgenesomitted <- variable_features[!grepl("FLUAV", variable_features)]
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- RunPCA(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = variable_features_viralgenesomitted)
pct <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved[["pca"]]@stdev / sum(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
min.pc <- min(co1, co2)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- RunUMAP(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, dims = 1:min.pc)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- FindNeighbors(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, dims = 1:min.pc)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- FindClusters(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, method = "igraph", algorithm = 4, cluster.name = "clusters.unintegrated")
# UMAP, clustering, harmony, new UMAP with integration, new clustering after integration:
# Harmony only donor
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- RunHarmony(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, group.by.vars = c("donor"), 
                                                                     reduction = "pca", assay.use = "SCT", reduction.save = "harmony_donor", kmeans_init_nstart=20, kmeans_init_iter_max=5000,
                                                                     ncores = 8, plot_convergence = T, lambda = NULL)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- RunUMAP(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "harmony_donor", dims = 1:min.pc, reduction.name = "umap.harmony_donor", n.components = 3L)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- FindNeighbors(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "harmony_donor", dims = 1:min.pc)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- FindClusters(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, method = "igraph", resolution = 0.6, algorithm = 4, cluster.name = "clusters.harmony_donor")
DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "treatment")

# Cell type stuff ----
### Annotate cell types using SingleR ### - https://bioconductor.org/packages/devel/bioc/vignettes/SingleR/inst/doc/SingleR.html
library("celldex")
library("SingleR")
#Load reference dataset
hpca.se <- celldex::HumanPrimaryCellAtlasData()
hpca.se

#Use reference data to annotate cells in seurat_object_all using SingleR
controlcells <- subset(seurat_all_filtered_joined, subset = treatment == "control")
expression_matrix <- controlcells@assays$SCT@counts
#Main labels
pred.hesc.main <- SingleR(test = expression_matrix, ref = hpca.se,
                          labels = hpca.se$label.main)
#Fine labels
pred.hesc.fine <- SingleR(test = expression_matrix, ref = hpca.se,
                          labels = hpca.se$label.fine)

#Add annotations to seurat object
controlcells[["SingleR.labels"]] <- pred.hesc.main$labels
controlcells[["SingleR.labels.fine"]] <- pred.hesc.fine$labels

#Markers of monocytes, AMs and various AM stages of development from 10.1016/j.immuni.2020.12.003 (Tim Willinger)
markergenes_CD14posCD16neg_monocytes <- c("S100A2","S100A8","S100A9","VCAN","LYZ","FOS","CD14","SRGN","MT-CO3","DUSP1","FCN1","ZFP36","RPL34","SLC2A3","RPL39","CD44","MNDA","NEAT1",
                                          "FOSB","JUND","CD36","KLF6","NAMPT","LGALS1","RGS2","IER2","AP1S2","RPS13","H3F3A","MCL1")
markergenes_CD14loCD16_monocytes <- c("FCGR3A","LST1","AIF1","CD52","FCN1","RPS19","RP11-290F20.3","CFD","CTSS","MT2A","FCER1G","NAP1L1","RPS9","IFITM2","MS4A7","TMEM176B","APOBEC3A","CARD16","COTL1","C1orf162","GMFG",
                                      "AMICA1","VAMP5","PILRA","RNASET2","CLEC12A","HCK","GSTK1","CASP1","BID")
markergenes_oxphos_monocytes <- c("MALAT1","NEAT1","MT-CO3","CRIP1","MT-CO1","MT-ND3","JUND","FOS","S100A4","MT-CO2","MT-ND4","KLF6","MT-ATP6","ZFP36","DUSP1","MT-CYB","SGK1","CD44",
                                  "MT-ND5","C4orf48","COTL1","CLEC7A","MT-ND2","DAZAP2","ACTR2","CMTM6","LCP1","ZEB2","UCP2")
markergenes_CD14HLADR_monocytes <- c("MS4A6A","CST3","HLA-DRA","HLA-DPB1","CRIP1","HLA-DPA1","HLA-DRB1","S100A10","LGALS2","HLA-DQB1","CD69","LPAR6","LMNA","HLA-DQA1","CPVL",
                                     "HLA-DMA","MEF2C","YWHAH","HLA-DMB","NDUFA12")
markergenes_CTNNB1_monocytes <- c("C1orf56","CDC42SE1","FGD2","HNRNPH1","CTNNB1","APOBEC3C","MDM4","ATP1B1","RASGEF1B","SET","CDC42","PPP3CA","WTAP","PPP1CB","GOLIM4","TRA2A","ARPC4",
                                  "EIF5A","YWHAE","STK17B","ARF6","CAPZA1","CYBB")
markergenes_AM <- c("APOC1","APOE","SNX10","RP11-701P16.5","CCL2","INHBA","CTSD","C19orf59","CCL8","ALOX5AP","C15orf48","SOD2","GPNMB","CTSL","IFI6","ACP5","CLEC4E","CD63","HEXB",
                    "PLA2G7","BHLHE41","GCHFR","OLR1","ATP6V1F","PLIN2","TMEM38B","BCL2A1","CCL3","FTH1","ASAH1")
markergenes_murine_interstitial_macrophages <- c("CXCL10","CCL4","CXCL11","CCL8","CCL3","C15orf48","CCL2","ISG15","CCL3L3","ISG20","DEFB1","IDO1","IFITM1","GBP1","SOD2","IL4I1","IFITM3","NINJ1",
                                                 "BCL2A1","RP11-701P16.5","IFIT3","FTH1","APOBEC3A","IFI6","OLR1","NFKBIA","PLEK","FAM26F","IL8","CTSL")
# markergenes_ribo_macrophages <- c("RPS23", "RPS24", "RPS27", "RPS35", "UBB", "CEBPB", "CBX7")
markergenes_complement_macrophages <- c("C1QB","C1QA","C1QC","FTL","FCGR3A","IFI27","HSPB1","CTSC","FABP5","NAP1L1","FTH1","MS4A7","PRDX1","LIPA","CTSS",
                                        "CSTB","TMEM176B","ACP5","ABI3","CLECL1","FAM26F","PILRA","LY96","VAMP5","CD68","JUN","HLA-DPA1","CXCL16","HLA-DQA2","TMEM176A")
# markergenes_early_AMs <- c("IL7R", "INHBA", "GPNMB")
# markergenes_late_AMs <- c("APOC1", "APOE", "INHBA")
markergenes_cDC <- c("CCL22","CCR7","EBI3","CCL19","FSCN1","LAMP3","CCL17","LAD1","HMSD","LIMCH1","IL32","RP11-215G15.5","GPR157","RP1-28O10.1","CD200","BASP1","SLCO5A1",
                     "TRIP10","MIR155HG","NUB1","TBC1D4","LINC00158","DUSP4","CD70","IDO1","LY75","NAA25","FAM60A","BIRC3","MGLL")
markergenes_cDC2 <- c("FCER1A","PPP1R14A","C12orf75","S100B","PKIB","ALOX5AP","CD1C","HLA-DQA1","MKI67","SLC38A1","CD74","STMN1","HLA-DPB1","TCEA3","PON2",
                      "RP11-404O13.5","SCN9A","CD1E","NDRG2","HLA-DQB1","HLA-DPA1","CLEC10A","TOP2A","IL1R2","TCTN3","DNAJC9","MCUR1","RPSA","TUBA1B","CENPF")
#Fibroblast marker genes from https://doi.org/10.1038/s41467-020-17740-1
fibroblast_markers <- c("NAV1",	"DPT",	"HSD11B1",	"CD34",	
                        "CELF2",	"GSN",	
                        "SLC43A3",	"S100A16",	
                        "S100A10",	"OLFML3",	"LPAR1",	
                        "HTRA3",	"UGDH",	"PDGFRA",	
                        "MGST1",	"LSP1",	
                        "MMP2",	"LOXL1",	
                        "PCOLCE2",	"BICC1",	
                        "GFPT2",	"ADAMTS2",	"MFAP4",	
                        "SERPINF1",	"COL1A1",	
                        "RNASE4",	"IGFBP6",	"HEG1",	"C3",
                        "PDGFRA", "PDGFRB", "COL1A1", 
                        "LOXL1", "ACTA2", "RGS5", 
                        "CSPG4", "ACTA2", "CD34")
fibroblast_markers_list <- list(fibroblast_markers)
seurat_all_filtered <- AddModuleScore(object = seurat_all_filtered,
                                      features = fibroblast_markers_list,
                                      name = "fibroblast_markers",
                                      seed = 12345)
fibroblast_markers_GPT <- c("COL1A1", "PDGFRA", "ACTA2", "FAP")
epithelial_markers_GPT <- c("EPCAM", "KRT8", "KRT18", "CDH1", "MUC1")


(p1 <- FeaturePlot(seurat_all_filtered, features = fibroblast_markers_GPT, min.cutoff = "q10", max.cutoff = "95", reduction = "umap.harmony", order = T))
(p2 <- FeaturePlot(seurat_all_filtered, features = epithelial_markers_GPT, min.cutoff = "q10", max.cutoff = "95", reduction = "umap.harmony", order = T))
(p3 <- VlnPlot(seurat_all_filtered, features = fibroblast_markers_GPT, group.by = "clusters.harmony"))
(p4 <- VlnPlot(seurat_all_filtered, features = epithelial_markers_GPT, group.by = "clusters.harmony"))

(p1 <- FeaturePlot(seurat_all_filtered, features = fibroblast_markers, reduction = "umap.harmony", order = T))
(p2 <- FeaturePlot(seurat_all_filtered, features = c("PLSCR2", "CCL8", "MMP9"), reduction = "umap.harmony"))

FeaturePlot(seurat_all_filtered, features = c("percent.viral"), reduction = "umap.harmony", order = T, split.by = "donor")
FeaturePlot(seurat_all_filtered, features = c("PRKY"), reduction = "umap.harmony", order = T, split.by = "donor")

ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/cell_type/fibroblast_markers_GPT.pdf", p1, height = 15)
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/cell_type/epithelial_markers_GPT.pdf", p2, height = 15)
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/cell_type/fibroblast_markers_GPT_vlnplot.pdf", p3, height = 7)
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/cell_type/epithelial_markers_GPT_vlnplot.pdf", p4, height = 7)


#List of marker gene vectors 
markers <- list(markergenes_CD14posCD16neg_monocytes = markergenes_CD14posCD16neg_monocytes, 
                markergenes_CD14loCD16_monocytes = markergenes_CD14loCD16_monocytes,
                markergenes_oxphos_monocytes = markergenes_oxphos_monocytes,
                markergenes_CD14HLADR_monocytes = markergenes_CD14HLADR_monocytes,
                markergenes_CTNNB1_monocytes = markergenes_CTNNB1_monocytes,
                markergenes_AM = markergenes_AM,
                markergenes_murine_interstitial_macrophages = markergenes_murine_interstitial_macrophages,
                markergenes_complement_macrophages = markergenes_complement_macrophages,
                markergenes_cDC = markergenes_cDC,
                markergenes_cDC2 = markergenes_cDC2)

# Add module scores to seurat object
seurat_all_filtered <- AddModuleScore(object = seurat_all_filtered,
                                      features = markers,
                                      name = "group",
                                      seed = 12345)

#Rename module scores to the names provided in markers
for (i in 1:length(markers)) {
  seurat_all_filtered[[paste0(names(markers[i]))]] <- seurat_all_filtered[[paste0("group",i)]]
  seurat_all_filtered[[paste0("group",i)]] <- NULL
} 

allobjects <- ls()
markers <- grep(c("markergenes_"), allobjects, value = TRUE)
for (i in 1:length(markers)) {
  score_name <- paste0(sub("markergenes_", "", markers), "_score")[[i]]
  genes <- get(markers[[i]])
  seurat_all_filtered <- AddModuleScore(object = seurat_all_filtered,
                                        features = list(genes),
                                        name = score_name,
                                        seed = 12345)
}

for (i in 1:length(markers)) {
  print(i)
  print(names(markers[i]))
  assign(paste0("heatmap_",names(markers[i])), 
         DoHeatmap(seurat_all_filtered, features = markers[[i]], group.by = "clusters.harmony"))
}

ggsave2("/faststorage/project/am_single_cell_seq/slet11.pdf", heatmap_markergenes_oxphos_monocytes)


#print cell-type plots
for (i in 1:length(markers)) {
  print(i)
  print(names(markers[i]))
  assign(paste0("plot_",names(markers[i])), 
         FeaturePlot(subset(seurat_all_filtered, subset = treatment =="control"), features = paste0(names(markers[i])), order = T, reduction = "umap.harmony", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1))
}

#save plots
allobjects <- ls()
plots <- grep(c("plot_"), allobjects, value = TRUE)
for (i in 1:length(plots)) {
  ggsave2(filename = paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cell_type_markers/tim_willinger_markers/",names(markers[i]),".pdf"),get(plots[i]))
}

(FeaturePlot(subset(seurat_all_filtered, subset = treatment =="control"), split.by = "donor", features = markergenes_CD14HLADR_monocytes, order = T, slot = "counts", reduction = "umap.harmony"))
(FeaturePlot(subset(seurat_all_filtered, subset = treatment =="control"), features = paste0(names(markers[1])), order = T, reduction = "umap.harmony", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1))
ggsave2("/faststorage/project/am_single_cell_seq/plots/test.pdf", p1, height = 20)


#Marker genes from other sources
AM_markers <- c("FABP4", "MARCO", "PPARG", "CYP27A1")
Tcell_markers <- c("CD3E", "CD3D","CD40LG")
Alveolar_EC2_markers <- c("WFTPA1", "SFTPC", "SFTPA2", "SFTPD", "ROS1", "LAMP3", "AGTR2", "ALPL")
Alveolar_EC1_markers <- c("EMP2", "PLXNA1")
NKcell_markers <- c("NKG7", "PRF1", "GNLY","SPON2")
dendriticell_markers <- c("PKIB","CLEC10A","CD1E","LAD1")
cilliatedcells_markers <- c("SERPINF1", "C9orf24")
monocyte_markers <- c("FCN1","SPP1")

found_markers <- c("FABP4", "MARCO", "PPARG", "CYP27A1", "CD3E", "CD3D","CD40LG", "SPP1")

FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = AM_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts", reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = Tcell_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts", reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = Alveolar_EC1_markers,  min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts", reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = Alveolar_EC2_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = NKcell_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = dendriticell_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = cilliatedcells_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = monocyte_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")
FeaturePlot(subset(seurat_all_filtered_joined, subset = treatment =="control"), features = found_markers, min.cutoff = "q10", max.cutoff = "q95", order = T, slot = "counts" , reduction = "umap.harmony")

# Dotplot with genes from PMC9533769 (Aegerter, Lambrecht & Jakubzick - Immunity review 2022)
AM_genes <- c("FABP4", "MARCO", "PPARG", "SERPING1", "APOC1", "CD52", "PCOLCE2", "INHBA", "MME", "CES1", "GPD1", "CFD", "RBP4", "ITIH5", "SCD")
IM1_genes <- c("LGMN", "MARCKS", "FOLR2", "SELENOP", "F13A1")
IM2_genes <- c("LGMN", "MARCKS", "PLA2G7", "MMP9", "HAMP")
recMacs_genes <- c("S100A8", "FN1", "VCAN", "RNASE1", "FCN1", "EMP1", "CD14")
cDC1_genes <- c("CLEC9A", "CADM1", "BTLA", "IDO1", "DNASE1L3", "CCND1", "S100B", "LGALS2")
cDC2_genes <- c("CD1C", "CD1E", "CLEC10A", "FCGR2B", "CCL17", "PKIB", "LGALS2", "BIRC3")
# scRNA_genes <- c("CD1C", "CLEC10A", "CD300E", "FCER1G", "FCGR2A", "F13A1", "CD36", "CD163", "CD14")
pDCs_genes <- c("GZMB", "MZB1", "CLIC3", "SPIB", "TCF4")
IM_general_genes <- c("LGMN", "MARCKS", "FOLR2", "SELENOP", "F13A1", "PLA2G7", "MMP9", "HAMP")

Aegerter_Lambrecht_2022 <- list(AM_genes = AM_genes, IM1_genes = IM1_genes, IM2_genes = IM2_genes, recMacs_genes = recMacs_genes, cDC1_genes = cDC1_genes, cDC2_genes = cDC2_genes, pDCs_genes = pDCs_genes, IM_general_genes = IM_general_genes)

seurat_all_filtered_viralgenesomitted_IAVposIFNremoved <- AddModuleScore(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = Aegerter_Lambrecht_2022, name = "Aegerter_Lambrecht_2022_")

merged <- AddModuleScore(merged, features = Aegerter_Lambrecht_2022, name = "Aegerter_Lambrecht_2022_", slot = "data", assay = "SCT")

FeaturePlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2022_1", 
                                                                                                                   "Aegerter_Lambrecht_2022_2", 
                                                                                                                   "Aegerter_Lambrecht_2022_3", 
                                                                                                                   "Aegerter_Lambrecht_2022_4", 
                                                                                                                   "Aegerter_Lambrecht_2022_5", 
                                                                                                                   "Aegerter_Lambrecht_2022_6",
                                                                                                                   "Aegerter_Lambrecht_2022_7"), label = T, min.cutoff = "q10", pt.size = 1, order = T) #| DimPlot(merged, reduction = "umap.harmony_donor", label = T)

FeaturePlot(merged, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2022_3", 
                                                                   "Aegerter_Lambrecht_2022_5"), blend = T)

# Get column names for the module scores
score_cols <- c("Aegerter_Lambrecht_2022_1", "Aegerter_Lambrecht_2022_2", "Aegerter_Lambrecht_2022_3",  "Aegerter_Lambrecht_2022_4", 
                "Aegerter_Lambrecht_2022_5",  "Aegerter_Lambrecht_2022_6",  "Aegerter_Lambrecht_2022_7")

# Assign label based on which score is highest
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$predicted_celltype <- apply(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data[, score_cols], 1, function(x) {
  score_cols[which.max(x)]
})
table(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$predicted_celltype)
table(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$majority_voting_Human_Lung_Atlas)

# Rename the labels to meaningful names
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$predicted_celltype <- plyr::revalue(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$predicted_celltype, c(
  "Aegerter_Lambrecht_2022_1" = "Alveolar macrophage",
  "Aegerter_Lambrecht_2022_2" = "Interstitial macrophage subtype 1",
  "Aegerter_Lambrecht_2022_3" = "Interstitial macrophage subtype 2",
  "Aegerter_Lambrecht_2022_4" = "Recruited macrophages",
  "Aegerter_Lambrecht_2022_5" = "Conventional type 1 DC",
  "Aegerter_Lambrecht_2022_6" = "Conventional type 2 DC",
  "Aegerter_Lambrecht_2022_7" = "Plasmacytoid dendritic cells"
))

(control_cells_clusters_plot <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "clusters.harmony_donor", label = T, pt.size = 1, label.size = 8, shuffle = T))
(predicted_celltype_plot <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "predicted_celltype", pt.size = 1, shuffle = T))
(AM_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_1"), pt.size = 1) + ggtitle("Alveolar macrophages"))
(IM1_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_2"), pt.size = 1) + ggtitle("Interstitial macrophages subtype 1"))
(IM2_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_3"), pt.size = 1) + ggtitle("Interstitial macrophages subtype 2"))
(recMacs_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_4"), pt.size = 1) + ggtitle("Recruited macrophages"))
(cDC1_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_5"), pt.size = 1) + ggtitle("Conventional type 1 DC"))
(cDC2_genes_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_6"), pt.size = 1) + ggtitle("Conventional type 2 DC"))
(pDC_genes_plot <- FeaturePlot_scCustom(merged, reduction = "umap.harmony_donor", na_cutoff = 0, features = c("Aegerter_Lambrecht_2020_7"), pt.size = 1) + ggtitle("Plasmacytoid dendritic cells"))
(FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("FUT4"), pt.size = 1))
DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", split.by = "majority_voting_Human_Lung_Atlas")

(plots_to_save <- grep("plot$", ls(), value = T))
for (i in plots_to_save) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/all_donors/control_cells/scCustom/",i,".pdf"), get(i), height = 8, width = 8)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/all_donors/control_cells/scCustom/",i,".tiff"), get(i), height = 8, width = 8, dpi = 600, compression = "lzw")
}
write_csv2(x = table(merged$predicted_celltype) %>% data.frame(), file = "/faststorage/project/am_single_cell_seq/plots/all_donors/control_cells/cell_counts_highest_module_expression.csv")

ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/all_donors/control_cells/predicted_celltype_plot.pdf"), predicted_celltype_plot, height = 8, width = 12)
ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/all_donors/control_cells/predicted_celltype_plot.tiff"), predicted_celltype_plot, height = 8, width = 12, dpi = 600, compression = "lzw")

FeaturePlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("IFI27", "APOC2"), max.cutoff = "q95", min.cutoff = "q10")

FeaturePlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = c("Aegerter_Lambrecht_2020_1", 
                                                                                                                   "Aegerter_Lambrecht_2020_2", 
                                                                                                                   "Aegerter_Lambrecht_2020_3", 
                                                                                                                   "Aegerter_Lambrecht_2020_4", 
                                                                                                                   "Aegerter_Lambrecht_2020_5", 
                                                                                                                   "Aegerter_Lambrecht_2020_6", 
                                                                                                                   "Aegerter_Lambrecht_2020_7",
                                                                                                                   "Aegerter_Lambrecht_2020_8"), min.cutoff = "q10")

# ChooseR clustering (https://github.com/rbpatt2019/chooseR) ----
#Helper functions
find_clusters <- function(
    obj,
    reduction = "pca",
    npcs = 100,
    assay = "SCT",
    features = NULL,
    resolution = 0.8,
    verbose = FALSE) {
  obj <- Seurat::FindNeighbors(
    obj,
    reduction = reduction,
    dims = 1:npcs,
    assay = assay,    ###changed from original repository
    features = features,
    verbose = verbose,
    #graph.name = paste(reduction, assay, sep = ".")   ###renaming graph name causes instability, modified from original version
  )
  obj <- Seurat::FindClusters(
    obj,
    resolution = resolution,
    algorithm = 4,
    method = "igraph",
    #graph.name = paste(reduction, assay, sep = "."),  ###renaming graph name causes instability, modified from original version
    verbose = verbose, 
    random.seed = 12345
  )
  return(obj)
  gc()
}

n_samples <- function(
    n,
    input,
    size = 0.8,
    replace = FALSE,
    simplify = FALSE) {
  splits <- replicate(
    n,
    sample(
      input,
      as.integer(length(input) * size),
      replace = replace
    ),
    simplify = simplify
  )
}

multiple_cluster <- function(
    obj,
    n = 100,
    size = 0.8,
    npcs = 100,
    res = 1.2,
    reduction = "pca",
    assay = "SCT") {
  
  # Initialise tibble for data
  clusters <- dplyr::as_tibble(Seurat::Cells(obj), .name_repair = "minimal")
  clusters <- dplyr::rename(clusters, "cell" = value)
  
  # Get samples
  samples <- n_samples(n, Seurat::Cells(obj), size = size)
  
  # Repeated clusters
  j <- 1
  for (idx in samples) {
    message(paste0("\tClustering ", j, "..."))
    small_obj <- obj[, idx]
    small_obj <- find_clusters(
      small_obj,
      reduction = reduction,
      npcs = npcs,
      resolution = res,
      assay = assay
    )
    clusters <- dplyr::left_join(
      clusters,
      dplyr::as_tibble(Seurat::Idents(small_obj), rownames = "cell"),
      by = "cell"
    )
    j <- j + 1
  }
  return(clusters)
}

find_matches <- function(col, df) {
  mtchs <- outer(df[[col]], df[[col]], "==")
  # Records drops as imaginary, mtchs as 1, not mtchs as 0
  mtchs[is.na(mtchs)] <- 1i
  return(mtchs)
}

percent_match <- function(x, n = 100) {
  return(Re(x) / (n - Im(x)))
}

group_scores <- function(tbl, clusters) {
  colnames(tbl) <- clusters
  data <- tbl %>%
    tibble::add_column("cell_1" = clusters, .name_repair = "minimal") %>%
    tidyr::pivot_longer(-cell_1, names_to = "cell_2", values_to = "percent") %>%
    dplyr::group_by(cell_1, cell_2) %>%
    dplyr::summarise("avg_percent" = mean(percent)) %>%
    dplyr::ungroup()
  return(data)
}

group_sil <- function(sil, res) {
  sil <- tibble::as_tibble(sil[, ]) %>%
    dplyr::group_by(cluster) %>%
    dplyr::summarise("avg_sil" = mean(sil_width)) %>%
    tibble::add_column("res" = res)
  return(sil)
}

boot_median <- function(x, interval = 0.95, R = 25000, type = "bca") {
  # Define median to take data and indices for use with boot::
  med <- function(data, indices) {
    resample <- data[indices]
    return(median(resample))
  }
  
  # Calculate intervals
  boot_data <- boot::boot(data = x, statistic = med, R = R)
  boot_ci <- boot::boot.ci(boot_data, conf = interval, type = type)
  
  # Extract desired statistics
  ci <- list(
    low_med = boot_ci$bca[4],
    med = boot_ci$t0,
    high_med = boot_ci$bca[5]
  )
  return(ci)
}

calculate_silhouette_in_chunks <- function(clusters, dmatrix, chunk_size = 10000) {
  # Convert clusters to numeric vector
  cluster_numeric <- as.numeric(as.character(unlist(clusters)))
  
  # Initialize a list to store partial silhouette results
  sil_results <- vector("list", length = ceiling(length(cluster_numeric) / chunk_size))
  
  # Process in chunks
  for (i in seq_along(sil_results)) {
    start_idx <- (i - 1) * chunk_size + 1
    end_idx <- min(i * chunk_size, length(cluster_numeric))
    sil_results[[i]] <- cluster::silhouette(
      x = cluster_numeric[start_idx:end_idx],
      dmatrix = dmatrix[start_idx:end_idx, start_idx:end_idx]
    )
  }
  
  # Combine the results
  combined_sil <- do.call(rbind, sil_results)
  return(combined_sil)
}

group_scores_clusterwise <- function(tbl, clusters) {
  colnames(tbl) <- clusters
  unique_clusters <- order(names(table(colnames(tbl))))
  results <- vector("list", length(unique_clusters))
  for (i in unique_clusters) {
    message(paste0("calculating for cluster ", i, "..."))
    data <- tbl %>% 
      tibble::add_column("cell_1" = clusters, .name_repair = "minimal") %>% 
      subset(subset = cell_1 == paste0(i)) %>% 
      tidyr::pivot_longer(-cell_1, names_to = "cell_2", values_to = "percent") %>%
      dplyr::group_by(cell_1, cell_2) %>%
      dplyr::summarise("avg_percent" = mean(percent)) %>%
      dplyr::ungroup()
    results[[i]] <- data
  }
  combined_results <- dplyr::bind_rows(results)
  return(combined_results)
}

# Run pipeline (https://github.com/rbpatt2019/chooseR) ----
obj <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved
npcs <- min.pc.harmony
resolutions <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1, 1.2, 1.4)
assay <- "SCT"
reduction <- "harmony_donor"
results_path <- "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/ChooseR/viral_genes_omitted_noIAVinIFNcells/harmony_donor/"

# Run pipeline  
for (res in resolutions) {
  message(paste0("Clustering ", res, "..."))
  message("\tFinding ground truth...")
  
  # "Truths" will be stored at glue::glue("{reduction}.{assay}_res.{res}")
  obj <- find_clusters(
    obj,
    reduction = reduction,
    assay = assay,
    npcs = npcs,   ###change made from original github repository 
    resolution = res
  )
  clusters <- obj[[glue::glue("{assay}_snn_res.{res}")]]   ###updated to use standard naming of graphs, which is stable as compared to custom naming
  message("find_clusters done")
  # Now perform iterative, sub-sampled clusters
  results <- multiple_cluster(
    obj,
    n = 100,
    size = 0.8,
    npcs = npcs,
    res = res,
    reduction = reduction,
    assay = assay
  )
  
  # Now calculate the co-clustering frequencies
  message(paste0("Tallying ", res, "..."))
  # This is the more time efficient vectorisation
  # However, it exhausts vector memory for (nearly) all datasets
  columns <- colnames(dplyr::select(results, -cell))
  # mtchs_test <- purrr::map(columns, find_matches, df = results)
  # mtchs_test <- purrr::reduce(mtchs, `+`)
  
  mtchs <- matrix(0, nrow = dim(results)[1], ncol = dim(results)[1])
  i <- 1 # Counter
  for (col in columns) {
    message(paste0("\tRound ", i, "..."))
    mtchs <- Reduce("+", list(
      mtchs,
      find_matches(col, df = results)
    ))
    i <- i + 1
    gc()
  }
  
  message(paste0("Scoring ", res, "..."))
  mtchs <- dplyr::mutate_all(
    dplyr::as_tibble(mtchs),
    function(x) dplyr::if_else(Re(x) > 0, percent_match(x), 0)
  )
  
  # Now calculate silhouette scores
  message(paste0("Silhouette ", res, "..."))
  sil <- calculate_silhouette_in_chunks(
    clusters = clusters,
    dmatrix = (1 - as.matrix(mtchs)),
    chunk_size = 10000
  )
  qsave(sil, paste0(results_path, "silhouette_", res, ".rds"), nthreads = 8)
  # saveRDS(sil, paste0(results_path, "silhouette_", res, ".rds"))
  
  # Finally, calculate grouped metrics
  message(paste0("Grouping ", res, "..."))
  grp <- group_scores_clusterwise(mtchs, unlist(clusters))
  qsave(grp, paste0(results_path, "frequency_grouped_", res, ".rds"), nthreads = 8)
  # saveRDS(grp, paste0(results_path, "frequency_grouped_", res, ".rds"))
  sil <- group_sil(sil, res)
  qsave(sil, paste0(results_path, "silhouette_grouped_", res, ".rds"), nthreads = 8)
  # saveRDS(sil, paste0(results_path, "silhouette_grouped_", res, ".rds"))
}

# Save original data, with ground truth labels
qsave(obj, paste0(results_path, "clustered_data.rds"), nthreads = 8)
# saveRDS(obj, paste0(results_path, "clustered_data.rds"))

# Create silhouette plot
# Read in scores and calculate CIs
# scores <- purrr::map(
#   paste0(results_path, "silhouette_grouped_", resolutions, ".rds"),
#   readRDS
# )

scores <- purrr::map(
  paste0(results_path, "silhouette_grouped_", resolutions, ".rds"),
  qread
)

scores <- dplyr::bind_rows(scores) %>%
  dplyr::group_by(res) %>%
  dplyr::mutate("n_clusters" = dplyr::n()) %>%
  dplyr::ungroup()
meds <- scores %>%
  dplyr::group_by(res) %>%
  dplyr::summarise(
    "boot" = list(boot_median(avg_sil)),
    "n_clusters" = mean(n_clusters)
  ) %>%
  tidyr::unnest_wider(boot)

writexl::write_xlsx(meds, paste0(results_path, "median_ci.xlsx"))

# Find thresholds
threshold <- max(meds$low_med)
choice <- as.character(
  meds %>%
    dplyr::filter(med >= threshold) %>%
    dplyr::arrange(n_clusters) %>%
    tail(n = 1) %>%
    dplyr::pull(res)
)

# And plot!
ggplot(meds, aes(factor(res), med)) +
  geom_crossbar(
    aes(ymin = low_med, ymax = high_med),
    fill = "grey",
    size = 0.25
  ) +
  # geom_hline(aes(yintercept = threshold), colour = "blue") +
  geom_vline(aes(xintercept = choice), colour = "red") +
  geom_jitter(
    data = scores,
    aes(factor(res), avg_sil),
    size = 0.35,
    width = 0.15
  ) +
  scale_x_discrete("Resolution") +
  scale_y_continuous(
    "Silhouette Score",
    expand = c(0, 0),
    limits = c(-1, 1),
    breaks = seq(-1, 1, 0.25),
    oob = scales::squish
  ) +
  cowplot::theme_minimal_hgrid() +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    axis.line.x = element_line(colour = "black"),
    axis.line.y = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
    plot.title = element_text(hjust = 0.5)
  ) +
  ggtitle("IAV dataset")

ggsave2(
  filename = paste0(results_path, "silhouette_distribution_plot.pdf"),
  # dpi = 300,
  height = 3.5,
  width = 3.5,
  units = "in"
)

# Finally, a dot plot of silhouette scores to help identify less robust clusters
# The initial pipe is to order the clusters by silhouette score
scores %>%
  dplyr::filter(res == choice) %>%
  dplyr::arrange(dplyr::desc(avg_sil)) %>%
  dplyr::mutate_at("cluster", ordered, levels = .$cluster) %>%
  ggplot(aes(factor(cluster), avg_sil)) +
  geom_point() +
  scale_x_discrete("Cluster") +
  scale_y_continuous(
    "Silhouette Score",
    expand = c(0, 0),
    limits = c(-1, 1),
    breaks = seq(-1, 1, 0.25),
    oob = scales::squish
  ) +
  cowplot::theme_minimal_grid() +
  theme(
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    axis.line.x = element_line(colour = "black"),
    axis.line.y = element_line(colour = "black"),
    axis.ticks = element_line(colour = "black"),
  )

ggsave(
  filename = paste0(results_path, "silhouette_point_plot_", choice, ".png"),
  dpi = 300,
  height = 3.5,
  width = 3.5,
  units = "in"
)

## ChooseR visualisation ----
#Load saved clustered_data object
#obj <- readRDS(paste0(results_path, "clustered_data.rds"))
#DimPlot(obj, label ="T")
#OBS OBS OBS OBS OBS OBS OBS OBS
#For the heatmap code to work, first read in the "frequency_grouped_res.rds" file corresponding to the resolution specified in "choice" to grp like such: grp <- readRDS("/faststorage/project/am_single_cell_seq/results/D2AM/Seurat/ChooseR/SCT/frequency_grouped_0.7.rds")
# Currently, running ggsave with Rscript produces spurious pdfs.
# To prevent this, all plots are caught and saved directly
# Call print(plot) at any point to see your plot!

# Define sommon common variables
# choice is the res elected by the pipeline in examples/1_seurat_pipeline.R
# Be sure to change your path as necessary!
reduction <- "harmony_donor"
assay <- "SCT"
choice <- "0.6"
results_path <- "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/ChooseR/viral_genes_omitted_noIAVinIFNL1cells/harmony_donor/"

# Load in the object containing the clustered results
obj <- qread(paste0(results_path, "clustered_data.rds"), nthreads = 8)
# obj <- readRDS(paste0(results_path, "clustered_data.rds"))

# First is a cluster average co-clustering heatmap
# Read the data
grp <- qread(paste0(results_path, "frequency_grouped_", choice, ".rds"), nthreads = 8)
# grp <- readRDS(paste0(results_path, "frequency_grouped_", choice, ".rds"))

# As the data is symmetrical, we do not need the upper triangle
grp <- grp %>%
  pivot_wider(names_from = "cell_2", values_from = "avg_percent") %>%
  select(str_sort(colnames(.), numeric = T)) %>%
  column_to_rownames("cell_1")
grp[lower.tri(grp)] <- NA
grp <- grp %>%
  as_tibble(rownames = "cell_1") %>%
  pivot_longer(-cell_1, names_to = "cell_2", values_to = "avg_percent") %>%
  mutate_at("cell_2", ordered, levels = unique(.$cell_1)) %>%
  mutate_at("cell_1", ordered, levels = unique(.$cell_1))

# And plot!
(plot <- ggplot(grp, aes(factor(cell_1), cell_2, fill = avg_percent)) +
    geom_tile() +
    scale_x_discrete("Cluster", expand = c(0, 0)) +
    scale_y_discrete(
      "Cluster",
      limits = rev(levels(grp$cell_2)),
      expand = c(0, 0)
    ) +
    scale_fill_distiller(
      " ",
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      palette = "RdYlBu",
      na.value = "white"
    ) +
    coord_fixed() +
    theme(
      axis.ticks = element_line(colour = "black"),
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.position.inside = c(0.9, 0.9)
    ) +
    guides(fill = guide_colorbar(barheight = 3, barwidth = 1)))

ggsave(
  plot = plot,
  filename = paste0(results_path, "coclustering_heatmap_", choice, ".png"),
  dpi = 300,
  height = 3.5,
  width = 3.5,
  units = "in"
)

# Let's add the silhouette scores to the Seurat object!
# sil_scores <- readRDS(paste0(results_path, "silhouette_", choice, ".rds"))
sil_scores <- qread(paste0(results_path, "silhouette_", choice, ".rds"), nthreads = 8)
sil_scores <- as.data.frame(sil_scores[, 3], row.names = Seurat::Cells(obj))
colnames(sil_scores) <- c("sil_score")
obj <- AddMetaData(obj, metadata = sil_scores)

# Let's visualise the selected cluster
# If your data has known  clusters, you could also visualise those!
# Remember, truths are in "glue({reduction}.{assay}_res.{choice})"
# Seurat Changes color scheme if you order your data, so we provide
# the following helper function to restore defaults
gg_color <- function(n) {
  hues <- seq(15, 375, length = n + 1)
  colours <- hcl(h = hues, c = 100, l = 65)[1:n]
  return(colours)
}

(plot <- DimPlot(
  obj,
  reduction = paste0("umap.",reduction),
  group.by = glue::glue("{assay}_snn_res.{choice}"),
  pt.size = 0.5,
  label = T,
  # cols = gg_color(6) # Only necessary if you have ordered your clusters
))

ggsave(
  plot = plot,
  filename = paste0(results_path, choice, "_cluster_umap.png"),
  dpi = 300,
  height = 5,
  width = 5,
  units = "in"
)

# We also find it useful to visualise the silhouette scores on the UMAP!
(plot <- FeaturePlot(
  obj,
  "sil_score",
  reduction = paste0("umap.",reduction),
  pt.size = 0.5,
  min.cutoff = -1,
  max.cutoff = 1, 
  label = T,
  label.size = 10
) +
    scale_colour_distiller(
      palette = "RdYlBu",
      labels = c(-1, 0, 1),
      breaks = c(-1, 0, 1),
      limits = c(-1, 1)
    )
)
ggsave(
  plot = plot,
  filename = paste0(results_path, choice, "_silhouette_umap.tiff"),
  dpi = 600,
  height = 8,
  width = 8,
  compression = "lzw"
)

# This dataset does have annotated cell types, so we can create a heatmap
# to see how well they line up. Remember, "truths" will always be in
# glue::glue("{reduction}.{assay}_res.{choice}"), but annotated cell types
# might be in different locations. Be sure to change the names as needed.
ids <- as_tibble(
  obj[[c(glue::glue("{reduction}.{assay}_res.{choice}"), "CellType")]]
) %>%
  mutate_at(
    c(glue::glue("{reduction}.{assay}_res.{choice}"), "CellType"),
    as.factor
  ) %>%
  group_by(pca.SCT_res.1.6, CellType) %>%
  summarise("count" = n()) %>%
  ungroup() %>%
  complete(pca.SCT_res.1.6, CellType, fill = list("count" = 0)) %>%
  # Count suggested clusters
  group_by(pca.SCT_res.1.6) %>%
  mutate("n_suggested" = sum(count)) %>%
  ungroup() %>%
  # Count known clusters
  group_by(CellType) %>%
  mutate("n_known" = sum(count)) %>%
  ungroup() %>%
  # Calculate statistics
  mutate("dice" = (2 * count) / (n_suggested + n_known)) %>%
  mutate(
    "pca.SCT_res.1.6" = fct_reorder(pca.SCT_res.1.6, dice, max, .desc = TRUE),
    "CellType" = fct_reorder(CellType, dice, max, .desc = TRUE)
  )

plot <- ggplot(ids, aes(pca.SCT_res.1.6, CellType, fill = dice)) +
  geom_tile() +
  scale_x_discrete("Suggested Clusters", expand = c(0, 0)) +
  scale_y_discrete(
    "Known Clusters",
    limits = rev(levels(ids$CellType)),
    expand = c(0, 0)
  ) +
  coord_fixed() +
  scale_fill_distiller(
    NULL,
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    palette = "RdYlBu"
  ) +
  theme(
    axis.ticks = element_line(colour = "black"),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 8),
    legend.text = element_text(size = 7),
  ) +
  guides(fill = guide_colorbar(barheight = 3, barwidth = 0.5))

ggsave(
  plot = plot,
  filename = paste0(results_path, "cluster_relation_heatmap.png"),
  dpi = 300,
  height = 3.5,
  width = 3.5,
  units = "in"
)

# DoubletFinder ----
# The idea is to use doubletfinder to identify droplets that have captured two cells that are called as the same hashtag-oligo and therefore escape exclusion
# by HTOdemux. 
# subset based only on percent.mt & lower thresholds to not exclude doublets by filtering. Droplets with low UMIs, genes and high mitochondrial content
# can make it more difficult for the doubletfinder algorithm to identify "true" doublets
qsave(x = all_gems, file = "/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/all_gems_doubletfinder.rds", nthreads = 8)
all_gems <- qread("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/all_gems_doubletfinder.rds", nthreads = 8)

for (i in 1:length(objects)) {
  print(paste0(i, " is ", unique(objects[[i]]$intended_treatment)))
}
objects[[1]] <- subset(objects[[1]], subset = nCount_RNA >4000 & nFeature_RNA > 1500 & percent.mt < 5) #AM101_control
objects[[2]] <- subset(objects[[2]], subset = nCount_RNA >4500 & nFeature_RNA > 1400 & percent.mt < 5) #AM101_IFNA2
objects[[3]] <- subset(objects[[3]], subset = nCount_RNA >5000 & nFeature_RNA > 1400 & percent.mt < 5) #AM101_IFNL1
objects[[4]] <- subset(objects[[4]], subset = nCount_RNA >4000 & nFeature_RNA > 1500 & percent.mt < 5) #AM101_delNS1
objects[[5]] <- subset(objects[[5]], subset = nCount_RNA >4500 & nFeature_RNA > 1500 & percent.mt < 5) #AM101_IAV
objects[[6]] <- subset(objects[[6]], subset = nCount_RNA >900 & nFeature_RNA > 700 & percent.mt < 5) #AM102_control
objects[[7]] <- subset(objects[[7]], subset = nCount_RNA >900 & nFeature_RNA > 700 & percent.mt < 5) #AM102_IFNA2
objects[[8]] <- subset(objects[[8]], subset = nCount_RNA >900 & nFeature_RNA > 700 & percent.mt < 5) #AM102_IFNL1 
objects[[9]] <- subset(objects[[9]], subset = nCount_RNA >3000 & nFeature_RNA > 1500 & percent.mt < 5) #AM102_delNS1
objects[[10]] <- subset(objects[[10]], subset = nCount_RNA >4000 & nFeature_RNA > 1500 & percent.mt < 5) #AM102_IAV
objects[[11]] <- subset(objects[[11]], subset = nCount_RNA >9000 & nFeature_RNA > 3000 & percent.mt < 5) #AM107_control
objects[[12]] <- subset(objects[[12]], subset = nCount_RNA >10000 & nFeature_RNA > 3000 & percent.mt < 5) #AM107_IFNA2
objects[[13]] <- subset(objects[[13]], subset = nCount_RNA >10000 & nFeature_RNA > 3000 & percent.mt < 5) #AM107_IFNL1
objects[[14]] <- subset(objects[[14]], subset = nCount_RNA >14500 & nFeature_RNA > 3000 & percent.mt < 5) #AM107_delNS1
objects[[15]] <- subset(objects[[15]], subset = nCount_RNA >13000 & nFeature_RNA > 3500 & percent.mt < 5) #AM107_IAV 
objects[[16]] <- subset(objects[[16]], subset = nCount_RNA >7500 & nFeature_RNA > 3000 & percent.mt < 5) #AM108_control
objects[[17]] <- subset(objects[[17]], subset = nCount_RNA >12000 & nFeature_RNA > 2800 & percent.mt < 5) #AM108_IFNA2
objects[[18]] <- subset(objects[[18]], subset = nCount_RNA >8000 & nFeature_RNA > 3000 & percent.mt < 5) #AM108_IFNL1
objects[[19]] <- subset(objects[[19]], subset = nCount_RNA >11000 & nFeature_RNA > 3500 & percent.mt < 5) #AM108_delNS1
objects[[20]] <- subset(objects[[20]], subset = nCount_RNA >11500 & nFeature_RNA > 3400 & percent.mt < 5) #AM108_IAV

# join GEM samples again since you need to recreate the environment the cells were in when they were run on the 10X chip.
# Thus, you can't combine all of them since the algorithm will make artificial doublets of cells that could not have been made in reality
# e.g. a droplet that has captured a control cell from both AM101 and AM102 that were loaded in different chip channels.
GEM1 <- merge(objects[[1]], y = c(objects[[2]], objects[[3]]),
              add.cell.ids = c(unique(objects[[1]]$intended_treatment), 
                               unique(objects[[2]]$intended_treatment),
                               unique(objects[[3]]$intended_treatment)))
GEM2 <- merge(objects[[6]], y = c(objects[[7]], objects[[8]]),
              add.cell.ids = c(unique(objects[[6]]$intended_treatment), 
                               unique(objects[[7]]$intended_treatment),
                               unique(objects[[8]]$intended_treatment)))
GEM3 <- merge(objects[[4]], y = c(objects[[5]], objects[[9]], objects[[10]]),
              add.cell.ids = c(unique(objects[[4]]$intended_treatment), 
                               unique(objects[[5]]$intended_treatment),
                               unique(objects[[9]]$intended_treatment),
                               unique(objects[[10]]$intended_treatment)))
GEM4 <- merge(objects[[11]], y = c(objects[[12]], objects[[13]]),
              add.cell.ids = c(unique(objects[[11]]$intended_treatment), 
                               unique(objects[[12]]$intended_treatment),
                               unique(objects[[13]]$intended_treatment)))
GEM5 <- merge(objects[[16]], y = c(objects[[17]], objects[[18]]),
              add.cell.ids = c(unique(objects[[16]]$intended_treatment), 
                               unique(objects[[17]]$intended_treatment),
                               unique(objects[[18]]$intended_treatment)))
GEM6 <- merge(objects[[14]], y = c(objects[[15]], objects[[19]], objects[[20]]),
              add.cell.ids = c(unique(objects[[14]]$intended_treatment), 
                               unique(objects[[15]]$intended_treatment),
                               unique(objects[[19]]$intended_treatment),
                               unique(objects[[20]]$intended_treatment)))
GEM_objects <- list(GEM1, GEM2, GEM3, GEM4, GEM5, GEM6)

for (i in 1:length(GEM_objects)) {
  GEM_objects[[i]][["RNA"]] <- JoinLayers(GEM_objects[[i]][["RNA"]], assay = "RNA")
}

# find doublets on each GEM object
for (i in 1:length(GEM_objects)) {
  # pre-process sample
  # GEM_objects[[i]] <- NormalizeData(GEM_objects[[i]])
  # GEM_objects[[i]] <- FindVariableFeatures(GEM_objects[[i]])
  # GEM_objects[[i]] <- ScaleData(GEM_objects[[i]])
  GEM_objects[[i]] <- SCTransform(GEM_objects[[i]])
  GEM_objects[[i]] <- RunPCA(GEM_objects[[i]])
  
  # find PCs
  pct <- GEM_objects[[i]][["pca"]]@stdev / sum(GEM_objects[[i]][["pca"]]@stdev) * 100
  cumu <- cumsum(pct)
  co1 <- which(cumu > 90 & pct < 5)[1]
  co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
  min.pc <- min(co1, co2)
  min.pc
  
  # finish pre-processing
  GEM_objects[[i]] <- RunUMAP(GEM_objects[[i]], dims = 1:min.pc)

  #pK identification
  sweep.list <- paramSweep(GEM_objects[[1]], PCs = 1:min.pc, sct = T)
  sweep.stats <- summarizeSweep(sweep.list, GT = F)
  bcmvn <- find.pK(sweep.stats)
  
  # Optimal pK is the max of the bimodality coefficient (BCmvn) distribution
  bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
  optimal.pk <- bcmvn.max$pK
  optimal.pk <- as.numeric(levels(optimal.pk))[optimal.pk]
  
  # Homotypic doublet proportion estimate
  # annotations <- GEM_objects[[i]]@meta.data$seurat_clusters
  # homotypic.proportion <- modelHomotypic(annotations)
  nExp.poi <- round(0.096 * ncol(GEM_objects[[i]]))
  # nExp_poi.adj <- round(nExp.poi * (1 - homotypic.proportion))
  
  GEM_objects[[i]] <- doubletFinder(GEM_objects[[i]], PCs = 1:min.pc, pN = 0.25, pK = optimal.pk,
                                    nExp = nExp.poi, sct = T)
  
  # print(paste0("GEM", i, " has min.pc = ",min.pc, ", pK = ", optimal.pk, ", nExp.poi = ", nExp.poi, " and nExp_poi.adj = ", nExp_poi.adj))
  print(paste0("GEM", i, " has min.pc = ",min.pc, ", pK = ", optimal.pk, ", nExp.poi = ", nExp.poi))
}
#pK identification
sweep.list <- paramSweep(GEM_objects[[1]], PCs = 1:13, sct = F)
sweep.stats <- summarizeSweep(sweep.list)
bcmvn <- find.pK(sweep.stats)

GEM_objects[[1]] <- doubletFinder(GEM_objects[[1]], PCs = 1:16, pN = 0.25, pK = 0.17, nExp = 791, reuse.pANN = "pANN_0.25_0.17_918")
GEM_objects[[2]] <- doubletFinder(GEM_objects[[2]], PCs = 1:16, pN = 0.25, pK = 0.19, nExp = 897, reuse.pANN = "pANN_0.25_0.19_1061")
GEM_objects[[3]] <- doubletFinder(GEM_objects[[3]], PCs = 1:12, pN = 0.25, pK = 0.2, nExp = 1157, reuse.pANN = "pANN_0.25_0.2_1334")
GEM_objects[[4]] <- doubletFinder(GEM_objects[[4]], PCs = 1:11, pN = 0.25, pK = 0.12, nExp = 861, reuse.pANN = "pANN_0.25_0.12_961")
GEM_objects[[5]] <- doubletFinder(GEM_objects[[5]], PCs = 1:15, pN = 0.25, pK = 0.14, nExp = 837, reuse.pANN = "pANN_0.25_0.14_974")
GEM_objects[[6]] <- doubletFinder(GEM_objects[[6]], PCs = 1:15, pN = 0.25, pK = 0.16, nExp = 830, reuse.pANN = "pANN_0.25_0.16_952")

p1 <- DimPlot(GEM_objects[[1]], group.by = c("DF.classifications_0.25_0.16_918")) + ggtitle("GEM1 doublet classification")
p2 <- FeaturePlot(GEM_objects[[1]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.16_918") + ggtitle("GEM1 nFeature_RNA max cutoff q95")
p3 <- VlnPlot(GEM_objects[[1]], group.by = "DF.classifications_0.25_0.16_918", features = "nCount_RNA") + ggtitle("GEM1 nCount_RNA")
p4 <- VlnPlot(GEM_objects[[1]], group.by = "DF.classifications_0.25_0.16_918", features = "nFeature_RNA") + ggtitle("GEM1 nFeature_RNA")

p5 <- DimPlot(GEM_objects[[2]], group.by = c("DF.classifications_0.25_0.11_1061")) + ggtitle("GEM2 doublet classification")
p6 <- FeaturePlot(GEM_objects[[2]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.11_1061") + ggtitle("GEM2 nFeature_RNA max cutoff q95")
p7 <- VlnPlot(GEM_objects[[2]], group.by = "DF.classifications_0.25_0.11_1061", features = "nCount_RNA") + ggtitle("GEM2 nCount_RNA")
p8 <- VlnPlot(GEM_objects[[2]], group.by = "DF.classifications_0.25_0.11_1061", features = "nFeature_RNA") + ggtitle("GEM2 nFeature_RNA")

p9 <- DimPlot(GEM_objects[[3]], group.by = c("DF.classifications_0.25_0.17_1334")) + ggtitle("GEM3 doublet classification")
p10 <- FeaturePlot(GEM_objects[[3]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.17_1334") + ggtitle("GEM3 max cutoff q95 nFeature_RNA")
p11 <- VlnPlot(GEM_objects[[3]], group.by = "DF.classifications_0.25_0.17_1334", features = "nCount_RNA") + ggtitle("GEM3 nCount_RNA")
p12 <- VlnPlot(GEM_objects[[3]], group.by = "DF.classifications_0.25_0.17_1334", features = "nFeature_RNA") + ggtitle("GEM3 nFeature_RNA")

p13 <- DimPlot(GEM_objects[[4]], group.by = c("DF.classifications_0.25_0.12_961")) + ggtitle("GEM4 doublet classification")
p14 <- FeaturePlot(GEM_objects[[4]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.12_961") + ggtitle("GEM4 max cutoff q95 nFeature_RNA")
p15 <- VlnPlot(GEM_objects[[4]], group.by = "DF.classifications_0.25_0.12_961", features = "nCount_RNA") + ggtitle("GEM4 nCount_RNA")
p16 <- VlnPlot(GEM_objects[[4]], group.by = "DF.classifications_0.25_0.12_961", features = "nFeature_RNA") + ggtitle("GEM4 nFeature_RNA")

p17 <- DimPlot(GEM_objects[[5]], group.by = c("DF.classifications_0.25_0.3_974")) + ggtitle("GEM5 doublet classification")
p18 <- FeaturePlot(GEM_objects[[5]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.3_974") + ggtitle("GEM5 max cutoff q95 nFeature_RNA")
p19 <- VlnPlot(GEM_objects[[5]], group.by = "DF.classifications_0.25_0.3_974", features = "nCount_RNA") + ggtitle("GEM5 nCount_RNA")
p20 <- VlnPlot(GEM_objects[[5]], group.by = "DF.classifications_0.25_0.3_974", features = "nFeature_RNA") + ggtitle("GEM5 nFeature_RNA")

p21 <- DimPlot(GEM_objects[[6]], group.by = c("DF.classifications_0.25_0.17_952")) + ggtitle("GEM6 doublet classification")
p22 <- FeaturePlot(GEM_objects[[6]], features = "nFeature_RNA", max.cutoff = "q95", split.by = "DF.classifications_0.25_0.17_952") + ggtitle("GEM6 max cutoff q95 nFeature_RNA")
(p23 <- VlnPlot(GEM_objects[[6]], group.by = "DF.classifications_0.25_0.17_952", features = "nCount_RNA") + ggtitle("GEM6 nCount_RNA"))
p24 <- VlnPlot(GEM_objects[[6]], group.by = "DF.classifications_0.25_0.17_952", features = "nFeature_RNA") + ggtitle("GEM6 nFeature_RNA")

all_objects <- ls()
plots_to_save <- grep("p[0-9]+", all_objects, value = T)
for (i in seq_along(plots_to_save)) {
  ggsave2(filename = paste0("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/qc/doubletfinder/p",i,".pdf"), get(paste0("p",i)))
}

# get all cell barcodes that are identified as doublets after HTO doublets have been removed by HTOdemux.
cells <- c()
cells <- append(cells, colnames(subset(GEM_objects[[1]], subset = DF.classifications_0.25_0.16_918 == "Doublet")))
cells <- append(cells, colnames(subset(GEM_objects[[2]], subset = DF.classifications_0.25_0.11_1061 == "Doublet")))
cells <- append(cells, colnames(subset(GEM_objects[[3]], subset = DF.classifications_0.25_0.17_1334 == "Doublet")))
cells <- append(cells, colnames(subset(GEM_objects[[4]], subset = DF.classifications_0.25_0.12_961 == "Doublet")))
cells <- append(cells, colnames(subset(GEM_objects[[5]], subset = DF.classifications_0.25_0.3_974 == "Doublet")))
cells <- append(cells, colnames(subset(GEM_objects[[6]], subset = DF.classifications_0.25_0.17_952 == "Doublet")))
cells <- sub("-1", "", cells)
table(duplicated(cells))
library(data.table)
fwrite(list(cells), file = "/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/qc/doubletfinder/doubletcells_identified_in_cellranger_data.txt")


# Custom ISG clustering ----
seurat_object_control_IFNL1 <- subset(seurat_all_filtered_viralgenesomitted, treatment %in% c("control", "IFNL1"))
seurat_object_control_IFNL1 <- RunPCA(seurat_object_control_IFNL1, npcs = 11, approx = F, features = c("USP18", "IFIT1", "MX2", "TNFSF10", "ISG20", "IRF7", "ISG15", "IFIT2", "OASL", "OAS3", "RSAD2"))
seurat_object_control_IFNL1 <- RunUMAP(seurat_object_control_IFNL1, dims = 1:10)
seurat_object_control_IFNL1 <- FindNeighbors(seurat_object_control_IFNL1, dims = 1:10)
seurat_object_control_IFNL1 <- FindClusters(seurat_object_control_IFNL1, algorithm = 4, resolution = 0.2, method = "igraph")

#Calculate DEGs for IFNL1 dataset
for (i in seq_along(unique(seurat_object_control_IFNL1@active.ident))) {
  degs <- FindMarkers(seurat_object_control_IFNL1, ident.1 = i) %>% filter(p_val_adj < 0.01)
  degs$gene <- rownames(degs)
  assign(paste0("IFNL1_clustering_DEGs_cluster",i), degs)
}
#Save DEGs
all_objects <- ls()
cluster_DEGs <- grep("IFNL1_clustering_DEGs_cluster", x = all_objects, value = T)
for (i in cluster_DEGs) {
  cluster_csv <- get(i)
  cluster_csv <- cluster_csv %>% select(gene, everything()) %>% arrange(-avg_log2FC, )
  write_csv2(x = cluster_csv, file = paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/control_IFNL1/", i, ".csv"))
}

(p1 <- DimPlot(seurat_object_control_IFNL1, pt.size = 1, shuffle = T) + ggtitle("IFNL1 & control cells - Leiden clustering"))
(p2 <- DimPlot(seurat_object_control_IFNL1, group.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("IFNL1 & control cells - Treatment"))
(p3 <- DimPlot(subset(seurat_object_control_IFNL1, IFNLR1 == 0 & IL10RB == 0), group.by = "treatment", split.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("No IFNLR1 or IL10RB transcripts detected"))
(p4 <- DimPlot(subset(seurat_object_control_IFNL1, IFNLR1 > 0 | IL10RB > 0), group.by = "treatment", split.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("One or more IFNLR1 or IL10RB transcripts detected"))

seurat_object_control_IFNA2 <- subset(seurat_all_filtered_viralgenesomitted, treatment %in% c("control", "IFNA2"))
seurat_object_control_IFNA2 <- RunPCA(seurat_object_control_IFNA2, npcs = 11, approx = F, features = c("USP18", "IFIT1", "MX2", "TNFSF10", "ISG20", "IRF7", "ISG15", "IFIT2", "OASL", "OAS3", "RSAD2"))
seurat_object_control_IFNA2 <- RunUMAP(seurat_object_control_IFNA2, dims = 1:10)
seurat_object_control_IFNA2 <- FindNeighbors(seurat_object_control_IFNA2, dims = 1:10)
seurat_object_control_IFNA2 <- FindClusters(seurat_object_control_IFNA2, algorithm = 4, resolution = 0.15, method = "igraph")
# Find markers
for (i in seq_along(unique(seurat_object_control_IFNA2@active.ident))) {
  degs <- FindMarkers(seurat_object_control_IFNA2, ident.1 = i) %>% filter(p_val_adj < 0.01)
  degs$gene <- rownames(degs)
  assign(paste0("IFNA2_clustering_DEGs_cluster",i), degs)
}
(p5 <- DimPlot(seurat_object_control_IFNA2, pt.size = 1, shuffle = T) + ggtitle("IFNA2 & control cells - Leiden clustering"))
(p6 <- DimPlot(seurat_object_control_IFNA2, group.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("IFNA2 & control cells - Treatment"))
(p7 <- DimPlot(subset(seurat_object_control_IFNA2, IFNAR1 == 0 & IFNAR2 == 0), group.by = "treatment", split.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("No IFNAR1 or IFNAR2 transcripts detected"))
(p8 <- DimPlot(subset(seurat_object_control_IFNA2, IFNAR1 > 0 | IFNAR2 > 0), group.by = "treatment", split.by = "treatment", pt.size = 1, shuffle = T) + ggtitle("One or more IFNAR1 or IFNAR2 transcripts detected"))

ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_clusters.pdf", p1, height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_treatments.pdf", p2, height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_no_IFNLR_transcripts.pdf", p3, height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_1_or_more_IFNLR_transcripts.pdf", p4, height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_clusters.tiff", p1, compression = "lzw", height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_treatments.tiff", p2, compression = "lzw", height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_no_IFNLR_transcripts.tiff", p3, compression = "lzw", height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNL1_control_cells_1_or_more_IFNLR_transcripts.tiff", p4, compression = "lzw", height = 8, width = 14)

ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_clusters.pdf", p5, height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_treatments.pdf", p6, height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_no_IFNLR_transcripts.pdf", p7, height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_1_or_more_IFNLR_transcripts.pdf", p8, height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_clusters.tiff", p5, compression = "lzw", height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_treatments.tiff", p6, compression = "lzw", height = 8, width = 8)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_no_IFNAR_transcripts.tiff", p7, compression = "lzw", height = 8, width = 14)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/custom_clustering_12_ISGs/IFNA2_control_cells_1_or_more_IFNAR_transcripts.tiff", p8, compression = "lzw", height = 8, width = 14)

# Average expression of RIGI, MDA5, LGP2 and IFNs in IFNB1-producers and non-producers & control cells ----
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status <- "non-producer"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0))] <- "producer"

seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IL6_status <- "non-producer"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IL6_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IL6 > 0))] <- "producer"

IFNB1_producers <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0 & treatment %in% c("IAV", "delNS1"))
IFNB1_nonproducers <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 == 0 & treatment %in% c("IAV", "delNS1"))

IL6_producers <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IL6 > 0 & treatment %in% c("IAV", "delNS1"))
IL6_nonproducers <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IL6 == 0 & treatment %in% c("IAV", "delNS1"))
## IFNB1 ----
#Raw counts
gene_list <- c("DDX58", "IFIH1", "DHX58", "MAVS", "IRF3", "IRF7", "TRAF6", "TRAF3", "RNF135", "TBK1", "IKBKE", "IKBKG", "IFNB1", "IL6", "IFNA8", "IFNL1", "TLR3", "TLR7", "TLR8")
NFKB_AP1_list <- c("")

#Fetch expression data
control_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), 
                          vars = gene_list, 
                          layer = "counts", assay = "RNA")
data_IFNB1_producers <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, (IFNL1 > 0 | IFNB1 > 0) & treatment %in% c("IAV", "delNS1")), 
                                  vars = gene_list, 
                                  layer = "counts", assay = "RNA")
data_IFNB1_nonproducers <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, (IFNL1 == 0 | IFNB1 > 0) & treatment %in% c("IAV", "delNS1")), 
                                     vars = gene_list, 
                                     layer = "counts", assay = "RNA")

#Calculate average expression per gene
avg_expression_control_cells <- colMeans(control_data)
avg_expression_IFNB1_producers <- colMeans(data_IFNB1_producers)
avg_expression_IFNB1_nonproducers <- colMeans(data_IFNB1_nonproducers)

#create data frame for plotting
avg_expression_data_df <- bind_rows(
  tibble(gene = names(avg_expression_control_cells), 
         avg_expression = avg_expression_control_cells, 
         producer_status = "Control"),
  tibble(gene = names(avg_expression_IFNB1_producers), 
         avg_expression = avg_expression_IFNB1_producers, 
         producer_status = "Producers"),
  tibble(gene = names(avg_expression_IFNB1_nonproducers), 
         avg_expression = avg_expression_IFNB1_nonproducers, 
         producer_status = "Non-producers")
)

(p0 <- ggplot(avg_expression_data_df, aes(x = gene, y = avg_expression, color = producer_status)) +
    geom_point(size = 3) +
    labs(x = "Gene", y = "Average expression - raw counts", color = "IFNB1 producer status") +
    ggtitle("IAV & delNS1 infected cells - 19,112 nonproducers, 3,628 producers, 11,959 control cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)))

ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/RIGI_pathway_average_expression_control_cells.pdf", p0, width = 14, height = 5)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/RIGI_pathway_average_expression_control_cells.tiff", p0, compression = "lzw", width = 14, height = 5)

#SCT normalized counts
gene_list <- c("DDX58", "IFIH1", "DHX58", "MAVS", "IRF3", "IRF7", "TRAF6", "TRAF3", "RNF135", "TBK1", "IKBKE", "IKBKG", "IFNB1", "IL6", "IFNA8", "IFNL1", "TLR3", "TLR7", "TLR8")#, "RBCK1", "RNF31", "SHARPIN")

#Fetch expression data
control_data_SCT <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), 
                              vars = gene_list, 
                              layer = "data", assay = "SCT")
data_IFNB1_producers_SCT <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNL1 > 0 & treatment %in% c("IAV", "delNS1")), 
                                      vars = gene_list, 
                                      layer = "data", assay = "SCT")
data_IFNB1_nonproducers_SCT <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNL1 == 0 & treatment %in% c("IAV", "delNS1")), 
                                         vars = gene_list, 
                                         layer = "data", assay = "SCT")

#Calculate average expression per gene
avg_expression_control_cells_SCT <- colMeans(control_data_SCT)
avg_expression_IFNB1_producers_SCT <- colMeans(data_IFNB1_producers_SCT)
avg_expression_IFNB1_nonproducers_SCT <- colMeans(data_IFNB1_nonproducers_SCT)

median_expression_control_cells_SCT <- colMedians(as.matrix(control_data_SCT))
median_expression_IFNB1_producers_SCT <- colMedians(as.matrix(data_IFNB1_producers_SCT))
median_expression_IFNB1_nonproducers_SCT <- colMedians(as.matrix(data_IFNB1_nonproducers_SCT))

#create data frame for plotting
avg_expression_data_df_SCT <- bind_rows(
  tibble(gene = names(avg_expression_control_cells_SCT), 
         avg_expression = avg_expression_control_cells_SCT, 
         producer_status = "Control"),
  tibble(gene = names(avg_expression_IFNB1_producers_SCT), 
         avg_expression = avg_expression_IFNB1_producers_SCT, 
         producer_status = "Producers"),
  tibble(gene = names(avg_expression_IFNB1_nonproducers_SCT), 
         avg_expression = avg_expression_IFNB1_nonproducers_SCT, 
         producer_status = "Non-producers")
)

median_expression_data_df_SCT <- bind_rows(
  tibble(gene = names(median_expression_control_cells_SCT), 
         median_expression = median_expression_control_cells_SCT, 
         producer_status = "Control"),
  tibble(gene = names(median_expression_IFNB1_producers_SCT), 
         median_expression = median_expression_IFNB1_producers_SCT, 
         producer_status = "Producers"),
  tibble(gene = names(median_expression_IFNB1_nonproducers_SCT), 
         median_expression = median_expression_IFNB1_nonproducers_SCT, 
         producer_status = "Non-producers")
)

(p0 <- ggplot(avg_expression_data_df_SCT, aes(x = gene, y = avg_expression, color = producer_status)) +
    geom_jitter(width = 0.2, height = 0, size = 3, alpha = 0.8) +
    labs(x = "Gene", y = "Average expression - normalized counts", color = "IFNB1 producer status") +
    ggtitle("WT IAV & delNS1 IAV infected cells - 22,331 IFNB1-nonproducers, 409 IFNB1-producers, 8,731 control cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)))

(p1 <- ggplot(median_expression_data_df_SCT, aes(x = gene, y = median_expression, color = producer_status)) +
    geom_jitter(width = 0.2, height = 0, size = 3) +
    labs(x = "Gene", y = "Median expression - normalized counts", color = "IFNB1 producer status") +
    ggtitle("WT IAV & delNS1 IAV infected cells - 22,331 IFNB1-nonproducers, 409 IFNB1-producers, 8,731 control cells") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)))

ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/IFNB1_RIGI_correlation_average_expression_norm_counts_less_opaque.pdf", p0, height = 4, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/IFNB1_RIGI_correlation_average_expression_norm_counts_less_opaque.tiff", p0, height = 4, width = 8, compression = "lzw")

ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/IFNB1_RIGI_correlation_median_expression_norm_counts.pdf", p1, height = 4, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/RIGI_IFNB1_correlation/IFNB1_RIGI_correlation_median_expression_norm_counts.tiff", p1, height = 4, width = 8, compression = "lzw", dpi = 600)


# Celltypist seurat_all_filtered_viralgenesomitted ----
file_path <- "/faststorage/project/am_single_cell_seq/results/all_donors/celltypist/control_cells_all_donors_raw_counts"
file_path_SCT <- "/faststorage/project/am_single_cell_seq/results/all_donors/celltypist/control_cells_all_donors_SCT_counts/"
files <- list.files(file_path, pattern = "\\.xlsx$", recursive = T, full.names = T)
files_SCT <- list.files(file_path_SCT, pattern = "\\.xlsx$", recursive = T, full.names = T)

no_majority_voting_SCT <- grep(".*no_majority_voting/.*", files_SCT, value = T)
resulting_objects_SCT <- vector("list", length(no_majority_voting_SCT))
for (i in seq_along(no_majority_voting_SCT)) {
  name <- paste0("SCT_no_majority_voting_", str_extract(no_majority_voting_SCT[i], "[^/]+\\.pkl") %>% str_replace("\\.pkl$", ""))
  resulting_objects_SCT[[i]] <- name
  assign(name, read_xlsx(no_majority_voting_SCT[i]))
  temp <- get(name)
  temp$...1 <- gsub("\\.1$", "-1", get(name)$...1)
  assign(name, temp)
}
#Check that all cell names are the same and in the correct order between the seurat object and the celltypist output files
for (i in seq_along(resulting_objects_SCT)) {
  print(table(rownames(seurat_all_filtered_viralgenesomitted@meta.data) == get(resulting_objects_SCT[[i]])$...1))
}
# Since the check above returns true for all tested models, cell labels are transferred:
for (i in seq_along(resulting_objects_SCT)) {
  celltypes_temp <- get(resulting_objects_SCT[[i]])$predicted_labels
  seurat_all_filtered_viralgenesomitted[[paste0("SCT_no_majority_voting_", str_extract(no_majority_voting_SCT[i], "[^/]+\\.pkl") %>% str_replace("\\.pkl$", ""))]] <- celltypes_temp
}
# Save plots
for (i in seq_along(resulting_objects_SCT)) {
  assign(x = paste0("p",i), DimPlot(seurat_all_filtered_viralgenesomitted, shuffle = T, reduction = "umap.harmony_donor", group.by = "treatment", split.by = resulting_objects_SCT[[i]]) + 
           ggtitle(paste0(resulting_objects_SCT[[i]])))
}
all_objects <- ls()
plots_to_save <- grep("p[0-9]+", all_objects, value = T) %>% gtools::mixedsort()
for (i in seq_along(resulting_objects_SCT)) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/",resulting_objects_SCT[[i]],".pdf"), get(plots_to_save[i]), height = 6, width = 60, limitsize = FALSE)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/",resulting_objects_SCT[[i]],".tiff"), get(plots_to_save[i]), compression = "lzw", limitsize = FALSE, height = 6, width = 60)
  assign(paste0(resulting_objects_SCT[[i]],"_cell_counts"), table(seurat_all_filtered_viralgenesomitted@meta.data[[resulting_objects_SCT[[i]]]]) %>% data.frame())
  write_xlsx(
    get(paste0(resulting_objects_SCT[[i]], "_cell_counts")),
    paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/", paste0(resulting_objects_SCT[[i]], "_cell_counts.xlsx")), 
    col_names = T, format_headers = T
  )
}

# With majority voting SCT corrected counts
majority_voting_SCT <- setdiff(files_SCT, no_majority_voting_SCT)
resulting_objects_MV_SCT <- vector("list", length(majority_voting_SCT))
for (i in seq_along(majority_voting_SCT)) {
  name <- paste0("SCT_majority_voting_", str_extract(majority_voting_SCT[i], "[^/]+\\.pkl") %>% str_replace("\\.pkl$", ""))
  resulting_objects_MV_SCT[[i]] <- name
  assign(name, read_xlsx(majority_voting_SCT[i]))
  temp <- get(name)
  temp$...1 <- gsub("\\.1$", "-1", get(name)$...1)
  assign(name, temp)
}
#Check that all cell names are the same and in the correct order between the seurat object and the celltypist output files
for (i in seq_along(resulting_objects_MV_SCT)) {
  print(table(rownames(seurat_all_filtered_viralgenesomitted@meta.data) == get(resulting_objects_MV_SCT[[i]])$...1))
}
# Since the check above returns true for all tested models, cell labels are transferred:
for (i in seq_along(resulting_objects_MV_SCT)) {
  celltypes_temp <- get(resulting_objects_MV_SCT[[i]])$majority_voting
  seurat_all_filtered_viralgenesomitted[[paste0("SCT_majority_voting_", str_extract(majority_voting_SCT[i], "[^/]+\\.pkl") %>% str_replace("\\.pkl$", ""))]] <- celltypes_temp
}
# Save plots
for (i in seq_along(resulting_objects_MV_SCT)) {
  assign(x = paste0("p",i), DimPlot(seurat_all_filtered_viralgenesomitted, shuffle = T, reduction = "umap.harmony_donor", group.by = "treatment", split.by = resulting_objects_MV_SCT[[i]]) + 
           ggtitle(paste0(resulting_objects_MV_SCT[[i]])))
}
all_objects <- ls()
plots_to_save <- grep("p[0-9]+", all_objects, value = T) %>% gtools::mixedsort()
for (i in seq_along(resulting_objects_MV_SCT)) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/",resulting_objects_MV_SCT[[i]],".pdf"), get(plots_to_save[i]), height = 6, width = 60, limitsize = FALSE)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/",resulting_objects_MV_SCT[[i]],".tiff"), get(plots_to_save[i]), compression = "lzw", limitsize = FALSE, height = 6, width = 60)
  assign(paste0(resulting_objects_MV_SCT[[i]],"_cell_counts"), table(seurat_all_filtered_viralgenesomitted@meta.data[[resulting_objects_MV_SCT[[i]]]]) %>% data.frame())
  write_xlsx(
    get(paste0(resulting_objects_MV_SCT[[i]], "_cell_counts")),
    paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/celltypist/outputs/seurat_all_filtered_viralgenesomitted/SCT_corrected_counts/", paste0(resulting_objects_MV_SCT[[i]], "_cell_counts.xlsx")), 
    col_names = T, format_headers = T
  )
}

# Less granular celltypist classification ----
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$celltype_celltypist_less_granular <- ifelse(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$majority_voting_Human_Lung_Atlas %in% c("Alveolar macrophages", "Alveolar Mph CCL3+", "Alveolar Mph MT-positive", "Alveolar Mph proliferating"), 
                                                                                                   yes = "Alveolar macrophage", 
                                                                                                   no = ifelse(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$majority_voting_Human_Lung_Atlas %in% c("Monocyte-derived Mph"), 
                                                                                                               yes = "Monocyte-derived macrophage", 
                                                                                                               no = ifelse(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$majority_voting_Human_Lung_Atlas %in% c("CD4 T cells", "T cells proliferating"), 
                                                                                                                           yes = "CD4-like cell",
                                                                                                                           no = ifelse(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$majority_voting_Human_Lung_Atlas %in% c("Migratory DCs", "DC2"), 
                                                                                                                                       yes = "Dendritic cell", 
                                                                                                                                       no = "Uncertain"))))

# Plots: ----
(p1 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNL1removed, group.by = "clusters.harmony_donor", reduction = "umap.harmony_donor", dims = c(1, 2)))
(p2 <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNL1removed, features = c("percent.viral"), reduction = "umap.harmony_donor", dims = c(1, 2), na_cutoff = 0.5, min.cutoff = "q10", max.cutoff = "q95"))
(p3 <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNL1removed, features = "IFNB1", reduction = "umap.harmony_donor", dims = c(1, 2), max.cutoff = "q80"))

(p1 <- DimPlot(IAV_delNS1_control_cells, split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T, label = T) + xlab("umap1") + ylab("umap2") + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_splitbydonor.pdf", p1, height = 8, width = 24)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_splitbydonor.tiff", p1, height = 8, width = 24, dpi = 600, compression = "lzw")
(p2 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", dims = c(1, 2), label.size = 10, pt.size = 0.6, shuffle = T, label = T) + xlab("umap1") + ylab("umap2"))# + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_leiden_clusters_unsplit.pdf", p2, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_leiden_clusters_unsplit.tiff", p2, height = 8, width = 8, dpi = 600, compression = "lzw")
(p3 <- DimPlot(IAV_delNS1_control_cells, group.by = "treatment", split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T) + xlab("umap1") + ylab("umap2") + ggtitle(NULL))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatment_splitbydonor.pdf", p3, height = 8, width = 24)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatment_splitbydonor.tiff", p3, height = 8, width = 24, dpi = 600, compression = "lzw")
(p4 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, group.by = "treatment", reduction = "umap.harmony_donor", pt.size = 0.6, shuffle = T) + xlab("umap1") + ylab("umap2"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_treatment_unsplit.pdf", p4, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_treatment_unsplit.tiff", p4, height = 8, width = 8, dpi = 600, compression = "lzw")
(p5 <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = "percent.viral", na_cutoff = 0.045, pt.size = 0.6, order = T, reduction = "umap.harmony_donor") + xlab("umap1") + ylab("umap2") + ggtitle("IAV-transcript content in %"))
(p5_1 <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor %in% c("5", "8")), split.by = "clusters.harmony_donor", features = "percent.viral", na_cutoff = 0.002746875, pt.size = 0.6, order = T, reduction = "umap.harmony_donor") + xlab("umap1") + ylab("umap2") + ggtitle("IAV-transcript content in %"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content.pdf", p5, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content.tiff", p5, height = 8, width = 8, dpi = 600, compression = "lzw")
(p6 <- DimPlot(subset(IAV_delNS1_control_cells, donor %in% c("AM101", "AM102")), group.by = "treatment", split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T) + xlab("umap1") + ylab("umap2") + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatments_donors101_102.pdf", p6, height = 6 ,width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatments_donors101_102.tiff", p6, height = 6, width = 12, dpi = 600, compression = "lzw")
(p7 <- DimPlot(subset(IAV_delNS1_control_cells, donor %in% c("AM107", "AM108")), group.by = "treatment", split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T) + xlab("umap1") + ylab("umap2") + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatments_donors107_108.pdf", p7, height = 6 ,width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_treatments_donors107_108.tiff", p7, height = 6, width = 12, dpi = 600, compression = "lzw")
(p8 <- FeaturePlot_scCustom(subset(IAV_delNS1_control_cells, donor %in% c("AM101", "AM102")), split.by = "donor", features = "percent.viral", min.cutoff = "q10", na_cutoff = 0.5, pt.size = 0.6, order = T, reduction = "umap.harmony_donor") + xlab("umap1") + ylab("umap2"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content_donors101_102.pdf", p8, height = 6, width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content_donors101_102.tiff", p8, height = 6, width = 12, dpi = 600, compression = "lzw")
(p9 <- FeaturePlot_scCustom(subset(IAV_delNS1_control_cells, donor %in% c("AM107", "AM108")), split.by = "donor", features = "percent.viral", min.cutoff = "q10", na_cutoff = 0.5, pt.size = 0.6, order = T, reduction = "umap.harmony_donor") + xlab("umap1") + ylab("umap2"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content_donors107_108.pdf", p9, height = 6, width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_viral_content_donors107_108.tiff", p9, height = 6, width = 12, dpi = 600, compression = "lzw")
(p10 <- DimPlot(subset(IAV_delNS1_control_cells, donor %in% c("AM101", "AM102")), split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T, label = T) + xlab("umap1") + ylab("umap2") + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_donors101_102.pdf", p10, height = 6, width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_donors101_102.tiff", p10, height = 6, width = 12, dpi = 600, compression = "lzw")
(p11 <- DimPlot(subset(IAV_delNS1_control_cells, donor %in% c("AM107", "AM108")), split.by = "donor", reduction = "umap.harmony_donor", pt.size = 1, shuffle = T, label = T) + xlab("umap1") + ylab("umap2") + theme(legend.position = "NULL"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_donors107_108.pdf", p11, height = 6, width = 12)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_leiden_clusters_donors107_108.tiff", p11, height = 6, width = 12, dpi = 600, compression = "lzw")
(p12 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "celltype_celltypist_less_granular", shuffle = T, pt.size = 0.5))+ xlab("umap1") + ylab("umap2")
(p12_no_legend <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "celltype_celltypist_less_granular", shuffle = T, pt.size = 0.5) + xlab("umap1") + ylab("umap2")+ theme(legend.position = "none"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/celltypist_unsplit_less_granular.pdf", p12, height = 8, width = 10)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/celltypist_unsplit_less_granular.tiff", p12, height = 8, width = 10, dpi = 600, compression = "lzw")
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/celltypist_unsplit_less_granular-no_legend.pdf", p12_no_legend, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/celltypist_unsplit_less_granular_no_legend.tiff", p12_no_legend, height = 8, width = 8, dpi = 600, compression = "lzw")
(p13 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "donor", pt.size = 0.5, shuffle = T) + xlab("umap1") + ylab("umap2") + ggtitle("Donor"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_all_donors.pdf", p13, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/Cellranger_all_donors.tiff", p13, height = 8, width = 8, dpi = 600, compression = "lzw")
(p14 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "donor", pt.size = 0.5, shuffle = T) + xlab("umap1") + ylab("umap2") + ggtitle("Donor"))
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_leiden_donor_unsplit.pdf", p14, height = 8, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_leiden_clusters_unsplit.tiff", p14, height = 8, width = 8, dpi = 600, compression = "lzw")
# Cytokines
#Type I IFNs
(cellranger_IFNB1_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNB1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNA1_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNA1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNA2_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNA2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNA8_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNA8", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNA13_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNA13", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNA14_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNA14", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFNE_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNE", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

#Type II IFN
(cellranger_IFNG_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNG", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

#Type III IFNs
(cellranger_IFNL1_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNL1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
# (cellranger_IFNL2_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNL2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2")) #Not found
# (cellranger_IFNL3_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IFNL3", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2")) #Not found

#Interleukins & other cytokines
(cellranger_IL6_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IL6", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IL10_plot <- FeaturePlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", features = "IL10", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IL12A_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IL12A", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
# (cellranger_IL12B_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IL12B", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2")) # Not found
(cellranger_IL27_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "IL27", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_EBI3_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "EBI3", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_TNFa_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "TNF", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_TNFSF10_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "TNFSF10", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_TNFSF18_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "TNFSF18", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

#Chemokines
(cellranger_CCL2_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL3_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL3", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
# (cellranger_CCL3L3_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL3L3", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL4_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL4", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL4L2_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL4L2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL7_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL7", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL8_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL8", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CCL20_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CCL20", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CXCL10_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CXCL10", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_CXCL11_plot <- FeaturePlot_scCustom(IAV_delNS1_control_cells, reduction = "umap.harmony_donor", features = "CXCL11", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

#ISGs / PRR-driven gene induction
(cellranger_IFIT1_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "IFIT1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFIT2_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "IFIT2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_ISG15_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "ISG15", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_OAS1_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "OAS1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_GBP1_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "GBP1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_RSAD2_plot <- FeaturePlot_scCustom(IFNB1_nonproducers, reduction = "umap.harmony_donor", features = "RSAD2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

(cellranger_IFIT1_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "IFIT1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_IFIT2_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "IFIT2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_ISG15_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "ISG15", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_OAS1_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "OAS1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_GBP1_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "GBP1", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))
(cellranger_RSAD2_controlcells_plot <- FeaturePlot_scCustom(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), reduction = "umap.harmony_donor", features = "RSAD2", order = T, pt.size = 0.6, layer = "data") + xlab("umap1") + ylab("umap2"))

all_objects <- ls()
(plots_to_save <- grep("plot$", all_objects, value = T))
for (i in seq_along(plots_to_save)) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new//",plots_to_save[i],".pdf"), get(plots_to_save[i]), height = 8, width = 8)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_IAV_delNS1_control_samples_new/",plots_to_save[i],".tiff"), dpi = 600, get(plots_to_save[i]), height = 8, width = 8, compression = "lzw")
}

# GO-analysis of DEGs ####
library("clusterProfiler")
library("org.Hs.eg.db")
library("AnnotationHub")
library("DOSE")
library("pathview")
library("ensembldb")

# Load calculated DEGs, here from seurat_all_filtered_viralgenesomitted
DEGs <- list.files("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/", pattern = "[0-9].csv")
DEGs_SeV <- list.files("/home/abb/am_single_cell_seq/results/AM120_121_123_125/DEGs/percentmt_percentviral_regressed/harmony_donor/", pattern = "[0-9].csv")
DEGs_list <- list()
DEGs_list_SeV <- list()
DEGs_up_list <- list()
DEGs_down_list <- list()

for (i in DEGs) {
  DEGs_list[[sub(pattern = ".csv", replacement = "", i)]] <- utils::read.csv2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/", i))
  # assign(x = sub(pattern = ".csv", replacement = "", i), value = utils::read.csv2(paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/", i)))
}

for (i in DEGs_SeV) {
  DEGs_list_SeV[[sub(pattern = ".csv", replacement = "", i)]] <- utils::read.csv2(paste0("/home/abb/am_single_cell_seq/results/AM120_121_123_125/DEGs/percentmt_percentviral_regressed/harmony_donor/", i))
}

# Get upregulated genes from each DEG list
for (i in seq_along(DEGs_list)) {
  DEGs_up_list[[names(DEGs_list[i])]] <- dplyr::filter(DEGs_list[[i]], avg_log2FC > 0)
  # assign(x = paste0("up_", sub(pattern = ".csv", replacement = "", i)), dplyr::filter(get(sub(pattern = ".csv", replacement = "", i)), avg_log2FC > 0))
}
# Get downregulated genes from each DEG list
for (i in seq_along(DEGs_list)) {
  DEGs_down_list[[names(DEGs_list[i])]] <- dplyr::filter(DEGs_list[[i]], avg_log2FC < 0)
  # assign(x = paste0("down_", sub(pattern = ".csv", replacement = "", i)), dplyr::filter(get(sub(pattern = ".csv", replacement = "", i)), avg_log2FC < 0))
}

# Load human ENSEMBL database (doesn't have release 113 atm, uses 111). Version 111 = human_ens[["AH116291"]] --- Version 98 (Corresponding to the 10X reference version) = human_ens[["AH75011"]]
ah <- AnnotationHub()
(human_ens <- query(ah, c("Homo sapiens", "EnsDb", "98")))
human_ens <- human_ens[["AH116291"]]
gene_annotations <- ensembldb::genes(human_ens, return.type = "data.frame") %>% 
  dplyr::select(gene_id, gene_name, entrezid, gene_biotype) %>% 
  dplyr::filter(gene_name %in% rownames(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved))

# Remove entrez IDs if there are more than one for each gene
gene_annotations$entrezid <- map(gene_annotations$entrezid, 1) %>% unlist()
# Remove genes that have duplicated ENSEMBL IDs
non_duplicated_genes <- which(duplicated(gene_annotations$gene_name) == F)
gene_annotations <- gene_annotations[non_duplicated_genes,]
gene_annotations_test <- gene_annotations[-non_duplicated_genes,]
table(gene_annotations_test$gene_name %in% gene_annotations$gene_name) #Removed genes are still in the gene_annotations table

# Save all genes to test for over-representation of DEGs in certain pathways using hypergeometric test and clusterProfiler
allgenes <- rownames(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved)
# Keep protein coding genes that have a match between the gene symbol from the seurat object gene names and the gene annotation gene symbol
protein_coding_ENSG_genes <- gene_annotations[gene_annotations$gene_name %in% allgenes & gene_annotations$gene_biotype == "protein_coding",]
allgenes_ENSG_names <- gene_annotations[gene_annotations$gene_name %in% allgenes,]


calculate_GO_enrichment_up <- function(DEG_list, ont, universe) {
  up_genes <- dplyr::filter(DEG_list, avg_log2FC > 0)
  sig_DEGs_up <- gene_annotations[gene_annotations$gene_name %in% up_genes$gene,]
  sig_DEGs_up_IDs <- grep("^ENSG", sig_DEGs_up$gene_id, value = T)
  
  ego <- enrichGO(gene = sig_DEGs_up_IDs, 
                  universe = universe, 
                  keyType = "ENSEMBL", 
                  OrgDb = org.Hs.eg.db, 
                  ont = ont, 
                  pAdjustMethod = "BH", 
                  qvalueCutoff = 0.05, 
                  readable = TRUE)
  
  return(ego)
}
calculate_GO_enrichment_down <- function(DEG_list, ont, universe) {
  down_genes <- dplyr::filter(DEG_list, avg_log2FC < 0)
  sig_DEGs_up <- gene_annotations[gene_annotations$gene_name %in% down_genes$gene,]
  sig_DEGs_up_IDs <- grep("^ENSG", sig_DEGs_up$gene_id, value = T)
  
  ego <- enrichGO(gene = sig_DEGs_up_IDs, 
                  universe = universe, 
                  keyType = "ENSEMBL", 
                  OrgDb = org.Hs.eg.db, 
                  ont = ont, 
                  pAdjustMethod = "BH", 
                  qvalueCutoff = 0.05, 
                  readable = TRUE)
  
  return(ego)
}
calculate_GO_enrichment_all <- function(DEG_list) {
  sig_DEGs <- DEG_list$gene[DEG_list$gene %in% gene_annotations$gene_name]
  sig_DEGs <- gene_annotations$gene_id[gene_annotations$gene_name %in% DEG_list$gene]
  sig_DEGs_ENSEMBL_ID <- grep("^ENSG", sig_DEGs, value = T)
  
  ego <- enrichGO(gene = sig_DEGs_ENSEMBL_ID, 
                  universe = gene_annotations$gene_id, 
                  keyType = "ENSEMBL", 
                  OrgDb = org.Hs.eg.db, 
                  ont = "BP", 
                  pAdjustMethod = "BH", 
                  qvalueCutoff = 0.05, 
                  readable = TRUE)
  
  return(ego)
}

DEG_list <- grep("DEGs_cluster_[0-9]+", ls(), value = T) %>% gtools::mixedsort()

#Sort DEG lists
DEGs_list_pval_sorted <- list()
for (i in seq_along(DEGs_list)) {
  list <- DEGs_list[[i]] %>% arrange(p_val_adj)
  DEGs_list_pval_sorted[[names(DEGs_list)[i]]] <- list
}
DEGs_list_pval_sorted <- DEGs_list_pval_sorted[gtools::mixedsort(names(DEGs_list_pval_sorted))]
GO_enrich_up <- list()

DEGs_list_pval_sorted_SeV <- list()
for (i in seq_along(DEGs_list_SeV)) {
  list <- DEGs_list_SeV[[i]] %>% arrange(p_val_adj)
  DEGs_list_pval_sorted_SeV[[names(DEGs_list_SeV)[i]]] <- list
}
DEGs_list_pval_sorted_SeV <- DEGs_list_pval_sorted_SeV[gtools::mixedsort(names(DEGs_list_pval_sorted_SeV))]
GO_enrich_up_SeV <- list()
GO_enrich_up <- list()

for (i in seq_along(DEGs_list_pval_sorted)) {
  GO_enrich_up[[paste0("GO_biological_process_upregulated_genes",names(DEGs_list_pval_sorted)[i])]] <- calculate_GO_enrichment_up(DEGs_list_pval_sorted[[i]], ont = "BP", universe = protein_coding_ENSG_genes$gene_id)
  # assign(paste0("GOenrich_cluster_",i,"_up"), calculate_GO_enrichment_up(get(DEGs_list_pval_sorted[i]), ont = "BP", universe = protein_coding_ENSG_genes$gene_id))
  # assign(paste0("GOenrich_cluster_",i,"_down"), calculate_GO_enrichment_down(get(DEG_list[i])))
  # assign(paste0("GOenrich_cluster_",i,"_all"), calculate_GO_enrichment_all(get(DEG_list[i])))
}
GO_enrich_down <- list()
for (i in seq_along(DEGs_list_pval_sorted)) {
  GO_enrich_down[[paste0("GO_biological_process_downregulated_genes_",names(DEGs_list_pval_sorted)[i])]] <- calculate_GO_enrichment_down(DEGs_list_pval_sorted[[i]], ont = "BP", universe = protein_coding_ENSG_genes$gene_id)
  # assign(paste0("GOenrich_cluster_",i,"_down"), calculate_GO_enrichment_down(get(DEG_list[i]), ont = "BP", universe = protein_coding_ENSG_genes$gene_id))
  # assign(paste0("GOenrich_cluster_",i,"_down"), calculate_GO_enrichment_down(get(DEG_list[i])))
  # assign(paste0("GOenrich_cluster_",i,"_all"), calculate_GO_enrichment_all(get(DEG_list[i])))
}

save_path = "/home/abb/am_single_cell_seq/results/AM120_121_123_125/GOenrichment/Fixed_size/"
goenrich_objects <- grep("^GOenrich", ls(), value = T) %>% gtools::mixedsort()
failed_plots <- list()

for (i in names(GO_enrich_up_SeV)) {
  tryCatch({
    plot_to_save <- dotplot(GO_enrich_up_SeV[[i]], showCategory = 50)
    ggsave2(filename = paste0(save_path, i, ".pdf"), plot = plot_to_save, height = 30, width = 10)
  }, error = function(e) {
    message(paste("Failed to generate plot for:", i))
    failed_plots <<- c(failed_plots, i)  # Store the failed object name
  })
}

(plot_to_save <- dotplot(GO_enrich_up_SeV[["GO_biological_process_upregulated_genesDEGs_cluster_12"]], showCategory = 50))
ggsave2(filename = paste0(save_path, "GO_biological_process_upregulated_genesDEGs_cluster_12", ".pdf"), plot = plot_to_save, height = 20, width = 10)

# Print summary of failed plots
if (length(failed_plots) > 0) {
  message("The following plots could not be generated: ", paste(failed_plots, collapse = ", "))
} else {
  message("All plots were generated successfully!")
}

# IAV Segments per cell ----
IAV_segment_data <- FetchData(seurat_all_filtered_viralgenesomitted, assay = "RNA", layer = "counts", vars = c(grep("^FLUAV", rownames(seurat_all_filtered_viralgenesomitted), value = T)))
meta <- seurat_all_filtered_viralgenesomitted@meta.data

table(rownames(meta) == rownames(seurat_all_filtered_viralgenesomitted@meta.data))

IAV_segment_data$segment_1_expressed <- ifelse(IAV_segment_data$FLUAVs1gp1 > 0, 1, 0)
IAV_segment_data$segment_2_expressed <- ifelse(IAV_segment_data$FLUAVs2gp1 > 0, 1, 0)
IAV_segment_data$segment_3_expressed <- ifelse(IAV_segment_data$FLUAVs3gp1 > 0, 1, 0)
IAV_segment_data$segment_4_expressed <- ifelse(IAV_segment_data$FLUAVs4gp1 > 0, 1, 0)
IAV_segment_data$segment_5_expressed <- ifelse(IAV_segment_data$FLUAVs5gp1 > 0, 1, 0)
IAV_segment_data$segment_6_expressed <- ifelse(IAV_segment_data$FLUAVs6gp1 > 0, 1, 0)
IAV_segment_data$segment_7_expressed <- ifelse(IAV_segment_data$FLUAVs7gp1 > 0 | IAV_segment_data$FLUAVs7gp2 > 0, 1, 0)
IAV_segment_data$segment_8_expressed <- ifelse(IAV_segment_data$FLUAVs8gp1 > 0 | IAV_segment_data$FLUAVs8gp2 > 0, 1, 0)

IAV_segment_data$segments_expressed <- 
  IAV_segment_data$segment_1_expressed +
  IAV_segment_data$segment_2_expressed +
  IAV_segment_data$segment_3_expressed + 
  IAV_segment_data$segment_4_expressed + 
  IAV_segment_data$segment_5_expressed + 
  IAV_segment_data$segment_6_expressed + 
  IAV_segment_data$segment_7_expressed + 
  IAV_segment_data$segment_8_expressed

meta_modified <- cbind(meta,IAV_segment_data[,11:19])

seurat_all_filtered_viralgenesomitted@meta.data <- meta_modified

FeaturePlot(seurat_all_filtered_viralgenesomitted, reduction = "umap.harmony_donor", split.by = "segments_expressed", features = c("IL6"), order = T, max.cutoff = "q95")
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted/IAV_segments_IL6_production.pdf")
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted/IAV_segments_IL6_production.tiff", compression = "lzw")

#Cells with IAV segments not with IAV or delNS1 treatments
contaminated_cells_question_mark <- Cells(subset(seurat_all_filtered_viralgenesomitted, subset = treatment %in% c("control", "IFNA2", "IFNL1") & segments_expressed > 0))
IAV_expression_in_non_IAV_cells <- DimPlot(seurat_all_filtered_viralgenesomitted, reduction = "umap.harmony_donor", cells.highlight = contaminated_cells_question_mark, split.by = "donor", ncol = 2) + ggtitle("Highlighted cells are control, IFNA2 or IFNL1 cells expressing IAV segments") | DimPlot(seurat_all_filtered_viralgenesomitted, reduction = "umap.harmony_donor")

#Plots...
IAV_segments_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted, features = "segments_expressed", group.by = "treatment", split.by = "donor") + ggtitle("IAV dataset - expression of IAV segments")
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segment_analysis/IAV_segment_expression_violinplot.pdf", IAV_segments_plot)
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segment_analysis/IAV_segment_expression_violinplot.tiff", IAV_segments_plot, compression = "lzw")

IAV_segments_dimplot <- DimPlot(seurat_all_filtered_viralgenesomitted, reduction = "umap.harmony_donor", group.by = "treatment", split.by = "segments_expressed", ncol = 3) + ggtitle("Number of IAV segments expressed")
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segment_analysis/IAV_segment_expression_dimplot.pdf", IAV_segments_dimplot)
ggsave2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segment_analysis/IAV_segment_expression_dimplot.tiff", IAV_segments_dimplot, compression = "lzw")

DimPlot(subset(seurat_all_filtered_viralgenesomitted, segments_expressed >= 5), reduction = "umap.harmony_donor", group.by = "treatment", split.by = "segments_expressed", ncol = 2) + ggtitle("Number of IAV segments expressed (>= 5)")

IAV_segment_data <- FetchData(seurat_all_filtered_viralgenesomitted, assay = "RNA", layer = "counts", vars = c("donor", "treatment", grep("^FLUAV", rownames(seurat_all_filtered_viralgenesomitted), value = T)))

(FLUAVs1gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs1gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs2gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs2gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs3gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs3gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs4gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs4gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs5gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs5gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs6gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs6gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs7gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs7gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs7gp2_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs7gp2+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs8gp1_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs8gp1+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))
(FLUAVs8gp2_expression_plot_log <- ggplot(data = IAV_segment_data, aes(x = FLUAVs8gp2+1, fill = donor)) + geom_histogram() + scale_y_log10() + scale_x_log10() + facet_wrap("treatment"))

(FLUAVs1gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs1gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs2gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs2gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs3gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs3gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs4gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs4gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs5gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs5gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs6gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs6gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs7gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs7gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs7gp2_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs7gp2+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs8gp1_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs8gp1+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))
(FLUAVs8gp2_expression_plot <- ggplot(data = IAV_segment_data, aes(x = FLUAVs8gp2+1, fill = donor)) + geom_histogram() + facet_wrap("treatment"))

all_objects <- ls()
FLUAV_plots_to_save <- grep("FLUAVs[0-9]gp[0-9]_expression_plot", all_objects, value = T)
for (i in seq_along(FLUAV_plots_to_save)) {
  ggsave2(filename = paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segments_analysis/",FLUAV_plots_to_save[i],".pdf"),get(FLUAV_plots_to_save[i]))
  ggsave2(filename = paste0("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/IAV_segments_analysis/",FLUAV_plots_to_save[i],".tiff"),get(FLUAV_plots_to_save[i]), compression = "lzw")
}




# Manual annotation ----
## Control cells ----
control_cells_IAV <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control")
control_cells_SeV <- subset(seurat_all_filtered_nodiABZI_SevPosControlRemoved, treatment == "control")

seurat_all_filtered_nodiABZI_SevPosControlRemoved$dataset <- "SeV"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$dataset <- "IAV"

merged <- merge(seurat_all_filtered_nodiABZI_SevPosControlRemoved, y = seurat_all_filtered_viralgenesomitted_IAVposIFNremoved)
merged <- subset(merged, treatment == "control")

#Extract count matrices for celltypist
control_cells_expression_matrix_raw <- merged@assays$RNA$counts %>% data.frame()
control_cells_expression_matrix_SCT <- merged@assays$SCT$counts %>% data.frame()

write_csv2(x = control_cells_expression_matrix_raw, file = "/faststorage/project/am_single_cell_seq/results/all_donors/count_matrices_and_other_raw_exports_from_seurat/control_cells_all_donors_raw_counts.csv")
write_csv2(x = control_cells_expression_matrix_SCT, file = "/faststorage/project/am_single_cell_seq/results/all_donors/count_matrices_and_other_raw_exports_from_seurat/control_cells_all_donors_SCT_counts.csv")

#Check for viral transcripts
viral_transcripts <- FetchData(merged, vars = c(grep("^FLUAV|^SeV", rownames(merged), value = T), "donor"), assay = "RNA")
head(viral_transcripts)
colSums(viral_transcripts[,1:ncol(viral_transcripts)-1])

merged[["RNA"]] <- JoinLayers(merged[["RNA"]], assay = "RNA")
merged <- SCTransform(merged, vars.to.regress = c("percent.mt", "dataset"), method = "poisson", variable.features.n = 5000, return.only.var.genes = FALSE)
merged <- RunPCA(merged)
pct <- merged[["pca"]]@stdev / sum(merged[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
co1 <- which(cumu > 90 & pct < 5)[1]
co2 <- sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = T)[1] + 1
min.pc <- min(co1, co2)
merged <- RunUMAP(merged, dims = 1:min.pc, n.components = 3L)
merged <- FindNeighbors(merged, dims = 1:min.pc)
merged <- FindClusters(merged, method = "igraph", algorithm = 4, cluster.name = "clusters.unintegrated")
# UMAP, clustering, harmony, new UMAP with integration, new clustering after integration:
# Harmony only donor
merged <- RunHarmony(merged, group.by.vars = c("donor"), 
                     reduction = "pca", assay.use = "SCT", reduction.save = "harmony_donor", kmeans_init_nstart=20, kmeans_init_iter_max=5000,
                     ncores = 8, plot_convergence = T, lambda = NULL)
merged <- RunUMAP(merged, reduction = "harmony_donor", dims = 1:min.pc, reduction.name = "umap.harmony_donor", n.components = 3L)
merged <- FindNeighbors(merged, reduction = "harmony_donor", dims = 1:min.pc)
merged <- FindClusters(merged, method = "igraph", resolution = 0.6, algorithm = 4, cluster.name = "clusters.harmony_donor")

# Airspace Macrophages and Monocytes Exist in Transcriptionally Distinct Subsets in Healthy Adults https://doi.org/10.1164/rccm.202005-1989OC

macrophage_genes <- c("MRC1", "HLA-DRA", "CD68", "FABP4", "PPARG")
monocyte_like_AMs <- c("MARCO", "VSIG4", "PPARG", "CLEC5A", "CCR2", "CSF1R")
m0_genes <- c("MRC1","FBP1","MCEMP1","AQP3","RGCC","INHBA","STXBP2","RETN","CYBB","HBEGF","CRIP1","FN1")
m1_genes <- c("IGF1","IFI27","ITIH5","C8B","INHBA","SLC19A3","FBN1","IGFBP2","ALAS1","HP","VGLL3","GNG11")
m2_genes <- c("LYZ","FTL","CFD","PLTP","CTSS","CXCR4","PSAP","BLVRB","EEF1B2","ZFAS1","LRP1","NUPR1","EIF1","APOE","FABP4","AC020656.1","CSTA","PABPC4","ADA2","APOC1")
m3_genes <- c("CCL18","CD63","CSTB","MARCO","ACP5","OTOA","TXN","APOE","ATP6V1F","AKR1C3","GCHFR","FABP3","LGALS3","PRDX1","DBI","GPNMB","APOC1","CD9","HES2","HEXB")
m4_genes <- c("GDF15","ZFAS1","LINC02154","MALAT1","ZMAT3","CDKN1A","ATF4","KLF6","DDIT3","SNHG12","MDM2","NEAT1")
m5_genes <- c("MARCKS","TNFAIP6","CXCL10","CCL4","SLC39A8","CCL20","SLAMF7","CCL4L2","TNIP3","SOD2","PSTPIP2","CXCL8","CCL3","GCH1","CCL3L1","ICAM1","IL4I1","GBP1","RELB","GBP5")
m6_genes <- c("MT1X","MT1M","MT1G","MT1E","MT1H","MT2A","MT1F","MT1A","SLC30A1","HMOX1")
m7_genes <- c("FTL","SERF2","FTH1","CD74","BRSK1","SH3BGRL3","PFN1","YBX1","C1orf56","S100A10","LRRC75A","CSTB","SET","MSR1","PHKG1")
m8_genes <- c("RSAD2","CMPK2","ISG20","IFIT1","ISG15","CXCL10","IFI44L","MX1","NEXN","IFIT2","NT5C3A","IFIT3","HERC5","IFITM3","OAS2","TNFSF10","IFIH1","USP18","DDX58","EPSTI1")
m9_genes <- c("GRN","CYBA","HLA-DQB1","MARCO","CTSD","CTSS","HLA-DRB1","HLA-DPA1","LRP1","CTSC","PSAP","MALAT1","HLA-DRA","HLA-DRB5","APLP2","NEAT1","HLA-B","PTPRC","CD74","TMBIM6")

mo0 <- c("MARCO","UBB","APOC1","GRN","SERPINA1","PPARG","MCEMP1","ALDH2","GLRX","ALOX5AP","CXCL16","VSIG4","S100A9","FTL","GCHFR","LRPAP1","MGST3","CTSD","RETN","GLIPR2")
mo1 <- c("CCR2","S100A10","TYMP","CD44","EMP3","EMP1","VSIR","CLEC5A","SLC25A37","NEAT1","ANXA1","PLXDC2","CKLF","H3F3B","UBC","LIMS1","CLEC10A","C15orf48","CLEC12A","CALM1")
mo2 <- c("SELENOP","FOLR2","CCL13","SLC40A1","RNASE1","A2M","MARCKS","LGMN","GAL3ST4","PLTP","LILRB5","PSAP","MAF","CMKLR1","DAB2","ZFP36L1","LHFPL2","CTSB","TRIM47","ADORA3")
mo3 <- c("CD1C","CD1E","FCER1A","PKIB","CCL17","CCR6","SLC38A1","LGALS2","PPP1R14A","CST7","PLD4","HLA-DOB","C12orf75","ADAM19","P2RY14","GNAO1","GPR183","CCL22","CLEC10A","HLA-DQA1")
mo4 <- c("CLEC9A","DNASE1L3","BTLA","CLNK","CADM1","SNX22","FLT3","ENPP1","C1orf21","ZEB1","IDO1","FBXO27","TLR10","GNAO1","CXCR3","CCND1","LAG3","MYBL1","RAMP1","PPM1J")

mould_am_genes <- list(m0_genes, m1_genes, m2_genes, m3_genes, m4_genes, m5_genes, m6_genes, m7_genes, m8_genes, m9_genes)
names(mould_am_genes) <- c("m0_genes", "m1_genes", "m2_genes", "m3_genes", "m4_genes", "m5_genes", "m6_genes", "m7_genes", "m8_genes", "m9_genes")

mould_monocyte_genes <- list(mo0, mo1, mo2, mo3, mo4)
names(mould_monocyte_genes) <- c("mo0", "mo1", "mo2", "mo3", "mo4")

merged <- AddModuleScore(object = merged, features = mould_am_genes, name = "Mould_Janssen_2020_et_al_am_genes_")
merged <- AddModuleScore(object = merged, features = mould_monocyte_genes, name = "Mould_Janssen_2020_et_al_monocyte_genes_")

(Mould_Janssen_2020_et_al_am_genes_m0_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_1", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m1_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_2", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m2_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_3", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m3_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_4", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m4_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_5", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m5_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_6", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m6_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_7", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m7_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_8", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m8_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_9", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_am_genes_m9_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_am_genes_10", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(dotplot_Mould_Janssen_am_genes_plot <- DotPlot(merged, group.by = "clusters.harmony_donor", features = c("Mould_Janssen_2020_et_al_am_genes_1", "Mould_Janssen_2020_et_al_am_genes_2", "Mould_Janssen_2020_et_al_am_genes_3", "Mould_Janssen_2020_et_al_am_genes_4", "Mould_Janssen_2020_et_al_am_genes_5", "Mould_Janssen_2020_et_al_am_genes_6", "Mould_Janssen_2020_et_al_am_genes_7", "Mould_Janssen_2020_et_al_am_genes_8", "Mould_Janssen_2020_et_al_am_genes_9", "Mould_Janssen_2020_et_al_am_genes_10")) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))

(Mould_Janssen_2020_et_al_monocyte_genes_mo0_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_monocyte_genes_1", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_monocyte_genes_mo1_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_monocyte_genes_2", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_monocyte_genes_mo2_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_monocyte_genes_3", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_monocyte_genes_mo3_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_monocyte_genes_4", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Mould_Janssen_2020_et_al_monocyte_genes_mo4_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Mould_Janssen_2020_et_al_monocyte_genes_5", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(dotplot_Mould_Janssen_monocyte_genes_plot <- DotPlot(merged, group.by = "clusters.harmony_donor", features = c("Mould_Janssen_2020_et_al_monocyte_genes_1", "Mould_Janssen_2020_et_al_monocyte_genes_2", "Mould_Janssen_2020_et_al_monocyte_genes_3", "Mould_Janssen_2020_et_al_monocyte_genes_4", "Mould_Janssen_2020_et_al_monocyte_genes_5")) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))

(dotplot_am_genes <- DotPlot(merged, features = macrophage_genes))

#The Transcriptional and Phenotypic Characteristics that Define Alveolar Macrophage Subsets in Acute Hypoxemic Respiratory Failure https://doi.org/10.1038/s41467-023-43223-0
CD163_LGMN <- c("RNASE1","LGMN","CCL13","HMOX1","CCL2","CTSL","PLTP","SPP1","CD163","FOLR2","MARCKS","STAB1","CTSB","F13A1","CTSD","HSPA5","GLUL","TGFBI","PLA2G7","CALR")
FCN1_cells <- c("FCN1","RETN","LYZ","CORO1A","LST1","VSIR","VCAN","AIF1","FOS","ASGR1","LSP1","ZFP36","S100A4","RPL35A","RPS24","RPS3A","RPL41","CCR2","RPL18","ARHGDIB")
Intermediate <- c("APOC1","GCHFR","ACP5","FBP1","APOE","VSIG4","C1QA","AGRP","CYP27A1","MARCO","LTA4H","TREM2","AC009093.3","ALDH2","C1QC","C1QB","UBB","MGST3","CD68","GRN")
Mature <- c("FABP4","IFI27","SERPING1","C1QB","RBP4","CCL18","C1QA","CES1","NUPR1","C1QC","FN1","AC026369.3","LGALS3BP","AC009093.3","INHBA","APOC1","PHLDA3","PDLIM1","TFRC","ALDH2")
Inflammatory <- c("S100A12","S100A9","S100A8","IL1B","CCL3L3","G0S2","CXCL8","CCL3","TIMP1","CCL4L2","CCL4","SOD2","EREG","NLRP3","PTGS2","SERPINB2","CCL7","NFKBIA","SRGN","CD300E")
IFN_related <- c("CXCL10","CCL8","ISG15","IFIT2","MX1","IFIT1","IFIT3","RSAD2","TNFSF10","IFITM1","IFITM3","GBP1","HERC5","RNF213","MX2","APOBEC3A","EPSTI1","TNFSF13B","IRF7","OAS1")
Matricellular <- c("SPP1","CHIT1","LPL","CD9","CHI3L1","MMP7","GSN","TREM2","LIPA","MATK","LINC02345","FABP3","FBP1","SPARC","CAMK1","SDC2","A2M","GPNMB","PLA2G7","MFSD12")
DCs <- c("CCL17","CD1C","WFDC21P","S100B","CST7","HLA-DQA1","RGS1","IFITM1","NAPSB","HLA-DPB1","GPR183","HLA-DQB1","HLA-DPA1","CD1E","PPP1R14A","FCER1A","CLEC10A","ARL4C","CD74","PKIB")
Metallothionein <- c("MT1G","MT2A","MT1X","MT1H","MT1F","MT1E","MT1M","MT1L","TPT1","RPS26","MIF","RGCC","OLR1","THBS1","HCST","IL1B","RPL13P12","BTG1","ACP5","ZFP36")

genes <- list(CD163_LGMN, FCN1_cells, Intermediate, Mature, Inflammatory, IFN_related, Matricellular, DCs, Metallothionein)
names(genes) <- c("CD163_LGMN", "FCN1_cells", "Intermediate", "Mature", "Inflammatory", "IFN_related", "Matricellular", "DCs", "Metallothionein")

merged <- AddModuleScore(object = merged, features = genes, name = "Morell_Mikacenic_et_al_")

(Morell_Mikacenic_et_al_CD163_LGMN_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_1", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_FCN1_cells_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_2", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_Intermediate_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_3", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_Mature_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_4", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_Inflammatory_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_5", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_IFN_related_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_6", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_Matricellular_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_7", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_DCs_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_8", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(Morell_Mikacenic_et_al_Metallothionein_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Morell_Mikacenic_et_al_9", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))
(dotplot_Morell_Mikacenic_plot <- DotPlot(merged, group.by = "clusters.harmony_donor", features = c("Morell_Mikacenic_et_al_1", "Morell_Mikacenic_et_al_2", "Morell_Mikacenic_et_al_3", "Morell_Mikacenic_et_al_4", "Morell_Mikacenic_et_al_5", "Morell_Mikacenic_et_al_6", "Morell_Mikacenic_et_al_7", "Morell_Mikacenic_et_al_8", "Morell_Mikacenic_et_al_9")) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))

#A Novel MIP-1–Expressing Macrophage Subtype in BAL Fluid from Healthy Volunteers 10.1165/rcmb.2021-0123OC
MIP1 <- c("CCL4", "CCL3", "CXCL10", "CCL20", "CCL4L2", "SOD2", "CXCL8", "NFKBIA", "PNRC1", "CXCL3")
merged <- AddModuleScore(object = merged, features = MIP1, name = "Reyfman_Winter_2022_")
(Reyfman_Winter_et_al_2022_MIP1_plot <- FeaturePlot(merged, reduction = "umap.harmony_donor", label = T, features = "Reyfman_Winter_2022_1", max.cutoff = "q95", min.cutoff = "q10", pt.size = 1, order = T))

# ISGs upregulated for IFNA2 ----
ISGs <- c(
  "USP18",
  "IFI44",
  "IFIT1",
  "MX1",
  "IRF7",
  "HERC5",
  "HERC6",
  "MX2",
  "XAF1",
  "HELZ2",
  "OAS2",
  "IFIT3",
  "IFIT2",
  "CMPK2",
  "IFI44L",
  "ISG15",
  "NT5C3A",
  "RSAD2"
)
(p1 <- VlnPlot_scCustom(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, 
                        features = ISGs, 
                        group.by = "treatment", 
                        num_columns = 3,
                        colors_use = c("#f3766e", "#a2a637", "#30b77c", "#38ace2", "#bd77b2"),
                        pt.size = 0))
p1
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Violin_plot_ISGs_no_dots_3cols_6rows.pdf", width = 8, height = 15)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Violin_plot_ISGs_no_dots_3cols_6rows.tiff", width = 8, height = 15, compression = "lzw", dpi = 600)

# IFNB1 production relative to IL6 / TNFSF10 ----
## IL6 ----
#Get expression data
IL6_IFNB1_data_IAV <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = treatment %in% c("IAV")), vars = c("IL6", "IFNB1", "treatment", "donor"), 
                                assay = "SCT", layer = "data")
IL6_IFNB1_data_SeV <- FetchData(subset(seurat_all_filtered_nodiABZI_SevPosControlRemoved, subset = treatment == "SeV"), vars = c("IL6", "IFNB1", "treatment", "donor"), 
                                assay = "SCT", layer = "data")

#Add dataset identifier
IL6_IFNB1_data_IAV$dataset <- "IAV"
IL6_IFNB1_data_SeV$dataset <- "SeV"

#Combine the two expression tables
combined_data_IL6 <- rbind(IL6_IFNB1_data_IAV, IL6_IFNB1_data_SeV)

#Remove cells with 0 counts for both IFNB1 & IL6
combined_data_IL6_trimmed <- combined_data_IL6[!(combined_data_IL6$IL6 == 0 & combined_data_IL6$IFNB1 == 0),]

#Calculate ratio (the numbers are log-transformed, so calculating the difference is the same as calculating the ratio and taking the log of that)
combined_data_IL6$il6_ifnb1_ratio <- combined_data_IL6$IL6 - combined_data_IL6$IFNB1
combined_data_IL6_trimmed$il6_ifnb1_ratio <- combined_data_IL6_trimmed$IL6 - combined_data_IL6_trimmed$IFNB1

(IL6_relative_plot <- ggplot(combined_data_IL6_trimmed, aes(x = dataset, y = il6_ifnb1_ratio)) +
    geom_violin(fill = "lightgray") +
    geom_jitter(width = 0.2, alpha = 0.05) +
    theme_classic() +
    labs(y = "log2(IL6 / IFNB1)") +
    geom_hline(yintercept = 0, color = "red") +
    ggtitle("IL6 expression vs. IFNB1 expression") +
    coord_flip())

(IL6_plot <- ggplot(combined_data_IL6_trimmed, aes(x = dataset, y = IL6)) +
    geom_violin(fill = "lightgray") +
    geom_jitter(width = 0.2, alpha = 0.05) +
    theme_classic() +
    labs(y = "IL6") +
    ggtitle("IL6 expression") +
    coord_flip())

combined_data_IL6_trimmed %>%
  group_by(dataset) %>%
  summarise(median_ratio = median(il6_ifnb1_ratio, na.rm = TRUE))

combined_data_IL6_trimmed %>%
  group_by(dataset) %>%
  summarise(median_ratio = mean(il6_ifnb1_ratio, na.rm = TRUE))

## TNFSF10 ----
TNFSF10_IFNB1_data_IAV <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = treatment %in% c("IAV")), vars = c("TNFSF10", "IFNB1", "treatment", "donor"), 
                                    assay = "SCT", layer = "data")
TNFSF10_IFNB1_data_SeV <- FetchData(subset(seurat_all_filtered_nodiABZI_SevPosControlRemoved, subset = treatment == "SeV"), vars = c("TNFSF10", "IFNB1", "treatment", "donor"), 
                                    assay = "SCT", layer = "data")

#Add dataset identifier
TNFSF10_IFNB1_data_IAV$dataset <- "IAV"
TNFSF10_IFNB1_data_SeV$dataset <- "SeV"

#Combine the two expression tables
combined_data_TNFSF10 <- rbind(TNFSF10_IFNB1_data_IAV, TNFSF10_IFNB1_data_SeV)

#Remove cells with 0 counts for both IFNB1 & TNFSF10
combined_data_TNFSF10_trimmed <- combined_data_TNFSF10[!(combined_data_TNFSF10$TNFSF10 == 0 & combined_data_TNFSF10$IFNB1 == 0),]

#Calculate ratio (the numbers are log-transformed, so calculating the difference is the same as calculating the ratio and taking the log of that)
combined_data_TNFSF10$TNFSF10_ifnb1_ratio <- combined_data_TNFSF10$TNFSF10 - combined_data_TNFSF10$IFNB1
combined_data_TNFSF10_trimmed$TNFSF10_ifnb1_ratio <- combined_data_TNFSF10_trimmed$TNFSF10 - combined_data_TNFSF10_trimmed$IFNB1

(TNFSF10_relative_plot <- ggplot(combined_data_TNFSF10_trimmed, aes(x = dataset, y = TNFSF10_ifnb1_ratio)) +
    geom_violin(fill = "lightgray") +
    geom_jitter(width = 0.2, alpha = 0.05) +
    theme_classic() +
    labs(y = "log2(TNFSF10 / IFNB1)") +
    geom_hline(yintercept = 0, color = "red") +
    ggtitle("TNFSF10 expression vs. IFNB1 expression") +
    coord_flip())

(TNFSF10_plot <- ggplot(combined_data_TNFSF10_trimmed, aes(x = dataset, y = TNFSF10)) +
    geom_violin(fill = "lightgray") +
    geom_jitter(width = 0.2, alpha = 0.05) +
    theme_classic() +
    labs(y = "TNFSF10") +
    ggtitle("TNFSF10 expression") +
    coord_flip())

(IFNB1_plot <- ggplot(combined_data_TNFSF10, aes(x = dataset, y = IFNB1)) +
    geom_violin(fill = "lightgray") +
    geom_jitter(width = 0.2, alpha = 0.05) +
    theme_classic() +
    labs(y = "IFNB1") +
    ggtitle("IFNB1 expression") +
    coord_flip())

combined_data_TNFSF10_trimmed %>%
  group_by(dataset) %>%
  summarise(median_ratio = median(TNFSF10_ifnb1_ratio, na.rm = TRUE))

combined_data_TNFSF10_trimmed %>%
  group_by(dataset) %>%
  summarise(median_ratio = mean(TNFSF10_ifnb1_ratio, na.rm = TRUE))

(combined_relative_plot <- IL6_relative_plot | TNFSF10_relative_plot)

plots_to_save_IL6_TNFSF10_IFNB1 <- c("IFNB1_plot", "IL6_plot", "TNFSF10_plot")
for (i in seq_along(plots_to_save_IL6_TNFSF10_IFNB1)) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/",plots_to_save_IL6_TNFSF10_IFNB1[i],"_shorter.pdf"), get(plots_to_save_IL6_TNFSF10_IFNB1[i]), height = 2, width = 2)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/",plots_to_save_IL6_TNFSF10_IFNB1[i],"_shorter.tiff"), dpi = 600, get(plots_to_save_IL6_TNFSF10_IFNB1[i]), height = 2, width = 2, compression = "lzw")
}

ggsave("/faststorage/project/am_single_cell_seq/plots/IL6_TNFSF10_vs_IFNB1_expression.pdf", combined_plot, height = 2, width = 8)
ggsave("/faststorage/project/am_single_cell_seq/plots/IL6_TNFSF10_vs_IFNB1_expression.tiff", combined_plot, height = 2, width = 8, compression = "lzw")


#Expression of IRF3 targets in IFNB1 producers & non-producers
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status <- "non-producer"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0))] <- "producer"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"))] <- "Control"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "IFNA2"))] <- "IFNA2"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$IFNB1_status[Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "IFNL1"))] <- "IFNL1"

(IFNB1_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("IFNB1"), split.by = "IFNB1_status"))
(IFIT1_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("IFIT1"), split.by = "IFNB1_status"))
(IFIT2_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("IFIT2"), split.by = "IFNB1_status"))
(OAS1_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("OAS1"), split.by = "IFNB1_status"))
(ISG15_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("ISG15"), split.by = "IFNB1_status"))
(RSAD2_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, drop = F, features = c("RSAD2"), split.by = "IFNB1_status"))
(GBP1_violin_plot <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = c("GBP1"), split.by = "IFNB1_status"))

all_objects <- ls()
plots_to_save <- grep("violin_plot$", all_objects, value = T)
for (i in seq_along(plots_to_save)) {
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/",plots_to_save[i],".pdf"), get(plots_to_save[i]), height = 8, width = 8)
  ggsave2(paste0("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/",plots_to_save[i],".tiff"), dpi = 600, get(plots_to_save[i]), height = 8, width = 8, compression = "lzw")
}


#Pseudobulk analysis of specific clusters of IAV data ----
meta_columns <- c("treatment", "donor", "clusters.harmony_donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

#Create bulk cells
bulk_data <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "RNA", group.by = c("donor", "treatment", "clusters.harmony_donor"))
Cells(bulk_data) # List cells

# Number of cells by sample and celltype
n_cells <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% 
  dplyr::count(donor, treatment, clusters.harmony_donor) %>% 
  rename("n_cells"="n")

meta_bulk <- left_join(bulk_data@meta.data, n_cells)
rownames(meta_bulk) <- bulk_data$orig.ident
bulk_data@meta.data <- meta_bulk

# Turn condition into a factor
(bulk_data$treatment <- factor(bulk_data$treatment, levels=c("control", "IFNA2", "IFNL1", "IAV", "delNS1")))
# (bulk_data$treatment_group <- factor(ifelse(bulk_data$treatment == "IAV", "IAV", "REST"), levels = c("REST", "IAV")))

# what do the individual treatments contribute with to the DEGs of clusters 5 & 8?
## Cluster 5: ----
bulk_cluster5_IFNA2_IAV <- subset(bulk_data, subset = (clusters.harmony_donor == "5") & (treatment %in% c("IFNA2", "IAV", "delNS1")))

ggplot(bulk_cluster5_IFNA2_IAV@meta.data, aes(x=orig.ident, y=n_cells, fill=treatment)) +
  geom_bar(stat="identity", color="black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(x="Sample name", y="Number of cells") +
  geom_text(aes(label=n_cells), vjust=-0.5)

#Get expression matrix
cluster5_IFNA2_IAV_counts <- FetchData(bulk_cluster5_IFNA2_IAV, layer = "counts", vars=rownames(bulk_cluster5_IFNA2_IAV))

#Create DESeq2 obejct. count matrix is transposed so it fits with what DESeq2 expects
dds_5 <- DESeqDataSetFromMatrix(t(cluster5_IFNA2_IAV_counts),
                                colData = bulk_cluster5_IFNA2_IAV@meta.data,
                                design = ~ 0 + treatment + donor)
dds_5 <- dds[rowSums(counts(dds_5)) >= 10]

#Run DESeq2
dds_5 <- DESeq(dds_5)
resultsNames(dds_5)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

#Get results table & shrunken values
res_IAV_IFNA2 <- results(dds_5, contrast = c("treatment", "IAV", "IFNA2"), alpha = 0.05)
res_IAV_IFNA2_shrunk <- lfcShrink(dds_5, coef = "treatment_IAV_vs_IFNA2", res = res_IAV_IFNA2, type = "apeglm")

#Filter results
res_IAV_IFNA2_shrunk_filtered <- res_IAV_IFNA2_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff)

#Relevel to get values for IFNA2 vs. IAV
dds_5 <- DESeq(dds_5)
resultsNames(dds_5)

#Other approach with a grouped contrast (needs degisn with ~ 0 + condition1 + condition2 etc)
res_IFNA2_vs_IAV_and_delNS1 <- results(dds_5, contrast = list(c("treatmentIFNA2"), c("treatmentIAV", "treatmentdelNS1")), listValues = c(1, -1/2))
res_IFNA2_vs_IAV_and_delNS1_shrunk <- lfcShrink(dds_5, res = res_IFNA2_vs_IAV_and_delNS1, type = "ashr")
res_IFNA2_vs_IAV_and_delNS1_shrunk_filtered <- res_IFNA2_vs_IAV_and_delNS1_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_vs_IAV_5 <- results(dds_5, contrast = list(c("treatmentIFNA2"), c("treatmentIAV")))
res_IFNA2_vs_IAV_5_shrunk <- lfcShrink(dds_5, res = res_IFNA2_vs_IAV_5, type = "ashr")
res_IFNA2_vs_IAV_5_shrunk_filtered <- res_IFNA2_vs_IAV_5_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_vs_delNS1_5 <- results(dds_5, contrast = list(c("treatmentIFNA2"), c("treatmentdelNS1")))
res_IFNA2_vs_delNS1_5_shrunk <- lfcShrink(dds_5, res = res_IFNA2_vs_delNS1_5, type = "ashr")
res_IFNA2_vs_delNS1_5_shrunk_filtered <- res_IFNA2_vs_delNS1_5_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_delNS1_vs_IAV_5 <- results(dds_5, contrast = list(c("treatmentdelNS1"), c("treatmentIAV")))
res_delNS1_vs_IAV_5_shrunk <- lfcShrink(dds_5, res = res_delNS1_vs_IAV_5, type = "ashr")
res_delNS1_vs_IAV_5_shrunk_filtered <- res_delNS1_vs_IAV_5_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

write_csv2(res_IFNA2_vs_IAV_and_delNS1_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster5_DESeq2_DEGs/res_IFNA2_vs_IAV_and_delNS1_shrunk_filtered.csv")
write_csv2(res_IFNA2_vs_IAV_5_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster5_DESeq2_DEGs/res_IFNA2_vs_IAV_5_shrunk_filtered.csv")
write_csv2(res_IFNA2_vs_delNS1_5_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster5_DESeq2_DEGs/res_IFNA2_vs_delNS1_5_shrunk_filtered.csv")
write_csv2(res_delNS1_vs_IAV_5_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster5_DESeq2_DEGs/res_delNS1_vs_IAV_5_shrunk_filtered.csv")
## Cluster 8: ----
bulk_cluster8_IFNA2_IAV <- subset(bulk_data, subset = (clusters.harmony_donor == "8") & (treatment %in% c("IFNA2", "IAV", "delNS1")))

ggplot(bulk_cluster8_IFNA2_IAV@meta.data, aes(x=orig.ident, y=n_cells, fill=treatment)) +
  geom_bar(stat="identity", color="black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(x="Sample name", y="Number of cells") +
  geom_text(aes(label=n_cells), vjust=-0.5)

#Get expression matrix
cluster8_IFNA2_IAV_counts <- FetchData(bulk_cluster8_IFNA2_IAV, layer = "counts", vars=rownames(bulk_cluster8_IFNA2_IAV))

#Create DESeq2 obejct. count matrix is transposed so it fits fawith what DESeq2 expects
dds_8 <- DESeqDataSetFromMatrix(t(cluster8_IFNA2_IAV_counts),
                                colData = bulk_cluster8_IFNA2_IAV@meta.data,
                                design = ~ 0 + treatment + donor)
dds_8 <- dds_8[rowSums(counts(dds_8)) >= 10]

#Run DESeq2
dds_8 <- DESeq(dds_8)
resultsNames(dds_8)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

#Get results table & shrunken values
res_IAV_IFNA2 <- results(dds_8, contrast = c("treatment", "IAV", "IFNA2"), alpha = 0.05)
res_IAV_IFNA2_shrunk <- lfcShrink(dds_8, coef = "treatment_IAV_vs_IFNA2", res = res_IAV_IFNA2, type = "apeglm")

#Filter results
res_IAV_IFNA2_shrunk_filtered <- res_IAV_IFNA2_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff)

#Other approach with a grouped contrast
res_IFNA2_vs_IAV_8_and_delNS1 <- results(dds_8, contrast = list(c("treatmentIFNA2"), c("treatmentIAV", "treatmentdelNS1")), listValues = c(1, -1/2))
res_IFNA2_vs_IAV_8_and_delNS1_shrunk <- lfcShrink(dds_8, res = res_IFNA2_vs_IAV_8_and_delNS1, type = "ashr")
res_IFNA2_vs_IAV_8_and_delNS1_shrunk_filtered <- res_IFNA2_vs_IAV_8_and_delNS1_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_vs_IAV_8 <- results(dds_8, contrast = list(c("treatmentIFNA2"), c("treatmentIAV")))
res_IFNA2_vs_IAV_8_shrunk <- lfcShrink(dds_8, res = res_IFNA2_vs_IAV_8, type = "ashr")
res_IFNA2_vs_IAV_8_shrunk_filtered <- res_IFNA2_vs_IAV_8_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_vs_delNS1_8 <- results(dds_8, contrast = list(c("treatmentIFNA2"), c("treatmentdelNS1")))
res_IFNA2_vs_delNS1_8_shrunk <- lfcShrink(dds_8, res = res_IFNA2_vs_delNS1_8, type = "ashr")
res_IFNA2_vs_delNS1_8_shrunk_filtered <- res_IFNA2_vs_delNS1_8_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_delNS1_vs_IAV_8 <- results(dds_8, contrast = list(c("treatmentdelNS1"), c("treatmentIAV")))
res_delNS1_vs_IAV_8_shrunk <- lfcShrink(dds_8, res = res_delNS1_vs_IAV_8, type = "ashr")
res_delNS1_vs_IAV_8_shrunk_filtered <- res_delNS1_vs_IAV_8_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

write_csv2(res_IFNA2_vs_IAV_8_and_delNS1_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster8_DESeq2_DEGs/res_IFNA2_vs_IAV_and_delNS1_shrunk_filtered.csv")
write_csv2(res_IFNA2_vs_IAV_8_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster8_DESeq2_DEGs/res_IFNA2_vs_IAV_8_shrunk_filtered.csv")
write_csv2(res_IFNA2_vs_delNS1_8_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster8_DESeq2_DEGs/res_IFNA2_vs_delNS1_8_shrunk_filtered.csv")
write_csv2(res_delNS1_vs_IAV_8_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/cluster8_DESeq2_DEGs/res_delNS1_vs_IAV_8_shrunk_filtered.csv")

## Cluster 8 vs. 5 ----
bulk_cluster8_cluster5 <- subset(bulk_data, subset = (clusters.harmony_donor %in% c("8", "5")))
ggplot(bulk_cluster8_cluster5@meta.data, aes(x=clusters.harmony_donor, y=n_cells, fill=treatment)) +
  geom_bar(stat="identity", color="black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(x="Sample name", y="Number of cells") +
  geom_text(aes(label=n_cells), vjust=-0.5)

#Get expression matrix
bulk_cluster8_cluster5_counts <- FetchData(bulk_cluster8_cluster5, layer = "counts", vars=rownames(bulk_cluster8_cluster5))

#Create DESeq2 obejct. count matrix is transposed so it fits fawith what DESeq2 expects
dds_8v5 <- DESeqDataSetFromMatrix(t(bulk_cluster8_cluster5_counts),
                                  colData = bulk_cluster8_cluster5@meta.data,
                                  design = ~ 0 + clusters.harmony_donor + treatment + donor)
dds_8v5 <- dds_8v5[rowSums(counts(dds_8v5)) >= 10]

#Run DESeq2
dds_8v5 <- DESeq(dds_8v5)
resultsNames(dds_8v5)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

res_cluster8_vs_cluster5_1 <- results(dds_8v5, contrast = list(c("clusters.harmony_donor8"), c("clusters.harmony_donor5")), listValues = c(1, -1))
res_cluster8_vs_cluster5_1_shrunk <- lfcShrink(dds_8v5, res = res_cluster8_vs_cluster5_1, type = "ashr")
res_cluster8_vs_cluster5_1_shrunk_filtered <- res_cluster8_vs_cluster5_1_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

#With seurats MAST wrapper
cluster8v5_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "8", ident.2 = "5", test.use = "MAST", latent.vars = "donor")

## All cells ----
#Create pseudobulk
meta_columns <- c("treatment", "donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

#Create bulk cells
bulk_data <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "RNA", group.by = c("donor", "treatment"))
Cells(bulk_data) # List cells

# Number of cells by sample and celltype
n_cells <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% 
  dplyr::count(donor, treatment) %>% 
  rename("n_cells"="n")

#Joining n_cells with rest of meta data table
meta_bulk <- left_join(bulk_data@meta.data, n_cells)
rownames(meta_bulk) <- bulk_data$orig.ident
bulk_data@meta.data <- meta_bulk

# Turn condition into a factor
(bulk_data$treatment <- factor(bulk_data$treatment, levels=c("control", "IFNA2", "IFNL1", "IAV", "delNS1")))
(bulk_data$donor <- factor(bulk_data$donor, levels=c("AM101", "AM102", "AM107", "AM108")))

IAV_delNS1_bulk <- subset(bulk_data, treatment %in% c("IAV", "delNS1"))
droplevels(IAV_delNS1_bulk$treatment)
droplevels(IAV_delNS1_bulk$donor)

ggplot(IAV_delNS1_bulk@meta.data, aes(x=orig.ident, y=n_cells, fill=treatment)) +
  geom_bar(stat="identity", color="black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(x="Sample name", y="Number of cells") +
  geom_text(aes(label=n_cells), vjust=-0.5)

#Get expression matrix
IAV_delNS1_counts <- FetchData(IAV_delNS1_bulk, layer = "counts", vars=rownames(IAV_delNS1_bulk))

#Make DESeq2 object
dds_IAV_delNS1 <- DESeqDataSetFromMatrix(t(IAV_delNS1_counts),
                                         colData = IAV_delNS1_bulk@meta.data,
                                         design = ~ treatment + donor)
dds_IAV_delNS1 <- dds_IAV_delNS1[rowSums(counts(dds_IAV_delNS1)) >= 10]

#Run DESeq2
dds_IAV_delNS1 <- DESeq(dds_IAV_delNS1)
resultsNames(dds_IAV_delNS1)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

#Get results table & shrunken values
res_delNS1_IAV <- results(dds_IAV_delNS1, contrast = c("treatment", "delNS1", "IAV"), alpha = 0.05)
res_delNS1_IAV_shrunk <- lfcShrink(dds_IAV_delNS1, coef = "treatment_delNS1_vs_IAV", res = res_delNS1_IAV, type = "apeglm")
res_delNS1_IAV_shrunk_filtered <- res_delNS1_IAV_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)
write_csv2(res_delNS1_IAV_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/all_cells_IAV_vs_delNS1_DESeq2_DEGs/res_delNS1_IAV_shrunk_filtered.csv")

##IFNA2 different clusters ----
#Create pseudobulk
meta_columns <- c("treatment", "donor", "clusters.harmony_donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

#Create bulk cells
bulk_data <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "RNA", group.by = c("donor", "treatment", "clusters.harmony_donor"))
Cells(bulk_data) # List cells

# Number of cells by sample and celltype
n_cells <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% 
  dplyr::count(donor, treatment, clusters.harmony_donor) %>% 
  rename("n_cells"="n")

#Joining n_cells with rest of meta data table
meta_bulk <- left_join(bulk_data@meta.data, n_cells)
rownames(meta_bulk) <- bulk_data$orig.ident
bulk_data@meta.data <- meta_bulk

# Turn condition into a factor
(bulk_data$treatment <- factor(bulk_data$treatment, levels=c("control", "IFNA2", "IFNL1", "IAV", "delNS1")))
(bulk_data$donor <- factor(bulk_data$donor, levels=c("AM101", "AM102", "AM107", "AM108")))

#Subset to get the data I want
IFNA2_c5_8_7_12_bulk <- subset(bulk_data, clusters.harmony_donor %in% c("5","8","7","12") & treatment == "IFNA2")
droplevels(IFNA2_c5_8_7_12_bulk$treatment)
droplevels(IFNA2_c5_8_7_12_bulk$donor)

ggplot(IFNA2_c5_8_7_12_bulk@meta.data, aes(x=orig.ident, y=n_cells, fill=treatment)) +
  geom_bar(stat="identity", color="black") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  labs(x="Sample name", y="Number of cells") +
  geom_text(aes(label=n_cells), vjust=-0.5)

#Get expression matrix
IFNA2_c5_8_7_12_counts <- FetchData(IFNA2_c5_8_7_12_bulk, layer = "counts", vars=rownames(IFNA2_c5_8_7_12_bulk))

#Make DESeq2 object
dds_IFNA2_c5_8_7_12 <- DESeqDataSetFromMatrix(t(IFNA2_c5_8_7_12_counts),
                                              colData = IFNA2_c5_8_7_12_bulk@meta.data,
                                              design = ~ 0 + clusters.harmony_donor + donor)
dds_IFNA2_c5_8_7_12 <- dds_IFNA2_c5_8_7_12[rowSums(counts(dds_IFNA2_c5_8_7_12)) >= 10]

#Run DESeq2
dds_IFNA2_c5_8_7_12 <- DESeq(dds_IFNA2_c5_8_7_12)
resultsNames(dds_IFNA2_c5_8_7_12)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

#Get results table & shrunken values
#12 vs. rest
res_IFNA2_cluster_12_vs_rest <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor12"), c("clusters.harmony_donor8", "clusters.harmony_donor7", "clusters.harmony_donor5")), listValues = c(1, -1/3))
res_IFNA2_cluster_12_vs_rest_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_12_vs_rest, type = "ashr")
res_IFNA2_cluster_12_vs_rest_shrunk_filtered <- res_IFNA2_cluster_12_vs_rest_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

#5 vs. rest
res_IFNA2_cluster_5_vs_rest <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor5"), c("clusters.harmony_donor8", "clusters.harmony_donor7", "clusters.harmony_donor12")), listValues = c(1, -1/3))
res_IFNA2_cluster_5_vs_rest_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_5_vs_rest, type = "ashr")
res_IFNA2_cluster_5_vs_rest_shrunk_filtered <- res_IFNA2_cluster_5_vs_rest_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_cluster_5_vs_rest_no_12 <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor5"), c("clusters.harmony_donor8", "clusters.harmony_donor7")), listValues = c(1, -1/2))
res_IFNA2_cluster_5_vs_rest_no_12_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_5_vs_rest_no_12, type = "ashr")
res_IFNA2_cluster_5_vs_rest_no_12_shrunk_filtered <- res_IFNA2_cluster_5_vs_rest_no_12_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

#7 vs. rest
res_IFNA2_cluster_7_vs_rest <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor7"), c("clusters.harmony_donor8", "clusters.harmony_donor12", "clusters.harmony_donor5")), listValues = c(1, -1/3))
res_IFNA2_cluster_7_vs_rest_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_7_vs_rest, type = "ashr")
res_IFNA2_cluster_7_vs_rest_shrunk_filtered <- res_IFNA2_cluster_7_vs_rest_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_cluster_7_vs_rest_no_12 <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor7"), c("clusters.harmony_donor8", "clusters.harmony_donor5")), listValues = c(1, -1/2))
res_IFNA2_cluster_7_vs_rest_no_12_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_7_vs_rest_no_12, type = "ashr")
res_IFNA2_cluster_7_vs_rest_no_12_shrunk_filtered <- res_IFNA2_cluster_7_vs_rest_no_12_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

#8 vs. rest
res_IFNA2_cluster_8_vs_rest <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor8"), c("clusters.harmony_donor12", "clusters.harmony_donor7", "clusters.harmony_donor5")), listValues = c(1, -1/3))
res_IFNA2_cluster_8_vs_rest_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_8_vs_rest, type = "ashr")
res_IFNA2_cluster_8_vs_rest_shrunk_filtered <- res_IFNA2_cluster_8_vs_rest_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

res_IFNA2_cluster_8_vs_rest_no_12 <- results(dds_IFNA2_c5_8_7_12, contrast = list(c("clusters.harmony_donor8"), c("clusters.harmony_donor5", "clusters.harmony_donor7")), listValues = c(1, -1/2))
res_IFNA2_cluster_8_vs_rest_no_12_shrunk <- lfcShrink(dds_IFNA2_c5_8_7_12, res = res_IFNA2_cluster_8_vs_rest_no_12, type = "ashr")
res_IFNA2_cluster_8_vs_rest_no_12_shrunk_filtered <- res_IFNA2_cluster_8_vs_rest_no_12_shrunk %>% data.frame() %>% rownames_to_column(var="Gene") %>% dplyr::filter(padj < padj_cutoff & log2FoldChange > l2fc_cutoff | log2FoldChange < -l2fc_cutoff)

write_csv2(res_IFNA2_cluster_12_vs_rest_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_12_vs_rest_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_5_vs_rest_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_5_vs_rest_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_5_vs_rest_no_12_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_5_vs_rest_no_12_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_7_vs_rest_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_7_vs_rest_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_7_vs_rest_no_12_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_7_vs_rest_no_12_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_8_vs_rest_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_8_vs_rest_shrunk_filtered.csv")
write_csv2(res_IFNA2_cluster_8_vs_rest_no_12_shrunk_filtered, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/IFNA2_clusters_5_7_8_12_DESeq2_DEGs/res_IFNA2_cluster_8_vs_rest_no_12_shrunk_filtered.csv")

# Amount of virus in clusters 5, 8, 12 ----
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$infection_status <- ifelse(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$percent.viral >= 0.005, "Infected", "Uninfected")

viral_transcripts_clusters_5_8_12_raw <- FetchData(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, layer = "counts", assay = "RNA", vars = c("nCount_RNA", "treatment", "clusters.harmony_donor", "percent.viral", "cellbender_viral_transcription_status"))
viral_transcripts_clusters_5_8_12_normalized <- FetchData(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, layer = "counts", assay = "SCT", vars = c("nCount_SCT", "treatment", "clusters.harmony_donor", "percent.viral", "cellbender_viral_transcription_status"))

normalized_counts <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@assays$SCT@counts %>% data.frame()
raw_counts <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@assays$RNA$counts %>% data.frame()
FLUAV_counts_raw <- t(raw_counts[rownames(raw_counts) %in% grep("^FLUAV", rownames(raw_counts), value = T),]) %>% data.frame()
FLUAV_counts_normalized <- t(normalized_counts[rownames(normalized_counts) %in% grep("^FLUAV", rownames(normalized_counts), value = T),])

viral_transcripts_clusters_5_8_12_raw_FLUAV <- cbind(viral_transcripts_clusters_5_8_12_raw, FLUAV_counts_raw)
viral_transcripts_clusters_5_8_12_normalized_FLUAV <- cbind(viral_transcripts_clusters_5_8_12_normalized, FLUAV_counts_normalized)

viral_transcripts_clusters_5_8_12_raw_FLUAV <- viral_transcripts_clusters_5_8_12_raw_FLUAV %>%
  mutate(FLUAV_total = rowSums(select(., starts_with("FLUAV")), na.rm = TRUE))
viral_transcripts_clusters_5_8_12_normalized_FLUAV <- viral_transcripts_clusters_5_8_12_normalized_FLUAV %>%
  mutate(FLUAV_total = rowSums(select(., starts_with("FLUAV")), na.rm = TRUE))

cluster_avg_raw <- viral_transcripts_clusters_5_8_12_raw_FLUAV %>%
  group_by(clusters.harmony_donor) %>%
  summarise(mean_viral_content = mean(FLUAV_total, na.rm = TRUE))
cluster_avg_normalized <- viral_transcripts_clusters_5_8_12_normalized_FLUAV %>%
  group_by(clusters.harmony_donor) %>%
  summarise(mean_viral_content = mean(FLUAV_total, na.rm = TRUE))

cluster_median_raw <- viral_transcripts_clusters_5_8_12_raw_FLUAV %>%
  group_by(clusters.harmony_donor) %>%
  summarise(mean_viral_content = median(FLUAV_total, na.rm = TRUE))
cluster_median_normalized <- viral_transcripts_clusters_5_8_12_normalized_FLUAV %>%
  group_by(clusters.harmony_donor) %>%
  summarise(mean_viral_content = median(FLUAV_total, na.rm = TRUE))

cellbender_viral_transcription <- viral_transcripts_clusters_5_8_12_normalized_FLUAV[viral_transcripts_clusters_5_8_12_normalized_FLUAV$treatment == "IAV",] %>% group_by(clusters.harmony_donor) %>% count(cellbender_viral_transcription_status)

#ISG expression in cluster 5 & 8
VlnPlot(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == c("control", "IAV", "IFNA2") & clusters.harmony_donor == "5"), features = c("ISG15", "IFIT1", "RSAD2", "IFI27"), group.by = "treatment")
VlnPlot(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == c("control", "IAV", "IFNA2") & clusters.harmony_donor == "8"), features = c("ISG15", "IFIT1", "RSAD2", "IFI27"), group.by = "treatment")

#Transfer metadata from cellbender object to cellranger object ----
cb_seurat_subset <- qread("/faststorage/project/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/cellbender_data_same_cells_as_cellranger_object.rds", nthreads = 8)
cb_meta <- cb_seurat_subset@meta.data
cr_meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data

#Check if order is the same
table(rownames(cb_meta) %in% rownames(cr_meta))
table(rownames(cb_meta) == rownames(cr_meta))

common_cells <- intersect(rownames(cr_meta), rownames(cb_meta))

#Reorder cellbender metadata
cb_meta <- cb_meta[rownames(cr_meta),]
table(rownames(cb_meta) == rownames(cr_meta))

#Define columns to transfer
columns_to_transfer <- c("IFN_producer_status", "viral_transcription_status", "viral_transcription_status_q90")
#Copy data from cellbender metadata to cellranger metadata
cr_meta[common_cells, columns_to_transfer] <- cb_meta[common_cells, columns_to_transfer]

#Transfer metadata back to seurat object
table(rownames(cr_meta) == colnames(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved))
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data <- cr_meta

(IFN_producer_status_cellbender_info <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "IFN_producer_status"))
(viral_transcription_status_cellbender_info <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "viral_transcription_status"))
(viral_transcription_status_cellbender_info_q90 <- DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", group.by = "viral_transcription_status_q90"))

ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IFN_producer_status_cellbender_info.pdf", IFN_producer_status_cellbender_info, height = 8, width = 10)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IFN_producer_status_cellbender_info.tiff", IFN_producer_status_cellbender_info, height = 8, width = 10, compression = "lzw", dpi = 600)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/viral_transcription_status_cellbender_info.pdf", viral_transcription_status_cellbender_info, height = 8, width = 10)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/viral_transcription_status_cellbender_info.tiff", viral_transcription_status_cellbender_info, height = 8, width = 10, compression = "lzw", dpi = 600)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/viral_transcription_status_cellbender_info_q90.pdf", viral_transcription_status_cellbender_info_q90, height = 8, width = 10)
ggsave("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/viral_transcription_status_cellbender_info_q90.tiff", viral_transcription_status_cellbender_info_q90, height = 8, width = 10, compression = "lzw", dpi = 600)

IFN_info <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = IFNB1 > 0 | IFNL1 > 0), vars = c("IFNB1", "IFNL1", "IFN_producer_status", "viral_transcription_status"))
infected_producers <- IFN_info %>% dplyr::group_by(IFN_producer_status, viral_transcription_status) %>% dplyr::count()

# Pearson correlation between IFNB1 / IFNL1 and percent.viral ----
pearson_correlation_IFNB1 <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0), vars = c("IFNB1", "percent.viral"))
IFNB1_correlation <- cor(x = pearson_correlation_IFNB1$IFNB1, y = pearson_correlation_IFNB1$percent.viral, method = "pearson")

pearson_correlation_IFNL1 <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNL1 > 0), vars = c("IFNL1", "percent.viral"))
IFNL1_correlation <- cor(x = pearson_correlation_IFNL1$IFNL1, y = pearson_correlation_IFNL1$percent.viral, method = "pearson")

# Number of IL6 vs IFN expressing cells
IL6_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IL6 > 0 & treatment %in% c("IAV", "delNS1")), vars = c("IL6", "percent.viral"))
IFNB1_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0 & treatment %in% c("IAV", "delNS1")), vars = c("IFNB1", "percent.viral"))
IFNL1_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNL1 > 0 & treatment %in% c("IAV", "delNS1")), vars = c("IFNL1", "percent.viral"))

IL6_data_control <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IL6 > 0 & treatment %in% c("control")), vars = c("IL6", "percent.viral"))
IAV_delNS1_all_cells <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment %in% c("IAV", "delNS1")), vars = c("IL6", "percent.viral"))

# Cells in cluster 15
cluster15_data <- FetchData(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor == "15"), 
                            vars = c("donor", "IFNB1", "IFNL1", "ISG15", "IFIT1", "percent.viral", "nCount_RNA", "nFeature_RNA", 
                                     "cellbender_IFN_producer_status", "cellbender_viral_transcription_status", "cellbenderviral_transcription_status_q90"))
cluster15_cells <- rownames(cluster15_data)
table(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor == "15")$donor) #Donor distribution

DimPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, reduction = "umap.harmony_donor", cells.highlight = cluster15_cells) | p5


cluster2_iav_delns1_cells <- Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment %in% c("IAV", "delNS1") & clusters.harmony_donor == "2"))
cluster15_iav_delns1_cells <- Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment %in% c("IAV", "delNS1") & clusters.harmony_donor == "15"))
control_cells <- Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"))

seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$vln_identity <- "Remove"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$vln_identity[cluster2_iav_delns1_cells] <- "IAV & delNS1 - Cluster 2"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$vln_identity[cluster15_iav_delns1_cells] <- "IAV & delNS1 - Cluster 15"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$vln_identity[control_cells] <- "Control cells - All clusters"

VlnPlot(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, vln_identity != "Remove"), features = c("ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "IFI44"), group.by = "vln_identity")

p1 <- VlnPlot(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor %in% c("2", "15")), 
              features = c("ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "IFI44"), y.max = 7)
p2 <- VlnPlot(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"), 
              features = c("ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "IFI44"), y.max = 7)
p1|p2

# RLR expression in control cells, IFNA2 & IFN producers ----
control_cells <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control")
IFNA2_cells <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "IFNA2")
IFN_producers <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, IFNB1 > 0 | IFNL1 > 0 & treatment %in% c("IAV", "delNS1"))
IFN_nonprd

# Fetch expression values
RLR_data_control <- FetchData(control_cells, vars = c("DDX58", "DHX58", "IFIH1"), layer = "counts", assay = "RNA")
RLR_data_IFNA2   <- FetchData(IFNA2_cells, vars = c("DDX58", "DHX58", "IFIH1"), layer = "counts", assay = "RNA")
RLR_data_IFN_producers <- FetchData(IFN_producers, vars = c("DDX58", "DHX58", "IFIH1"), layer = "counts", assay = "RNA")

# Add a treatment column
RLR_data_control$treatment <- "control"
RLR_data_IFNA2$treatment   <- "IFNA2"
RLR_data_IFN_producers$treatment   <- "IFNB1/IFNL1 producer"

# Combine into one dataframe
RLR_data <- bind_rows(RLR_data_control, RLR_data_IFNA2, RLR_data_IFN_producers)

# Convert to long format for ggplot
RLR_data_long <- pivot_longer(
  RLR_data,
  cols = c("DDX58", "DHX58", "IFIH1"),
  names_to = "gene",
  values_to = "expression"
)

# Plot density
(p1 <- ggplot(RLR_data_long, aes(x = expression + 0.5, fill = treatment)) +
    geom_density(alpha = 0.3) +
    scale_x_log10() +
    theme_classic() +
    # ylab("Cell density") +
    facet_wrap(~gene, scales = "free_x"))

# Plot hisotgram
(p2 <- ggplot(RLR_data_long[RLR_data_long$treatment == "IFNB1/IFNL1 producer",], aes(x = expression + 0.5, fill = treatment)) +
    geom_histogram(alpha = 0.3, binwidth = 0.1) +
    scale_x_log10() +
    scale_y_log10() +
    theme_classic() +
    ylab("Cell density") +
    facet_wrap(~gene, scales = "free_x"))

ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/RLR_expression_histogram_IFNB1_IFNL1_producer.pdf", p2, width = 12, height = 4)

FeaturePlot(control_cells, features = c("DDX58", "DHX58", "IFIH1"), reduction = "umap.harmony_donor", slot = "counts", min.cutoff = "q80", max.cutoff = "q95")
FeaturePlot(IFNA2_cells, features = c("DDX58", "DHX58", "IFIH1"), reduction = "umap.harmony_donor", slot = "counts", min.cutoff = "q80", max.cutoff = "q95")
FeaturePlot(IFN_producers, features = c("DDX58", "DHX58", "IFIH1"), reduction = "umap.harmony_donor", slot = "counts",  max.cutoff = "q95")

#Viral genes in low/high load
high_IAV_load <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, percent.viral > 10 & cellbender_viral_transcription_status == "Transcribing viral RNA")
medium_IAV_load <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, percent.viral > 1 & percent.viral < 10 & cellbender_viral_transcription_status == "Transcribing viral RNA")
low_IAV_load <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, percent.viral < 1 & cellbender_viral_transcription_status == "Transcribing viral RNA")
IAV_high_data <- FetchData(high_IAV_load, vars = c("percent.viral", grep("^FLUAV", rownames(high_IAV_load), value = T)), layer = "counts")
IAV_medium_data <- FetchData(medium_IAV_load, vars = c("percent.viral", grep("^FLUAV", rownames(medium_IAV_load), value = T)), layer = "counts")
IAV_low_data <- FetchData(low_IAV_load, vars = c("percent.viral", grep("^FLUAV", rownames(low_IAV_load), value = T)), layer = "counts")

IAV_high_data$viral_load <- "high"
IAV_medium_data$viral_load <- "medium"
IAV_low_data$viral_load <- "low"

IAV_data <- bind_rows(IAV_high_data, IAV_medium_data, IAV_low_data)

IAV_data_long <- pivot_longer(IAV_data, 
                              cols = grep("^FLUAV", rownames(high_IAV_load), value = T), 
                              names_to = "gene", 
                              values_to = "expression")
ggplot(IAV_data_long, aes(x = expression, fill = viral_load)) +
  geom_density(alpha = 0.3) +
  scale_x_log10() +
  theme_classic() +
  # ylab("Cell density") +
  facet_wrap(~gene, scales = "free_x")

# Custom plotting of the percent.viral plot for IAV: ----
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$percent.viral_confirmed_cells <- ifelse(
  seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$cellbender_viral_transcription_status == "Transcribing viral RNA", 
  seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$percent.viral, 
  NA
)

#Extract UMAP coordinates
df <- Embeddings(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, "umap.harmony_donor") %>% as.data.frame()
#Insert percent.viral for cellbender identified cells and cell subsets to colour
df$activation <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$percent.viral_confirmed_cells
df$subset <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$cellbender_viral_transcription_status

df$low_range  <- ifelse(df$activation <= 1, df$activation, NA)
df$high_range <- ifelse(df$activation > 1, df$activation, NA)

p1 <- ggplot(df, aes(umapharmonydonor_1, umapharmonydonor_2)) +
  geom_point(data = subset(df, subset = subset == "Not transcribing viral RNA"), color = "lightgrey", size = 0.8) +
  # First layer: low activation cells, plotted faintly in grey
  geom_point(
    data = subset(df, !is.na(low_range)),
    aes(color = low_range),
    size = 0.5,
    alpha = 0.3
  ) +
  scale_color_viridis_c(
    name = "Viral content < 1%",
    option = "C",
    limits = c(min(df$activation, na.rm = TRUE), 1),
    begin = 1,
    end = 0.8
  ) +
  
  ggnewscale::new_scale_color() + 
  
  # Second layer: high activation cells, colored by viridis
  geom_point(
    data = subset(df, !is.na(high_range)),
    aes(color = high_range),
    size = 0.5
  ) +
  scale_color_viridis_c(
    name = "Viral content > 1%",
    option = "C",
    limits = c(1, max(df$activation, na.rm = TRUE)),
    begin = 0.7,
    end = 0
  ) +
  theme_classic() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(size = 14),
    legend.title = element_text(hjust = 0.5, size = 14),
    legend.text = element_text(size = 14),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12)
  ) + 
  xlab("umap1") + ylab("umap2") + ggtitle("IAV transcript content in %")

(p1 <- ggplot(df, aes(umapharmonydonor_1, umapharmonydonor_2)) +
    geom_point(data = subset(df, subset = subset == "Not transcribing viral RNA"), color = "lightgrey", size = 0.8) +
    # First layer: low activation cells, plotted faintly in grey
    geom_point(
      data = subset(df, !is.na(low_range)),
      aes(color = low_range),
      size = 0.8,
      # alpha = 0.3
    ) +
    scale_color_gradientn(
      name = "Viral content < 1%",
      colours = viridis_plasma_dark_high[1:100],
      limits = c(min(df$activation, na.rm = TRUE), 1),
    )  +
    
    ggnewscale::new_scale_color() + 
    
    # Second layer: high activation cells, colored by viridis
    geom_point(
      data = subset(df, !is.na(high_range)),
      aes(color = high_range),
      size = 0.8
    ) +
    scale_color_gradientn(
      name = "Viral content > 1%",
      colours = viridis_plasma_dark_high[100:256],
      limits = c(1, max(df$activation, na.rm = TRUE)),
    ) +
    theme_classic() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.title = element_text(size = 14),
      legend.title = element_text(hjust = 0.5, size = 14),
      legend.text = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12)
    ) + 
    xlab("umap1") + ylab("umap2") + ggtitle("IAV transcript content in %"))

(p2 <- p1 + theme(legend.title = element_blank()))
ggsave("/home/abb/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_viral_content_custom.pdf", plot = p2, height = 8, width = 8)
ggsave("/home/abb/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/Cellranger_viral_content_custom.tiff", plot = p2, height = 8, width = 8, dpi = 600, compression = "lzw")

# IFNLR1 expression overlap with origin labeling? ----
p1nPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = "IFNLR1", group.by = "majority_voting_Human_Lung_Atlas")
IFNLR1_data <- FetchData(merged, vars = c("majority_voting_Human_Lung_Atlas", "predicted_celltype", "IFNLR1"), layer = "counts")

# Aegerter, Lambrecht, Jakubzick 2022 labels:
merged$predicted_celltype_condensed <- ifelse(merged$predicted_celltype %in% c("Interstitial macrophage subtype 1", "Interstitial macrophage subtype 2", "Recruited macrophages"), yes = "Monocyte-derived phagocyte", 
                                              no = ifelse(merged$predicted_celltype %in% c("Alveolar macrophage", "Conventional type 1 DC", "Conventional type 2 DC", "Plasmacytoid dendritic cells"), yes = merged$predicted_celltype, no = NA))
IFNLR1_data <- FetchData(merged, vars = c("majority_voting_Human_Lung_Atlas", "predicted_celltype_condensed", "IFNLR1"), layer = "counts")
ggplot(IFNLR1_data[IFNLR1_data$predicted_celltype_condensed %in% c("Alveolar macrophage", "Monocyte-derived phagocyte"),], aes(color=predicted_celltype_condensed, x=IFNLR1 + 0.5, fill=predicted_celltype_condensed))+
  geom_histogram(alpha = 0.2) +
  scale_y_log10() +
  theme_classic() +
  ggtitle("IFNLR1 expression") +
  ylab("Cells") +
  theme(plot.title = element_text(hjust = 0.5)) +
  facet_wrap("predicted_celltype_condensed", scales = "fixed")

# Human Lung Cell Atlas labels:
IFNLR1_data$relative <- IFNLR1_data %>% mutate(Cell_proportion = )

IFNLR1_data <- FetchData(merged, vars = c("majority_voting_Human_Lung_Atlas", "predicted_celltype", "IFNLR1"), layer = "counts")
ggplot(IFNLR1_data[IFNLR1_data$majority_voting_Human_Lung_Atlas %in% c("Alveolar macrophages", "Monocyte-derived Mph"),], aes(color=majority_voting_Human_Lung_Atlas, x=IFNLR1, fill=majority_voting_Human_Lung_Atlas))+
  geom_histogram() +
  # scale_y_log10() +
  theme_classic() +
  ggtitle("IFNLR1 expression in control cells from all donors") +
  ylab("Cells") +
  theme(plot.title = element_text(hjust = 0.5)) +
  facet_wrap("majority_voting_Human_Lung_Atlas", scales = "fixed")
VlnPlot(subset(merged, subset = majority_voting_Human_Lung_Atlas %in% c("Alveolar macrophages", "Monocyte-derived Mph")), group.by = "majority_voting_Human_Lung_Atlas", features = "nCount_RNA") + ggtitle("Unique transcripts per cell")


# Save to h5ad ----
library(SeuratDisk)
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["RNA"]] <- as(object = seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["RNA"]], Class = "Assay")
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["SCT"]] <- as(object = seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["SCT"]], Class = "Assay")
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["HTO"]] <- as(object = seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new[["HTO"]], Class = "Assay")
SeuratDisk::SaveH5Seurat(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new, "/home/abb/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new.h5Seurat", overwrite = T)
SeuratDisk::Convert("/home/abb/am_single_cell_seq/Dataset/AM101_102_107_108/R_files/seurat_all_filtered_viralgenesomitted_IAVposIFNremoved_new.h5Seurat", dest = "h5ad")


# Slingshot ----
library(slingshot)
library(scales)
library(RColorBrewer)

## Subset for infected cells
IAV_infected <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = treatment %in% c("control", "IAV") & cellbender_viral_transcription_status == "Transcribing viral RNA")
(infected_UMAP_plot_all_clusters <- DimPlot(IAV_infected, reduction = "umap.harmony_donor", group.by = "clusters.harmony_donor", split.by = "donor", label = T, pt.size = 1, label.size = 10, repel = T))

# keep only stable clusters
clusters <- IAV_infected@meta.data %>% group_by(donor) %>% count(clusters.harmony_donor) %>% arrange(clusters.harmony_donor)
IAV_infected <- subset(IAV_infected, subset = clusters.harmony_donor %in% c("1", "2", "3", "4", "5", "8", "10", "11"))
(infected_UMAP_plot_stable <- DimPlot(IAV_infected, reduction = "umap.harmony_donor", group.by = "clusters.harmony_donor", split.by = "donor", label = T, pt.size = 1, label.size = 10, repel = T))

### Get UMAP harmony embedding and clusters
umap_embedding_infected <- Embeddings(IAV_infected, reduction = "umap.harmony_donor")
clusters_infected <- IAV_infected$clusters.harmony_donor

### Run slingshot
pst_infected <- slingshot(umap_embedding_infected, clusterLabels = clusters_infected, reducedDim = "umap.harmony_donor", end.clus = "15")

colors_slingshot <- function(slingshot_object) {
  colors <- colorRampPalette(brewer.pal(11, "Spectral")[-6])(100)
  colors_list <- list()
  
  for (i in 1:ncol(slingshot_object)) {
    colors_list[[paste0("Trajectory ",i)]] <- colors[cut(slingshot_object@assays@data@listData[["pseudotime"]][,i], breaks = 100)]
  }
  for (i in 1:ncol(slingshot_object)){
    for (j in 1:nrow(slingshot_object)) {
      colors_list[[i]][j] <- ifelse(is.na(colors_list[[i]][j]), "lightgrey", colors_list[[i]][j])
    }
  }
  return(colors_list)
}
colors <- colors_slingshot(pst_infected)

plot(umap_embedding_infected[,1], umap_embedding_infected[,2], col = plotcol_lineage5, asp = 1, pch = 16)
lines(SlingshotDataSet(pst_infected), lwd = 2, col = "black")

pst_matrix <- slingPseudotime(pst_infected)

### Transfer slingshot trajectories
for (i in 1:ncol(pst_matrix)) {
  col_name <- paste0("pseudotime_",i)
  IAV_infected[[col_name]] <- pst_matrix[,i]
}

### Plot trajectories
plot_info <- data.frame("umap_harmony.donor" = umap_embedding_infected,
                        "donor" = IAV_infected$donor,
                        "majority_voting_Human_Lung_Atlas" = IAV_infected$majority_voting_Human_Lung_Atlas,
                        "cluster" = clusters_infected)
pseudotime_summary <- cbind(plot_info, pst_matrix)

ggplot(pseudotime_summary, aes(x = umap_harmony.donor.umapharmonydonor_1, y = umap_harmony.donor.umapharmonydonor_2, color = cluster))+
  geom_point()

lines(SlingshotDataSet(pst_infected))

colors <- colorRampPalette(brewer.pal(11, "Spectral")[-6])(100)
plotcol <- colors[cut(pseudotime_summary$Lineage1, breaks = 100)]

plot(x = pseudotime_summary$umap_harmony.donor.umapharmonydonor_1, y = pseudotime_summary$umap_harmony.donor.umapharmonydonor_2, col = plotcol, pch = 16, asp = 1)
lines(SlingshotDataSet(pst_infected))

## Subset for control cells
control_cells <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = treatment == "control")
(controls <- DimPlot(control_cells, reduction = "umap.harmony_donor", label = T, pt.size = 1, label.size = 10))
umap_control <- Embeddings(control_cells, reduction = "umap.harmony_donor")
clusters_control <- control_cells$clusters.harmony_donor
pst_control <- slingshot(umap_control, clusterLabels = clusters_control, reducedDim = "umap.harmony_donor")
pst_control_matrix <- slingPseudotime(pst_control)

plot_info_control <- data.frame("umap" = umap_control, 
                                "donor" = control_cells$donor,
                                "cell type" = control_cells$majority_voting_Human_Lung_Atlas,
                                "clusters" = clusters_control,
                                pst_control_matrix)

plot(x = plot_info_control$umap.umapharmonydonor_1, y = plot_info_control$umap.umapharmonydonor_2, pch = 16, asp = 1)
lines(pst_control_matrix)

# Cluster 15 analysis ----
## Immune reactivity vs cluster 2, (8?), 5, and 12 ----
vlnplot_percentviral_iav <- vlnplo
(vlnplot_percentviral_iav <- VlnPlot(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, features = "percent.viral", group.by = "clusters.harmony_donor", alpha = 0) +
    ggtitle("Influenza A virus"))
c2_5_8_12_15 <- subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, subset = clusters.harmony_donor %in% c("2", "5", "8", "12", "15"))

ISGs <- c("ISG15", "OASL", "OAS2", "IRF7", "IFIT1", "TNFSF10", "RSAD2", "USP18")
(ISGs_plot <- VlnPlot(c2_5_8_12_15, features = ISGs, group.by = "clusters.harmony_donor"))

IFNs <- c("IFNB1", "IFNL1", "IFNA1", "IFNA8", "IFNA13", "IFNA14", "IFNE")
(IFNs_plot <- VlnPlot(subset(c2_5_8_12_15, subset = clusters.harmony_donor %in% c("2", "8", "15")), features = IFNs, group.by = "clusters.harmony_donor"))

ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/cluster15_analysis/ISG_plot.pdf", ISGs_plot)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/cluster15_analysis/ISG_plot.tiff", ISGs_plot, compression = "lzw")

ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/cluster15_analysis/IFN_plot.pdf", IFNs_plot)
ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/cluster15_analysis/IFN_plot.tiff", IFNs_plot, compression = "lzw")

ggsave2(filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/cluster15_analysis/IAV_percent_viral_clusters_nodots.pdf.tiff", vlnplot_percentviral_iav)
## IAV segments ----
library(ggbreak)
#Get data
IAV_segments_c2_5_8_12_15 <- FetchData(c2_5_8_12_15, vars = c("FLUAVs1gp1", 
                                                              "FLUAVs2gp1", 
                                                              "FLUAVs2gp2", 
                                                              "FLUAVs3gp1", 
                                                              "FLUAVs3gp2", 
                                                              "FLUAVs4gp1", 
                                                              "FLUAVs5gp1", 
                                                              "FLUAVs6gp1", 
                                                              "FLUAVs7gp1", 
                                                              "FLUAVs7gp2", 
                                                              "FLUAVs8gp1", 
                                                              "FLUAVs8gp2",
                                                              "clusters.harmony_donor", 
                                                              "treatment",
                                                              "percent.viral",
                                                              "donor"), assay = "RNA", layer = "counts", slot = "counts")
#Create cell ID within each cluster, sorted by percent.viral
#IAV_segments_c2_5_8_12_15 <- rownames_to_column(IAV_segments_c2_5_8_12_15, var = "cell_ID")
IAV_segments_c2_5_8_12_15$segment_1_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs1gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_2_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs2gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_3_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs3gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_4_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs4gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_5_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs5gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_6_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs6gp1 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_7_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs7gp1 > 0 | IAV_segments_c2_5_8_12_15$FLUAVs7gp2 > 0, 1, 0)
IAV_segments_c2_5_8_12_15$segment_8_expressed <- ifelse(IAV_segments_c2_5_8_12_15$FLUAVs8gp1 > 0 | IAV_segments_c2_5_8_12_15$FLUAVs8gp2 > 0, 1, 0)

IAV_segments_c2_5_8_12_15$segments_expressed <- 
  IAV_segments_c2_5_8_12_15$segment_1_expressed +
  IAV_segments_c2_5_8_12_15$segment_2_expressed +
  IAV_segments_c2_5_8_12_15$segment_3_expressed + 
  IAV_segments_c2_5_8_12_15$segment_4_expressed + 
  IAV_segments_c2_5_8_12_15$segment_5_expressed + 
  IAV_segments_c2_5_8_12_15$segment_6_expressed + 
  IAV_segments_c2_5_8_12_15$segment_7_expressed + 
  IAV_segments_c2_5_8_12_15$segment_8_expressed

IAV_segments_c2_5_8_12_15$all_segments <- ifelse(IAV_segments_c2_5_8_12_15$segments_expressed == 8, "Yes", "No")

IAV_segments_c2_5_8_12_15_ranked <- IAV_segments_c2_5_8_12_15 %>% 
  group_by(clusters.harmony_donor) %>% 
  arrange(percent.viral, .by_group = T) %>% 
  mutate(cell_rank = row_number()) %>% 
  ungroup()

#Pivot longer for plotable format
IAV_segments_c2_5_8_12_15_long <- pivot_longer(IAV_segments_c2_5_8_12_15_ranked[], 
                                               cols = -c("clusters.harmony_donor", "treatment", "percent.viral", "cell_rank", "donor", "all_segments", "segments_expressed", "segment_1_expressed",  "segment_2_expressed",  "segment_3_expressed",  "segment_4_expressed",  "segment_5_expressed",  "segment_6_expressed",  "segment_7_expressed",  "segment_8_expressed"), 
                                               names_to = "segment", 
                                               values_to = "counts")

#For each cluster, sort cells by viral content, first position = lowest. Also create a column with position for plotting along X-axis
IAV_segments_c2_5_8_12_15_long_viral_sorted <- subset(IAV_segments_c2_5_8_12_15_long, subset = treatment %in% c("IAV", "delNS1"))

(cluster2_IAV <- ggplot(IAV_segments_c2_5_8_12_15_long_viral_sorted %>% dplyr::filter(clusters.harmony_donor == "2"), aes(x = percent.viral, y = counts+0.5, color = all_segments)) +
    geom_point(size = 2) +
    scale_shape_manual(values = c(15,16)) +
    scale_y_continuous(breaks = c(0.5,1,10,100,1000,10000), 
                       minor_breaks = c(seq(1,10,1), seq(10,100,10), seq(100,1000,100), seq(1000,10000,1000)), 
                       labels = c("0.5","1","10¹","10²","10³","10⁴"), 
                       transform = "log10") +
    facet_wrap(c("segment"), nrow = 1) +
    labs(title="Cluster 2", y = "Count + 0.5", x = "Viral content (%)") +
    theme(plot.title = element_text(hjust = 0.5),
          panel.background = element_rect(colour = "white", fill = "white"),
          panel.grid.major = element_line(colour = "grey", linewidth = 0.75),
          panel.grid.minor = element_line(colour = "lightgrey", linewidth = 0.5)))

(cluster8_IAV <- ggplot(IAV_segments_c2_5_8_12_15_long_viral_sorted %>% dplyr::filter(clusters.harmony_donor == "8"), aes(x = percent.viral, y = counts+0.5, color = all_segments)) +
    geom_point(size = 2) +
    scale_shape_manual(values = c(15,16)) +
    scale_y_continuous(breaks = c(0.5,1,10,100,1000,10000), 
                       minor_breaks = c(seq(1,10,1), seq(10,100,10), seq(100,1000,100), seq(1000,10000,1000)), 
                       labels = c("0.5","1","10¹","10²","10³","10⁴"), 
                       transform = "log10") +
    facet_wrap(c("segment"), nrow = 1) +
    labs(title="Cluster 8", y = "Count + 0.5", x = "Viral content (%)") +
    theme(plot.title = element_text(hjust = 0.5),
          panel.background = element_rect(colour = "white", fill = "white"),
          panel.grid.major = element_line(colour = "grey", linewidth = 0.75),
          panel.grid.minor = element_line(colour = "lightgrey", linewidth = 0.5)))

(cluster15_IAV <- ggplot(IAV_segments_c2_5_8_12_15_long_viral_sorted %>% dplyr::filter(clusters.harmony_donor == "15"), aes(x = percent.viral, y = counts+0.5, color = all_segments)) +
    geom_point(size = 2) +
    scale_shape_manual(values = c(15,16)) +
    scale_y_continuous(breaks = c(0.5,1,10,100,1000,10000), 
                       minor_breaks = c(seq(1,10,1), seq(10,100,10), seq(100,1000,100), seq(1000,10000,1000)), 
                       labels = c("0.5","1","10¹","10²","10³","10⁴"), 
                       transform = "log10") +
    xlim(0,NA) +
    facet_wrap(c("segment"), nrow = 1) +
    labs(title="Cluster 15", y = "Count + 0.5", x = "Viral content (%)") +
    theme(plot.title = element_text(hjust = 0.5),
          panel.background = element_rect(colour = "white", fill = "white"),
          panel.grid.major = element_line(colour = "grey", linewidth = 0.75),
          panel.grid.minor = element_line(colour = "lightgrey", linewidth = 0.5)))

ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/Cluster_2.pdf", cluster2_IAV, height = 4, width = 25)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/Cluster_8.pdf", cluster8_IAV, height = 4, width = 25)
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/Cluster_15.pdf", cluster15_IAV, height = 4, width = 25)

#Which genes define cluster 15? GSEA ----
#Get gene annotation table (ensembl release 111)
library("clusterProfiler")
library("org.Hs.eg.db")
library("AnnotationHub")
library("DOSE")
library("pathview")
library("ensembldb")

#Get all genes in the IAV dataset:
allgenes <- rownames(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved)

ah <- AnnotationHub()
(human_ens <- query(ah, c("Homo sapiens", "EnsDb")))
# human_ens <- human_ens[["AH116291"]] # ENSEMBL release 111
human_ens <- human_ens[["AH75011"]] # ENSEMBL release 98 - corresponds to the 10X Reference (2020-A human genome) used for alignment
gene_annotations <- ensembldb::genes(human_ens, return.type = "data.frame") %>% 
  dplyr::select(gene_id, gene_name, entrezid, gene_biotype) %>% 
  dplyr::filter(gene_name %in% allgenes) # Keeps only genes that are present by gene name in the IAV dataset

# The entrez ID column is a list and contains multiple entrez IDs for some genes
class(gene_annotations$entrezid)
which(map(gene_annotations$entrezid, length) > 1)

# Keeps the first entrez identifier and makes the class from list to vector
gene_annotations$entrezid <- map(gene_annotations$entrezid,1) %>% unlist() 

# How many entries does not have a gene name?
which(is.na(gene_annotations$gene_name)) %>% length() 

# How many entries are duplicated?
which(duplicated(gene_annotations$gene_name)) %>% length()

# Identify genes that are not duplicated - 2731 are duplicated
non_duplicates_idx <- which(duplicated(gene_annotations$gene_name) == FALSE) 

# Remove duplicates, keeping entries with the protein_coding biotype where possible
gene_annotations_dedup <- gene_annotations %>%
  group_by(gene_name) %>%
  dplyr::filter(!any(gene_biotype == "protein_coding") |
                  gene_biotype == "protein_coding") %>%
  ungroup()
which(duplicated(gene_annotations_dedup$gene_name)) %>% length()

write_csv2(gene_annotations_dedup, "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gene_annotation_table.csv")
gene_annotations_dedup <- read_csv2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gene_annotation_table.csv")

# Merge cleaned gene annotation dataframe with DEG list
cluster15_DEGs <- read_csv2("/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/DEGs_cluster_15.csv")
cluster15_DEGs_annotated <- merge(x = cluster15_DEGs, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)

# Check for duplicates and NA values for entrez IDs. Using entrez since the KEGG database uses entrez IDs:
cluster15_DEGs_annotated <- cluster15_DEGs_annotated %>% dplyr::filter(entrezid != "NA")
cluster15_DEGs_annotated <- cluster15_DEGs_annotated[!duplicated(cluster15_DEGs_annotated$entrezid),]

# Extract fold changes from DEG list and name the entries with entrezIDs
foldchanges <- cluster15_DEGs_annotated$avg_log2FC
names(foldchanges) <- cluster15_DEGs_annotated$entrezid

# Sort by decreasing fold change (Needed since GSEA requires a ranked gene list)
foldchanges <- sort(foldchanges, decreasing = T)

# Perform GSEA 
gseaKEGG <- gseKEGG(geneList = foldchanges,
                    organism = "hsa",
                    keyType = "kegg",
                    pvalueCutoff = 0.05)
gseaKEGG_results <- gseaKEGG@result
write.csv(gseaKEGG_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/cluster15_DEGs_gseaKEGG.csv", quote = F)

# DEGs between cluster 15 and cluster 2
Idents(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved) <- "clusters.harmony_donor"
cluster15_vs_2_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", ident.2 = "2") %>% dplyr::filter(p_val_adj < 0.001, abs(avg_log2FC) > 1.5) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
cluster15_vs_8_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", ident.2 = "8") %>% dplyr::filter(p_val_adj < 0.001, abs(avg_log2FC) > 1.5) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
cluster15_vs_5_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", ident.2 = "5") %>% dplyr::filter(p_val_adj < 0.001, abs(avg_log2FC) > 1.5) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
cluster15_vs_12_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", ident.2 = "12") %>% dplyr::filter(p_val_adj < 0.001, abs(avg_log2FC) > 1.5) %>% dplyr::arrange(dplyr::desc(avg_log2FC))

cluster15_vs_2_MAST <- cluster15_vs_2_MAST %>% rownames_to_column(var = "gene")
cluster15_vs_8_MAST <- cluster15_vs_8_MAST %>% rownames_to_column(var = "gene")
cluster15_vs_5_MAST <- cluster15_vs_5_MAST %>% rownames_to_column(var = "gene")
cluster15_vs_12_MAST <- cluster15_vs_12_MAST %>% rownames_to_column(var = "gene")

c15v2_annotated <- merge(x = cluster15_vs_2_MAST, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)
c15v5_annotated <- merge(x = cluster15_vs_5_MAST, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)
c15v8_annotated <- merge(x = cluster15_vs_8_MAST, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)
c15v12_annotated <- merge(x = cluster15_vs_12_MAST, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)

c15v2_annotated <- c15v2_annotated %>% dplyr::filter(entrezid != "NA")
c15v2_annotated <- c15v2_annotated[!duplicated(c15v2_annotated$entrezid),]

c15v5_annotated <- c15v5_annotated %>% dplyr::filter(entrezid != "NA")
c15v5_annotated <- c15v5_annotated[!duplicated(c15v5_annotated$entrezid),]

c15v8_annotated <- c15v8_annotated %>% dplyr::filter(entrezid != "NA")
c15v8_annotated <- c15v8_annotated[!duplicated(c15v8_annotated$entrezid),]

c15v12_annotated <- c15v12_annotated %>% dplyr::filter(entrezid != "NA")
c15v12_annotated <- c15v12_annotated[!duplicated(c15v12_annotated$entrezid),]

c15v2_foldchange <- c15v2_annotated$avg_log2FC
c15v5_foldchange <- c15v5_annotated$avg_log2FC
c15v8_foldchange <- c15v8_annotated$avg_log2FC
c15v12_foldchange <- c15v12_annotated$avg_log2FC

names(c15v2_foldchange) <- c15v2_annotated$entrezid
names(c15v5_foldchange) <- c15v5_annotated$entrezid
names(c15v8_foldchange) <- c15v8_annotated$entrezid
names(c15v12_foldchange) <- c15v12_annotated$entrezid

c15v2_foldchange <- c15v2_foldchange %>% sort(decreasing = T)
c15v5_foldchange <- c15v5_foldchange %>% sort(decreasing = T)
c15v8_foldchange <- c15v8_foldchange %>% sort(decreasing = T)
c15v12_foldchange <- c15v12_foldchange %>% sort(decreasing = T)

# GSEA 15v2, 15v5, 15v8, 15v12
gseaKEGG_15v2 <- gseKEGG(geneList = c15v2_foldchange,
                         organism = "hsa",
                         keyType = "kegg",
                         pvalueCutoff = 0.05)
gseaKEGG_15v2_results <- gseaKEGG_15v2@result
write.csv(gseaKEGG_15v2_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster15_vs_cluster2_DEGs.csv", quote = F)

gseaKEGG_15v5 <- gseKEGG(geneList = c15v5_foldchange,
                         organism = "hsa",
                         keyType = "kegg",
                         pvalueCutoff = 0.05)
gseaKEGG_15v5_results <- gseaKEGG_15v5@result
write.csv(gseaKEGG_15v5_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster15_vs_cluster5_DEGs.csv", quote = F)

gseaKEGG_15v8 <- gseKEGG(geneList = c15v8_foldchange,
                         organism = "hsa",
                         keyType = "kegg",
                         pvalueCutoff = 0.05)
gseaKEGG_15v8_results <- gseaKEGG_15v8@result
write.csv(gseaKEGG_15v8_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster15_vs_cluster8_DEGs.csv", quote = F)

gseaKEGG_15v12 <- gseKEGG(geneList = c15v12_foldchange,
                          organism = "hsa",
                          keyType = "kegg",
                          pvalueCutoff = 0.05)
gseaKEGG_15v12_results <- gseaKEGG_15v12@result
write.csv(gseaKEGG_15v12_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster15_vs_cluster12_DEGs.csv", quote = F)

#GSEA cluster 2 + 8
cluster2_DEGs <- read_csv2("/home/abb/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/DEGs_cluster_2.csv")
cluster8_DEGs <- read_csv2("/home/abb/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/DEGs_cluster_8.csv")

cluster2_annotated <- merge(x = cluster2_DEGs, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)
cluster8_annotated <- merge(x = cluster8_DEGs, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)

cluster2_annotated <- cluster2_annotated %>% dplyr::filter(entrezid != "NA")
cluster2_annotated <- cluster2_annotated[!duplicated(cluster2_annotated$entrezid),]
cluster8_annotated <- cluster8_annotated %>% dplyr::filter(entrezid != "NA")
cluster8_annotated <- cluster8_annotated[!duplicated(cluster8_annotated$entrezid),]

cluster2_foldchange <- cluster2_annotated$avg_log2FC
cluster8_foldchange <- cluster8_annotated$avg_log2FC

names(cluster2_foldchange) <- cluster2_annotated$entrezid
names(cluster8_foldchange) <- cluster8_annotated$entrezid

cluster2_foldchange <- cluster2_foldchange %>% sort(decreasing = T)
cluster8_foldchange <- cluster8_foldchange %>% sort(decreasing = T)

gseaKEGG_2 <- gseKEGG(geneList = cluster2_foldchange,
                      organism = "hsa",
                      keyType = "kegg",
                      pvalueCutoff = 0.05)
gseaKEGG_2_results <- gseaKEGG_2@result
write.csv(gseaKEGG_2_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster2_DEGs.csv", quote = F)

gseaKEGG_8 <- gseKEGG(geneList = cluster8_foldchange,
                      organism = "hsa",
                      keyType = "kegg",
                      pvalueCutoff = 0.05)
gseaKEGG_8_results <- gseaKEGG_8@result
write.csv(gseaKEGG_8_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster8_DEGs.csv", quote = F)

# DEGs between cluster 15 and control cells
control_cells <- Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, treatment == "control"))
cluster15_cells <- Cells(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor == "15"))

seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$control_cell_v15_comparison <- "Irrelevant"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$control_cell_v15_comparison[control_cells] <- "Control"
seurat_all_filtered_viralgenesomitted_IAVposIFNremoved$control_cell_v15_comparison[cluster15_cells] <- "Cluster 15"
Idents(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved) <- "control_cell_v15_comparison"

cluster15_v_control <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "Cluster 15", ident.2 = "Control") %>% dplyr::filter(p_val_adj < 0.001, abs(avg_log2FC) > 1.5) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
cluster15_v_control <- cluster15_v_control %>% rownames_to_column(var = "gene")
cluster15_v_control_annotated <- merge(x = cluster15_v_control, y = gene_annotations_dedup, by.x = "gene", by.y = "gene_name", all.x = T)
cluster15_v_control_annotated <- cluster15_v_control_annotated %>% dplyr::filter(entrezid != "NA")
cluster15_v_control_annotated <- cluster15_v_control_annotated[!duplicated(cluster15_v_control_annotated$entrezid),]
cluster15_v_control_foldchange <- cluster15_v_control_annotated$avg_log2FC
names(cluster15_v_control_foldchange) <- cluster15_v_control_annotated$entrezid
cluster15_v_control_foldchange <- cluster15_v_control_foldchange %>% sort(decreasing = T)
gseaKEGG_15vcontrol <- gseKEGG(geneList = cluster15_v_control_foldchange,
                               organism = "hsa",
                               keyType = "kegg",
                               pvalueCutoff = 0.05)
gseaKEGG_15vcontrol_results <- gseaKEGG_15vcontrol@result
write.csv(gseaKEGG_15v2_results, file = "/faststorage/project/am_single_cell_seq/results/AM101_102_107_108/DEGs_cellranger/viral_genes_omitted/noIAVinIFNcells/GSEA/gseaKEGG_cluster15_vs_control_MAST_DEGs.csv", quote = F)


# Pseudobulked cluster 15 DEGs vs. cluster 2, 5, 8, 12 ----
meta_columns <- c("treatment", "donor", "clusters.harmony_donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

#Create bulk cells
bulk_data <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "RNA", group.by = c("donor", "treatment", "clusters.harmony_donor"))
Cells(bulk_data) # List cells

# Number of cells by sample and celltype
n_cells <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% 
  dplyr::count(donor, treatment, clusters.harmony_donor) %>% 
  rename("n_cells"="n")

meta_bulk <- left_join(bulk_data@meta.data, n_cells)
rownames(meta_bulk) <- bulk_data$orig.ident
bulk_data@meta.data <- meta_bulk

# Turn condition into a factor
(bulk_data$treatment <- factor(bulk_data$treatment, levels=c("control", "IFNA2", "IFNL1", "IAV", "delNS1")))
#Get expression matrix

cluster5_IFNA2_IAV_counts <- FetchData(bulk_cluster5_IFNA2_IAV, layer = "counts", vars=rownames(bulk_cluster5_IFNA2_IAV))

#Create DESeq2 obejct. count matrix is transposed so it fits with what DESeq2 expects
dds_5 <- DESeqDataSetFromMatrix(t(cluster5_IFNA2_IAV_counts),
                                colData = bulk_cluster5_IFNA2_IAV@meta.data,
                                design = ~ 0 + treatment + donor)
dds_5 <- dds[rowSums(counts(dds_5)) >= 10]

#Run DESeq2
dds_5 <- DESeq(dds_5)
resultsNames(dds_5)
padj_cutoff <- 0.05
l2fc_cutoff <- 1.5

#Get results table & shrunken values
res_IAV_IFNA2 <- results(dds_5, contrast = c("treatment", "IAV", "IFNA2"), alpha = 0.05)
res_IAV_IFNA2_shrunk <- lfcShrink(dds_5, coef = "treatment_IAV_vs_IFNA2", res = res_IAV_IFNA2, type = "apeglm")

# Pseudobulk heatmap of ISG + IFN expression ----
meta_columns <- c("clusters.harmony_donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

bulk_data <- AggregateExpression(subset(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, clusters.harmony_donor %in% c("2", "5", "8", "12", "15")), return.seurat = T, assays = "SCT", group.by = c("clusters.harmony_donor"))
bulk_data_control <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "SCT", group.by = c("treatment"))
Cells(bulk_data_control)

FLUAV_genes <- c("FLUAVs1gp1", "FLUAVs2gp1", "FLUAVs3gp1", "FLUAVs4gp1", "FLUAVs5gp1", "FLUAVs6gp1", "FLUAVs7gp1", "FLUAVs7gp2", "FLUAVs8gp1", "FLUAVs8gp2")
IFN_genes <- c("IFNB1", "IFNA1", "IFNA8", "IFNA13", "IFNA14", "IFNE", "IFNL1")
cytokine_genes <- c("IL6", "IL12A", "IL27", "TNF", "TNFSF10", "TNFSF18")
ISG_genes <- c("ISG15", "OASL", "OAS2", "IRF7", "IFIT1", "RSAD2", "USP18")
chemokine_genes <- c("CCL2", "CCL3", "CCL3L3", "CCL4", "CCL4L2", "CCL8", "CXCL10", "CXCL11")

heatmap_FLUAV <- FetchData(bulk_data, vars = FLUAV_genes)
heatmap_IFNs <- FetchData(bulk_data, vars = IFN_genes)
heatmap_cytokines <- FetchData(bulk_data, vars = cytokine_genes)
heatmap_ISGs <- FetchData(bulk_data, vars = ISG_genes)
heatmap_chemokines <- FetchData(bulk_data, vars = chemokine_genes)

heatmap_FLUAV_ctrl <- FetchData(bulk_data_control, cells = Cells(subset(bulk_data_control, treatment == "control")), vars = FLUAV_genes)
heatmap_IFNs_ctrl <- FetchData(bulk_data_control, cells = Cells(subset(bulk_data_control, treatment == "control")), vars = IFN_genes)
heatmap_cytokines_ctrl <- FetchData(bulk_data_control, cells = Cells(subset(bulk_data_control, treatment == "control")), vars = cytokine_genes)
heatmap_ISGs_ctrl <- FetchData(bulk_data_control, cells = Cells(subset(bulk_data_control, treatment == "control")), vars = ISG_genes)
heatmap_chemokines_ctrl <- FetchData(bulk_data_control, cells = Cells(subset(bulk_data_control, treatment == "control")), vars = chemokine_genes)

heatmap_FLUAV_full <- rbind(heatmap_FLUAV, heatmap_FLUAV_ctrl)
heatmap_IFNs_full <- rbind(heatmap_IFNs, heatmap_IFNs_ctrl)
heatmap_cytokines_full <- rbind(heatmap_cytokines, heatmap_cytokines_ctrl)
heatmap_ISGs_full <- rbind(heatmap_ISGs, heatmap_ISGs_ctrl)
heatmap_chemokines_full <- rbind(heatmap_chemokines, heatmap_chemokines_ctrl)

pheatmap(heatmap_FLUAV_full, cluster_cols = F, cluster_rows = F, angle_col = "45")#, cellwidth = 20, cellheight = 20, width = 5, height = 4, filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IAV_FLUAV.pdf")
pheatmap(heatmap_IFNs_full, cluster_cols = F, cluster_rows = F, angle_col = "45")#, cellwidth = 20, cellheight = 20, width = 5, height = 4, filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IAV_IFNs.pdf")
pheatmap(heatmap_cytokines_full, cluster_cols = F, cluster_rows = F, angle_col = "45")#, cellwidth = 20, cellheight = 20, width = 5, height = 4, filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IAV_cytokines.pdf")
pheatmap(heatmap_ISGs_full, cluster_cols = F, cluster_rows = F, angle_col = "45")#, cellwidth = 20, cellheight = 20, width = 5, height = 4, filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IAV_ISGs.pdf")
pheatmap(heatmap_chemokines_full, cluster_cols = F, cluster_rows = F, angle_col = "45")#, cellwidth = 20, cellheight = 20, width = 5, height = 4, filename = "/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IAV_chemokines.pdf")


heatmap_data <- FetchData(bulk_data, vars = c("FLUAVs1gp1", "FLUAVs2gp1", "FLUAVs3gp1", "FLUAVs4gp1", "FLUAVs5gp1", "FLUAVs6gp1", "FLUAVs7gp1", "FLUAVs7gp2", "FLUAVs8gp1", "FLUAVs8gp2", 
                                              "IFNB1", "IFNA1", "IFNA8", "IFNA13", "IFNA14", "IFNE", "IFNL1", 
                                              "ISG15", "OASL", "OAS2", "IRF7", "IFIT1", "RSAD2", "USP18",
                                              "IL6", "IL12A", "IL27", "TNF", "TNFSF10", "TNFSF18", 
                                              "CCL2", "CCL3", "CCL3L3", "CCL4", "CCL4L2", "CCL8", "CXCL10", "CXCL11"))
(heatmap <- pheatmap(heatmap_data, cluster_rows = F, cluster_cols = F, angle_col = "315", gaps_col = c(10, 17, 24, 30), cellwidth = 20, cellhight = 1))
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IFN_ISG_IL_expression_clusterwise.pdf", heatmap, width = 15, height = 5)

# Pseudobulk heatmap of ISG + IFN expression deseq2 normalization ----
meta_columns <- c("treatment", "donor", "clusters.harmony_donor")
meta <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% dplyr::select(all_of(meta_columns)) %>% remove_rownames()

bulk_data <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, return.seurat = T, assays = "RNA", group.by = c("donor", "treatment", "clusters.harmony_donor"))
Cells(bulk_data) # List cells

n_cells <- seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@meta.data %>% 
  dplyr::count(donor, treatment, clusters.harmony_donor) %>% 
  rename("n_cells"="n")

meta_bulk <- left_join(bulk_data@meta.data, n_cells)
rownames(meta_bulk) <- bulk_data$orig.ident
bulk_data@meta.data <- meta_bulk

(bulk_data$treatment <- factor(bulk_data$treatment, levels=c("control", "IFNA2", "IFNL1", "IAV", "delNS1")))

count_matrix <- FetchData(bulk_data, layer = "counts", vars = rownames(bulk_data))

#Create DESeq object and normalize, extract normalized counts
dds <- DESeqDataSetFromMatrix(t(count_matrix),
                              colData = bulk_data@meta.data,
                              design = ~ donor + treatment)
dds <- DESeq(dds)
norm_counts <- counts(dds, normalized = T) %>% as.data.frame()

log_norm <- log2(norm_counts + 0.5)
cluster_means <- sapply(clusters_use, function(cl) {
  rowMeans(log_norm[,colData(dds)$clusters.harmony_donor == cl, drop = F])
})
control_mean <- rowMeans(log_norm[,colData(dds)$treatment == "control", drop = F])
cluster_means <- t(cbind(cluster_means, All_control = control_mean))

cluster_means_heatmap_data <- select(cluster_means %>% as.data.frame(), all_of(genes))
(heatmap <- pheatmap(cluster_means_heatmap_data, cluster_rows = F, cluster_cols = F, gaps_col = c(10, 17, 24, 30), cellwidth = 20, cellhight = 1, angle_col = "315", scale = "column"))
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IFN_ISG_IL_expression_clusterwise_snak_med_samuele.pdf", heatmap, width = 15, height = 2.5)


# Use the vst (variance-stabilizing transformation) for visualization purposes:
vsd <- vst(dds, blind = T)
mat <- assay(vsd)

genes <- c("FLUAVs1gp1", "FLUAVs2gp1", "FLUAVs3gp1", "FLUAVs4gp1", "FLUAVs5gp1", "FLUAVs6gp1", "FLUAVs7gp1", "FLUAVs7gp2", "FLUAVs8gp1", "FLUAVs8gp2", 
           "IFNB1", "IFNA1", "IFNA8", "IFNA13", "IFNA14", "IFNE", "IFNL1", 
           "ISG15", "OASL", "OAS2", "IRF7", "IFIT1", "RSAD2", "USP18",
           "IL6", "IL12A", "IL27", "TNF", "TNFSF10", "TNFSF18", 
           "CCL2", "CCL3", "CCL4", "CCL4L2", "CCL8", "CXCL10", "CXCL11")

heatmap_data <- norm_counts %>% dplyr::filter(rownames(norm_counts) %in% genes)

clusters_use <- c("2", "5", "8", "12", "15")
cluster_means <- sapply(clusters_use, function(cl) {
  rowMeans(log_norm[,colData(dds)$clusters.harmony_donor == cl, drop = F])
})

control_mean <- rowMeans(mat[,colData(dds)$treatment == "control", drop = F])

cluster_means <- cbind(cluster_means, All_control = control_mean)
cluster_means <- t(cluster_means)
cluster_means_heatmap_data <- cluster_means[,colnames(cluster_means) %in% genes] %>% as.data.frame()
cluster_means_heatmap_data <- select(cluster_means_heatmap_data, all_of(genes))

pheatmap(cluster_means_heatmap_data, cluster_rows = F, cluster_cols = F, gaps_col = c(10, 17, 24, 30), cellwidth = 20, cellhight = 1, scale = "column")


clusters <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, group.by = "clusters.harmony_donor", return.seurat = T, features = genes, assay = "RNA")
control_cells <- AggregateExpression(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, group.by = "treatment", return.seurat = T, features = genes, assay = "RNA")

clusters_data <- FetchData(clusters, vars = genes, layer = "counts")
control_cells_data <- FetchData(control_cells, vars = genes, layer = "counts")

heatmap_data <- rbind(clusters_data[rownames(clusters_data) %in% c("g2", "g5", "g8", "g12", "g15"),], control_cells_data[rownames(control_cells_data) == "control",])

(heatmap <- pheatmap(heatmap_data, cluster_rows = F, cluster_cols = F, angle_col = "315", gaps_col = c(10, 17, 24, 30), cellwidth = 20, cellhight = 1, scale = "column"))
ggsave2("/faststorage/project/am_single_cell_seq/plots/AM101_102_107_108/cellranger_viral_genes_omitted_noIAVinIFNcells/IAV_segment_analysis/heatmap_IFN_ISG_IL_expression_clusterwise.pdf", heatmap, width = 15, height = 5)

# Pathway analysis ----
library(fgsea)
cluster15_DEGs <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", logfc.threshold = 0, min.pct = 0, only.pos = F)
cluster15_DEGs_MAST <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = "15", logfc.threshold = 0, min.pct = 0, only.pos = F, test.use = "MAST", latent.vars = "donor")

DEG_list_wilcox <- vector(mode = "list", length = length(unique(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@active.ident)))
for (i in 1:length(unique(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@active.ident))) {
  DEG_list_wilcox[[i]] <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = i, logfc.threshold = 0, min.pct = 0, only.pos = F) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
  DEG_list_wilcox[[i]]$gene <- rownames(DEG_list_wilcox[[i]])
}

DEG_list_wilcox_filtered <- vector(mode = "list", length = length(unique(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@active.ident)))
for (i in 1:length(unique(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved@active.ident))) {
  DEG_list_wilcox_filtered[[i]] <- FindMarkers(seurat_all_filtered_viralgenesomitted_IAVposIFNremoved, ident.1 = i, logfc.threshold = 0, min.pct = 0.01, only.pos = F) %>% dplyr::arrange(dplyr::desc(avg_log2FC))
  # DEG_list_wilcox_filtered[[i]] <- DEG_list_wilcox_filtered[[i]] %>% dplyr::filter(pct.1 > 0.01 & pct.2 > 0.01)
  DEG_list_wilcox_filtered[[i]]$gene <- rownames(DEG_list_wilcox_filtered[[i]])
}

hallmark_pathways <- gmtPathways("/home/abb/am_single_cell_seq/scienceSignallingResubmission/reviewer2_point5/c4.cm.v2026.1.Hs.symbols.gmt")
GOBP <- gmtPathways("/home/abb/am_single_cell_seq/scienceSignallingResubmission/reviewer2_point5/c5.go.bp.v2026.1.Hs.symbols.gmt")

GOBP_results <- vector(mode = "list", length = length(DEG_list_wilcox_filtered))
for (i in 1:length(DEG_list_wilcox_filtered)) {
  DEG_list_wilcox_filtered[[i]] <- DEG_list_wilcox_filtered[[i]] %>% dplyr::arrange(desc(avg_log2FC))
  gene_rank <- set_names(DEG_list_wilcox_filtered[[i]]$avg_log2FC, casefold(rownames(DEG_list_wilcox_filtered[[i]]), upper = T))
  fgsea_GOBP <- fgsea(pathways = GOBP, stats = gene_rank, minSize = 15, maxSize = 500)
  topPathwaysUp <- fgsea_GOBP[ES>0][head(order(padj), n = 10), pathway]
  topPathwaysDown <- fgsea_GOBP[ES<0][head(order(padj), n = 10), pathway]
  topPathways <- c(topPathwaysUp, rev(topPathwaysDown))
  GOBP_results[[i]] <- plotGseaTable(GOBP[topPathways], gene_rank, fgsea_GOBP, gseaParam = 0.5)
}

for (i in seq_along(GOBP_results)) {
  ggsave(filename = paste0("/home/abb/am_single_cell_seq/scienceSignallingResubmission/reviewer2_point5/GO_biological_process_cluster_",i,".pdf"), GOBP_results[[i]], width = 15, height = 7.43)
}


#######################################################################
# Patient scRNA-seq (5 GBM samples): Cell Ranger output -> merged, annotated Seurat object
#
# Input : Cell Ranger `filtered_feature_bc_matrix` of each sample
# Output: patient_scrna_annotated.rds (Seurat object, 16,323 cells; major cell types annotated)
#
# Run from the repository root. Seurat v4 was used.
#######################################################################
library(Seurat)
library(dplyr)
source("R_functions/sc_functions.R")   # DoubletFun()

#---------------- paths (edit) ----------------
cellranger_dir <- "/path/to/cellranger_scrna"  # contains <sample>_count/outs/...
out_dir        <- "output/patient_scrna"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#---------------- samples and QC thresholds ----------------
samples <- c("BWH2", "BWH4", "MGH235", "MGH237", "MGH238")
min_features <- c(BWH2 = 1000, BWH4 = 1000, MGH235 = 500, MGH237 = 1000, MGH238 = 1000)  # nFeature_RNA > x
max_percent_mt <- 20                                                                      # percent.MT < 20
# nCount_RNA < 99th percentile (per sample)

#---------------- standard processing function ----------------
run_rna_processing <- function(object, res = 0.8) {
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData(features = rownames(object))
  object <- RunPCA(object, features = VariableFeatures(object), npcs = 70)
  object <- RunUMAP(object, dims = 1:30)
  # NOTE: the original code wrote `FindClusters(resolustion = 0.6)` (typo), so Seurat's default resolution (0.8) was used.
  object <- FindNeighbors(object, dims = 1:30) %>% FindClusters(resolution = res)
  return(object)
}

#---------------- 1. read data, per-sample QC ----------------
sample_filtered_list <- list()
for (s in samples) {
  counts <- Read10X(file.path(cellranger_dir, paste0(s, "_count/outs/filtered_feature_bc_matrix/")))
  ob <- CreateSeuratObject(counts, assay = "RNA")
  ob <- PercentageFeatureSet(ob, pattern = "^MT-", col.name = "percent.MT")
  ob <- subset(ob, subset = nCount_RNA < quantile(ob$nCount_RNA, 0.99) &
                 nFeature_RNA > min_features[[s]] & percent.MT < max_percent_mt)
  ob <- run_rna_processing(ob)
  # doublet removal (DoubletFinder, expected doublet rate 5.5%)
  ob <- DoubletFun(ob, doubeltrate = 0.055)
  sample_filtered_list[[s]] <- ob
}

#---------------- 2. merge singlets, re-process ----------------
patient_rna <- merge(x = sample_filtered_list[[1]], y = sample_filtered_list[-1], add.cell.ids = names(sample_filtered_list))
patient_rna <- subset(patient_rna, doublet == "Singlet")
patient_rna <- run_rna_processing(patient_rna)
patient_rna$sample <- gsub("_.*", "", colnames(patient_rna))

#---------------- 3. major cell type annotation ----------------
# clusters at resolution 0.2 were annotated by marker genes
# (macrophage: CD14/CSF1R..., T cell: CD3E/CD28..., oligodendrocyte: MOG/PLP1/MAG..., rest = malignant)
patient_rna <- FindClusters(patient_rna, resolution = 0.2)
patient_rna <- RenameIdents(patient_rna,
                            "1" = "Macrophage", "11" = "Macrophage", "10" = "T_cell", "7" = "Oligodendrocyte",
                            "0" = "Malignant cells", "2" = "Malignant cells", "3" = "Malignant cells", "4" = "Malignant cells",
                            "5" = "Malignant cells", "6" = "Malignant cells", "8" = "Malignant cells", "9" = "Malignant cells")

# This object is the starting point of 02_cnv_refine_malignant_and_state.R
# (originally saved as 02.seurat/patient_scrna_annotated.rds)
saveRDS(patient_rna, file = file.path(out_dir, "patient_scrna_annotated.rds"))

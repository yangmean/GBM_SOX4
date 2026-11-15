#######################################################################
# Export the processed data used for the data release (GEO / Zenodo upload)
# Inputs are the outputs of the 01-04 folders; bulk RNA-seq is in 04_bulk_rnaseq/01_assemble_count_matrix.R
#######################################################################
library(Seurat)
upload_dir <- "output/data_upload"
dir.create(upload_dir, recursive = TRUE, showWarnings = FALSE)

# NOTE: the released patient objects are the "unclassified" versions (04_unclassified_state_annotation.R), i.e. the same
# state labels used by all downstream scATAC analyses (RNA_major_state / ATAC_major_state contain an "unclassify" class).

#---------------- 1. patient scRNA-seq ----------------
patient_rna <- readRDS("output/patient_scrna/patient_scrna_annotated_unclassified.rds")
# drop intermediate columns (extra clustering resolutions and the CNA helper columns)
for (col in c("RNA_snn_res.0.1", "RNA_snn_res.0.2", "RNA_snn_res.0.8", "cnv_cor", "cnv_signal", "final")) patient_rna[[col]] <- NULL
saveRDS(patient_rna, file = file.path(upload_dir, "GBM_scRNA_processed.rds"))

#---------------- 2. patient scATAC-seq ----------------
patient_atac <- readRDS("output/patient_scatac/patient_scatac_signac_unclassified.rds")
for (col in c("major_final", "Clusters")) patient_atac[[col]] <- NULL
saveRDS(patient_atac, file = file.path(upload_dir, "GBM_scATAC_processed.rds"))

#---------------- 3. gliomasphere scRNA-seq: raw count matrix of each sample ----------------
# object `sample` value -> name used in the file
export_samples <- c(MGG75_SOX4oe_OE        = "MGG75_SOX4oe_OE",
                    MGG75_SOX4oe_CTRL      = "MGG75_SOX4oe_CTRL",
                    MGG75_SOX4kd_KD        = "MGG75_SOX4kd_KD",
                    MGG75_SOX4kd_CTRL      = "MGG75_SOX4kd_CTRL",
                    MGG23_SOX4kd_sg2       = "MGG23_SOX4kd_KD",
                    MGG23_SOX4kd_control   = "MGG23_SOX4kd_CTRL",
                    MGG87_SOX4kd_KD        = "MGG87_SOX4kd_KD",
                    MGG87_SOX4kd_CTRL      = "MGG87_SOX4kd_CTRL")
gliomasphere_rna <- readRDS("output/gliomasphere_scrna/gliomasphere_scrna_all_samples.rds")
for (s in names(export_samples)) {
  ob   <- subset(gliomasphere_rna, sample == s)
  expr <- as.matrix(GetAssayData(ob, slot = "count", assay = "RNA"))
  write.table(expr, file = file.path(upload_dir, paste0(export_samples[[s]], "_expression_mat.csv")),
              sep = ",", col.names = TRUE, row.names = TRUE, quote = FALSE)
}

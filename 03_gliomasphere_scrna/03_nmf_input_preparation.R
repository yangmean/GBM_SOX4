#######################################################################
# Gliomasphere scRNA-seq SOX4 OE / KD, step 5: prepare the NMF input matrices (one per control sample)
#
# Input : output/gliomasphere_scrna/gliomasphere_scrna_all_samples.rds   (02_merge_all_samples.R)
# Output: output/gliomasphere_scrna/NMF/NMF_in/<nmf_name>.rds   (gene x cell matrix, centred log2(CPM/10 + 1), negatives set to 0)
#
# Only the CONTROL samples whose NMF programmes are used in the final analysis (05_meta_program_generation.R) are prepared:
#   MGG75 (SOX4-KD experiment), GS143 (SOX4-OE experiment), MGG23 (SOX4-KD experiment), MGG87 (SOX4-KD experiment).
# Matrix (cell_gene_matrix() in R_functions/sc_functions.R): CPM ("RC", scale factor 1e6) -> log2(CPM/10 + 1) -> genes with mean > 2
#   -> top 5000 expressed genes (variable = FALSE) -> row-centred -> values < 0 set to 0.
#
# Next step: 04_nmf_run.R (NMF itself, run on the server).
# Packages: Seurat (v4), scalop
#######################################################################
library(Seurat)
source("R_functions/sc_functions.R")   # cell_gene_matrix()

#---------------- paths (edit) ----------------
out_dir <- "output/gliomasphere_scrna"
nmf_in_dir <- file.path(out_dir, "NMF/NMF_in")
dir.create(nmf_in_dir, recursive = TRUE, showWarnings = FALSE)

#---------------- control samples (Seurat `sample` -> file name used for the NMF) ----------------
# the MGG23 file is named ..._CTRL (not ..._control) so that its programmes are called MGG23_SOX4kd_CTRL.k<k>.<n> in 07_
nmf_samples <- c(MGG75_SOX4kd_CTRL = "MGG75_SOX4kd_CTRL",
                 GS143_SOX4oe_CTRL = "GS143_SOX4oe_CTRL",
                 MGG23_SOX4kd_control = "MGG23_SOX4kd_CTRL",
                 MGG87_SOX4kd_CTRL = "MGG87_SOX4kd_CTRL")

#---------------- 1. matrix for each control sample ----------------
patient_rna <- readRDS(file.path(out_dir, "gliomasphere_scrna_all_samples.rds"))
for (s in names(nmf_samples)) {
  ob <- subset(patient_rna, sample == s)
  ob <- NormalizeData(ob)
  mat <- cell_gene_matrix(ob, variable = FALSE, nhigh = 5000, normalize_method = "RC", min_thresh = 2)
  saveRDS(mat, file = file.path(nmf_in_dir, paste0(nmf_samples[[s]], ".rds")))
}

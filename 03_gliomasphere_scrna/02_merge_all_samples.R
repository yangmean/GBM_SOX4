#######################################################################
# Gliomasphere scRNA-seq, step 2: process the hashed 10x runs and the MGG23 SOX4-KD runs, merge into one object
#         (16 samples, 40,692 cells)
#
# Input : Cell Ranger `filtered_feature_bc_matrix` of the 4 hashed runs and CB_hash_assign.csv of each run (from 01_hashtag_assignment.R)
#         Cell Ranger `filtered_feature_bc_matrix` of the 3 MGG23 SOX4-KD runs (control, sg1, sg2; separate 10x runs, no hashing)
# Output: gliomasphere_scrna_all_samples.rds
#
# Seurat v4
#######################################################################
library(Seurat)
library(dplyr)
source("R_functions/sc_functions.R")   # scRNA.process(), DoubletFun()

#---------------- paths (edit) ----------------
hash_root_dir <- "/path/to/hashed_runs"   # <run>/outs/... and 02.hash_tag/<run>/CB_hash_assign.csv
kd_root_dir   <- "/path/to/mgg23_sox4kd_runs"        # MGG23 SOX4-KD runs
out_dir       <- "output/gliomasphere_scrna"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ribosome <- read.table("reference/Ribosome_KEGG.csv", sep = ",", header = TRUE, check.names = FALSE)

#######################################################################
# A. Hashed runs (12 samples): demultiplex, merge, QC
#######################################################################
#---------------- 10x runs and hashtag -> sample name ----------------
hash_map <- list(
  MGG23_SOX4_CTRL_OE       = c(A0251 = "MGG23_SOX4oe_CTRL", A0252 = "MGG23_SOX4oe_OE"),
  MGG75_GS143_SOX4_CTRL_OE = c(A0251 = "MGG75_SOX4oe_CTRL", A0252 = "MGG75_SOX4oe_OE",
                               A0253 = "GS143_SOX4oe_CTRL", A0254 = "GS143_SOX4oe_OE"),
  MGG75_SOX4_CTRL_KD       = c(A0251 = "MGG75_SOX4kd_CTRL", A0252 = "MGG75_SOX4kd_KD"),
  MGG87_GS143_SOX4_CTRL_KD = c(A0251 = "MGG87_SOX4kd_CTRL", A0252 = "MGG87_SOX4kd_KD",
                               A0253 = "GS143_SOX4kd_CTRL", A0254 = "GS143_SOX4kd_KD")
)

#---------------- read each run, add the hashtag-based sample name ----------------
run_list <- list()
for (run in names(hash_map)) {
  ob <- CreateSeuratObject(Read10X(file.path(hash_root_dir, run, "outs/filtered_feature_bc_matrix/")))
  hash <- read.table(file.path(hash_root_dir, "02.hash_tag", run, "CB_hash_assign.csv"), sep = ",", header = TRUE, check.names = FALSE)
  rownames(hash) <- paste0(hash$CB, "-1")
  hash$sample <- unname(hash_map[[run]][hash$assignment])      # hashtag -> sample
  hash$sample[is.na(hash$sample)] <- "undetermined"            # unassigned cells
  run_list[[run]] <- AddMetaData(ob, metadata = hash[, "sample", drop = FALSE])
}

#---------------- merge and QC ----------------
gliomasphere_rna_raw <- merge(run_list[[1]], run_list[-1])
gliomasphere_rna_raw <- PercentageFeatureSet(gliomasphere_rna_raw, pattern = "^MT-", col.name = "percent.mt")
gliomasphere_rna_raw <- PercentageFeatureSet(gliomasphere_rna_raw, features = intersect(rownames(gliomasphere_rna_raw), ribosome$Symbol), col.name = "percent.ribosome")

# QC: > 2000 detected genes, < 10 % mitochondrial reads, hashtag-assigned cells only
gliomasphere_rna <- subset(gliomasphere_rna_raw, nFeature_RNA > 2000 & percent.mt < 10 & !sample %in% c("undetermined", "NA"))
gliomasphere_rna <- CellCycleScoring(gliomasphere_rna, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)

#######################################################################
# B. MGG23 SOX4-KD runs (control, sg1, sg2): QC, doublet removal, merge
#######################################################################
kd_runs <- c(control = "SOX4_KD_ck_count", sg1 = "SOX4_KD_sg1_count", sg2 = "SOX4_KD_sg2_count")

filter_list <- list()
for (n in names(kd_runs)) {
  counts <- Read10X(file.path(kd_root_dir, kd_runs[[n]], "outs/filtered_feature_bc_matrix/"))
  ob <- CreateSeuratObject(counts, assay = "RNA", min.cells = 3)
  ob <- PercentageFeatureSet(ob, pattern = "^MT-", col.name = "percent.MT")
  ob <- scRNA.process(ob)                                                    # normalise / PCA / UMAP / clusters (needed by DoubletFinder)
  ob <- subset(ob, subset = nFeature_RNA > 2000 & percent.MT < 20)          # > 2000 genes, < 20 % mito (PCA of the unfiltered object is kept)
  ob <- DoubletFun(ob, doubeltrate = 0.055)                                  # DoubletFinder, 5.5 %
  filter_list[[n]] <- subset(ob, doublet == "Singlet")
}
mgg23_kd <- merge(filter_list[[1]], filter_list[-1], add.cell.ids = names(kd_runs))
mgg23_kd$orig.ident <- sapply(strsplit(colnames(mgg23_kd), "_"), `[`, 1)   # control / sg1 / sg2

#######################################################################
# C. Merge: make the MGG23 KD object look like the hashed samples (same metadata columns), then merge
#######################################################################
mgg23_kd$sample <- paste0("MGG23_SOX4kd_", mgg23_kd$orig.ident)        # MGG23_SOX4kd_control / _sg1 / _sg2
mgg23_kd <- CellCycleScoring(mgg23_kd, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)
mgg23_kd <- PercentageFeatureSet(mgg23_kd, features = intersect(rownames(mgg23_kd), ribosome$Symbol), col.name = "percent.ribosome")
mgg23_kd$percent.MT <- NULL
mgg23_kd$percent.housekeeping <- NULL
mgg23_kd$doublet <- NULL

gliomasphere_rna <- merge(gliomasphere_rna, mgg23_kd)
saveRDS(gliomasphere_rna, file = file.path(out_dir, "gliomasphere_scrna_all_samples.rds"))

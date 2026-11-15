#######################################################################
# Patient scRNA-seq: refine malignant cells with infercna, cell cycle, malignant cell states
#
# Input : output/patient_scrna/patient_scrna_annotated.rds  (from 01_preprocess_cluster_annotate.R)
# Output: patient_scrna_annotated.rds           (all cells, adds cnv_signal / cnv_cor / final / Phase / RNA_major_state)
#         patient_scrna_malignant.rds (malignant cells only, with state scores)
#
# Packages: Seurat (v4), infercna, scalop, dplyr, ggdendro, parallelDist
#######################################################################
library(Seurat)
library(dplyr)
library(infercna)
source("R_functions/sc_functions.R")   # count2tpm(), tpm2log(), Assign_sig()

out_dir <- "output/patient_scrna"
gbm_signatures <- readRDS("reference/Signatures_GBM.rds")   # Neftel-type GBM signatures; AC, MES1, MES2, NPC1, NPC2, OPC = gbm_signatures[c(1, 4:8)]

patient_rna <- readRDS(file.path(out_dir, "patient_scrna_annotated.rds"))
patient_rna$major <- patient_rna@active.ident

#---------------- 1. infercna, one sample at a time ----------------
# reference (normal) cells: 500 cells (down-sampled) of each of oligodendrocyte, macrophage, T cell
# (no seed was set in the original run)
useGenome("hg38")
rna_ref <- subset(patient_rna, major %in% c("Oligodendrocyte", "Macrophage", "T_cell"))
rna_ref@active.ident <- rna_ref$major
rna_ref_downsampled <- subset(rna_ref, downsample = 500)
refcells <- lapply(c("Oligodendrocyte", "Macrophage", "T_cell"), function(ct) {
  colnames(subset(rna_ref_downsampled, major == ct))
})
names(refcells) <- c("Oligodendrocyte", "Macrophage", "T_cell")

rna_by_sample <- SplitObject(subset(patient_rna, cells = setdiff(colnames(patient_rna), colnames(rna_ref_downsampled))),
                                split.by = "sample")
samples <- names(rna_by_sample)

infercna_list <- list()
metadata_list  <- list()
for (s in samples) {
  ob <- rna_by_sample[[s]]
  merge_ob <- merge(ob, rna_ref_downsampled)
  md <- data.frame(cellname = colnames(merge_ob),
                   celltype = c(as.character(ob$major), as.character(rna_ref_downsampled$major)),
                   isREF    = c(rep("False", ncol(ob)), rep("True", ncol(rna_ref_downsampled))))
  merge_count <- as.matrix(GetAssayData(merge_ob, slot = "counts", assay = "RNA"))
  tpmlog <- tpm2log(count2tpm(merge_count))
  tpmlog <- tpmlog[names(sort(rowMeans(tpmlog), decreasing = TRUE)[1:5000]), ]   # top 5000 expressed genes
  infercna_list[[s]] <- infercna(m = tpmlog, refCells = refcells, n = 3000, noise = 0.1, isLog = TRUE, verbose = FALSE)
  md$cnv_signal <- cnaSignal(infercna_list[[s]], gene.quantile = 0.8, refCells = unlist(refcells))
  md$cnv_cor    <- cnaCor(infercna_list[[s]],    gene.quantile = 0.8, refCells = unlist(refcells))
  metadata_list[[s]] <- md
}
saveRDS(infercna_list, file = file.path(out_dir, "patient_scrna_infercna_values.rds"))

#---------------- 2. correlation + hierarchical clustering of the CNA profile (per sample) ----------------
cna_hclust_list <- list()
for (s in samples) {
  cna_data <- infercna_list[[s]]
  cna_data <- cna_data[, grep(s, colnames(cna_data))]          # keep the cells of this sample (drop reference cells)
  cna_cor  <- cor(cna_data)
  cna_hclust_list[[s]] <- hclust(parallelDist::parDist(1 - cna_cor, threads = 8, method = "euclidean"), method = "ward.D2")
}

# number of clusters and the cluster that carries the tumor CNA, decided by the heatmap
cut_k        <- c(BWH2 = 2, BWH4 = 2, MGH237 = 2, MGH235 = 3, MGH238 = 8)
malignant_cl <- c(BWH2 = 1, BWH4 = 1, MGH237 = 1, MGH235 = 1, MGH238 = 6)

#---------------- 3. final malignant call ('final') ----------------
meta_final_list <- list()
for (s in samples) {
  md <- metadata_list[[s]]
  cl <- cutree(cna_hclust_list[[s]], k = cut_k[[s]])
  md$cluster <- cl[md$cellname]
  md$final <- md$celltype
  # "Malignant cells" without the tumor CNA pattern are labelled "Others"
  md$final[md$celltype == "Malignant cells" & md$isREF == "False" & md$cluster != malignant_cl[[s]]] <- "Others"
  meta_final_list[[s]] <- md
}
meta_df <- do.call(rbind, meta_final_list)
meta_df <- rbind(meta_df[meta_df$isREF == "False", ],
                 meta_df[meta_df$isREF == "True" & !duplicated(meta_df$cellname), ])   # reference cells appear in every sample
# (reference cells were run in every sample; cnv_* of a reference cell is taken from the first sample run.
#  These cnv_* columns are removed again before the data are uploaded, `final` is identical across runs.)
rownames(meta_df) <- meta_df$cellname
patient_rna <- AddMetaData(patient_rna, metadata = meta_df[, c("cnv_signal", "cnv_cor", "final")])

#---------------- 4. cell cycle and malignant cell states ----------------
patient_rna <- CellCycleScoring(patient_rna, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)

sig <- gbm_signatures[c(1, 4:8)]   # AC, MES1, MES2, NPC1, NPC2, OPC
patient_rna_malignant <- subset(patient_rna, final == "Malignant cells")
tmp <- Assign_sig(patient_rna_malignant, sig = sig, hybrid = FALSE, unclassify = FALSE)   # AddModuleScore + highest-score state
score_cols <- paste0(names(sig), seq_along(sig))                                          # AC1, MES12, MES23, NPC14, NPC25, OPC6
state_meta <- tmp@meta.data[, c(score_cols, "state")]
rm(tmp)
colnames(state_meta) <- gsub("[0-9]$", "", colnames(state_meta))   # AC, MES1, MES2, NPC1, NPC2, OPC, state
state_meta$state     <- gsub("[0-9]$", "", state_meta$state)
patient_rna_malignant <- AddMetaData(patient_rna_malignant, metadata = state_meta)

# RNA_major_state: malignant cells -> state; normal cells -> cell type; 'Others' stay 'Others'
RNA_major_state <- rbind(
  data.frame(RNA_major_state = patient_rna_malignant$state, row.names = colnames(patient_rna_malignant)),
  data.frame(RNA_major_state = subset(patient_rna, final %in% c("Macrophage", "Oligodendrocyte", "T_cell"))$final,
             row.names = colnames(subset(patient_rna, final %in% c("Macrophage", "Oligodendrocyte", "T_cell")))),
  data.frame(RNA_major_state = subset(patient_rna, final == "Others")$final,
             row.names = colnames(subset(patient_rna, final == "Others"))))
patient_rna <- AddMetaData(patient_rna, metadata = RNA_major_state)

saveRDS(patient_rna,           file = file.path(out_dir, "patient_scrna_annotated.rds"))
saveRDS(patient_rna_malignant, file = file.path(out_dir, "patient_scrna_malignant.rds"))

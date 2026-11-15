#######################################################################
# Patient scATAC-seq, step 4: "unclassified" state annotation (used for all downstream state-level analyses)
#
# Input : patient_scatac_signac.rds   (from 03_signac_object_and_annotation.R; columns Activity_anno, predicted.id)
#         patient_scrna_annotated.rds, patient_scrna_malignant.rds   (patient scRNA-seq, ../01_patient_scrna)
# Output: patient_scrna_malignant_unclassified.rds, patient_scrna_annotated_unclassified.rds   (RNA state with an extra "unclassify" class)
#         patient_scatac_signac_unclassified.rds  (adds ATAC_major_state, ATAC_major_4_state; predicted.id re-computed)
#         figures/scATAC_annotation_{6,4}state_fraction_tile_plot.pdf
#
# How this differs from step 3:
#   * scRNA: Assign_sig(unclassify = TRUE): cells whose top module score is < 0.3 are labelled "unclassify" (see unclassify_identity()
#     in sc_functions.R). The "unclassify" cells are removed from the scRNA reference used for label transfer.
#   * scATAC malignant cells: the label transfer of step 3 is repeated with this reference; ATAC_major_state is the RNA-predicted
#     label ONLY IF it agrees with the gene-activity label (Activity_anno), otherwise "unclassify".
#   Non-malignant cells keep the step-3 predicted.id; cells without CNA call keep "Unsolved".
#
# Packages: Seurat (v4), Signac, ggplot2, reshape2
#######################################################################
library(Seurat)
library(Signac)
library(ggplot2)
source("R_functions/sc_functions.R")   # Assign_sig(), scRNA.process(), scATAC_frag_process(), custom_magma

#---------------- paths (edit) ----------------
patient_rna_file <- "output/patient_scrna/patient_scrna_annotated.rds"
patient_rna_malignant_file <- "output/patient_scrna/patient_scrna_malignant.rds"
patient_atac_file    <- "output/patient_scatac/patient_scatac_signac.rds"
rna_out_dir    <- "output/patient_scrna"
out_dir        <- "output/patient_scatac"
fig_dir        <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
gbm_signatures <- readRDS("reference/Signatures_GBM.rds")
sig <- gbm_signatures[c(1, 4:8)]    # AC, MES1, MES2, NPC1, NPC2, OPC
score_cols <- paste0(names(sig), seq_along(sig))    # AddModuleScore names: AC1, MES12, MES23, NPC14, NPC25, OPC6

#---------------- 1. scRNA-seq: malignant states with the "unclassify" class ----------------
patient_rna <- readRDS(patient_rna_file)
rna_malignant <- readRDS(patient_rna_malignant_file)
old_cols <- c(names(sig), "state")                  # remove the states / scores from step 02 of the scRNA pipeline
rna_malignant@meta.data <- rna_malignant@meta.data[, !colnames(rna_malignant@meta.data) %in% old_cols]

tmp <- Assign_sig(rna_malignant, sig = sig, hybrid = FALSE, unclassify = TRUE)
state_meta <- tmp@meta.data[, c(score_cols, "state")]
rm(tmp)
colnames(state_meta) <- gsub("[0-9]$", "", colnames(state_meta))
state_meta$state <- gsub("[0-9]$", "", state_meta$state)
rna_malignant <- AddMetaData(rna_malignant, metadata = state_meta)

# RNA_major_state: malignant -> state (incl. unclassify); normal cells -> cell type; Others
RNA_major_state <- rbind(
  data.frame(RNA_major_state = rna_malignant$state, row.names = colnames(rna_malignant)),
  data.frame(RNA_major_state = subset(patient_rna, final %in% c("Macrophage", "Oligodendrocyte", "T_cell"))$final,
             row.names = colnames(subset(patient_rna, final %in% c("Macrophage", "Oligodendrocyte", "T_cell")))),
  data.frame(RNA_major_state = subset(patient_rna, final == "Others")$final,
             row.names = colnames(subset(patient_rna, final == "Others"))))
patient_rna <- AddMetaData(patient_rna, metadata = RNA_major_state)
saveRDS(rna_malignant, file.path(rna_out_dir, "patient_scrna_malignant_unclassified.rds"))
saveRDS(patient_rna, file.path(rna_out_dir, "patient_scrna_annotated_unclassified.rds"))

#---------------- 2. scRNA reference for the malignant label transfer (unclassify removed) ----------------
rna_malignant <- scRNA.process(rna_malignant, res = 0.4)
rna_malignant@active.ident <- factor(rna_malignant$state)
rna_malignant_ds <- subset(rna_malignant, downsample = 500)       # 500 cells per state
rna_malignant_ds <- subset(rna_malignant_ds, state != "unclassify")
rna_malignant_ds <- scRNA.process(rna_malignant_ds, res = 0.4)

#---------------- 3. scATAC malignant cells: label transfer with the new reference ----------------
patient_atac <- readRDS(patient_atac_file)
atac_malignant <- subset(patient_atac, malignant == "Malignant")          # cells with a CNA call
atac_malignant$ATAC_Activity_state <- atac_malignant$Activity_anno    # gene-activity state (Assign_sig, unclassify = FALSE)
atac_malignant@active.ident <- factor(atac_malignant$ATAC_Activity_state)
DefaultAssay(atac_malignant) <- "ATAC"
atac_malignant <- scATAC_frag_process(atac_malignant, res = 0.4)
DefaultAssay(atac_malignant) <- "RNA"
anchors <- FindTransferAnchors(reference = rna_malignant_ds, query = atac_malignant, reduction = "cca")
malignant_pred <- TransferData(anchorset = anchors, refdata = rna_malignant_ds$state,
                               weight.reduction = atac_malignant[["lsi"]], dims = 2:30)[, "predicted.id", drop = FALSE]

#---------------- 4. update predicted.id and define the final ATAC state ----------------
predicted <- scATAC@meta.data[, "predicted.id", drop = FALSE]        # non-malignant / Unsolved cells keep their label
predicted[rownames(malignant_pred), "predicted.id"] <- malignant_pred$predicted.id
patient_atac$predicted.id <- predicted[colnames(patient_atac), "predicted.id"]

# agreement of RNA prediction and gene-activity label = state, otherwise "unclassify"
patient_atac$ATAC_major_state <- ifelse(patient_atac$predicted.id == patient_atac$Activity_anno, patient_atac$predicted.id, "unclassify")
patient_atac$ATAC_major_4_state <- gsub("^MES[12]$", "MES", gsub("^NPC[12]$", "NPC", patient_atac$ATAC_major_state))
saveRDS(patient_atac, file.path(out_dir, "patient_scatac_signac_unclassified.rds"))

#---------------- 5. figure: gene-activity annotation vs RNA label transfer ----------------
state_levels <- list(`6state` = c("MES1", "MES2", "AC", "NPC1", "NPC2", "OPC", "Oligodendrocyte", "Macrophage", "T_cell"),
                     `4state` = c("MES", "AC", "NPC", "OPC", "Oligodendrocyte", "Macrophage", "T_cell"))
meta <- scATAC@meta.data[, c("Activity_anno", "predicted.id")]
for (k in names(state_levels)) {
  m <- meta
  if (k == "4state") m[] <- lapply(m, function(x) gsub("^MES[12]$", "MES", gsub("^NPC[12]$", "NPC", x)))
  tab <- as.matrix(table(m$Activity_anno, m$predicted.id))
  frac <- tab / rowSums(tab)                                  # fraction of each activity class (row) per RNA label
  frac_df <- reshape2::melt(frac, varnames = c("Activity_anno", "RNA_Prediction"), value.name = "Freq")
  frac_df <- frac_df[!frac_df$Activity_anno %in% c("Unsolved", "unclassify") & !frac_df$RNA_Prediction %in% c("Unsolved", "unclassify"), ]
  frac_df$Activity_anno <- factor(frac_df$Activity_anno, levels = state_levels[[k]])
  frac_df$RNA_Prediction <- factor(frac_df$RNA_Prediction, levels = state_levels[[k]])
  pdf(file.path(fig_dir, paste0("scATAC_annotation_", k, "_fraction_tile_plot.pdf")), width = 9, height = 7.5)
  print(ggplot(frac_df, aes(x = Activity_anno, y = RNA_Prediction, fill = Freq)) +
    geom_tile() +
    scale_fill_gradientn(name = "Fraction of cells", colours = custom_magma) +
    xlab("Cell type annotation (ATAC activity)") + ylab("Cell type annotation (RNA imputation)") +
    labs(title = "scATAC-seq data annotation") +
    theme(panel.grid = element_blank(), panel.background = element_rect(fill = "white", color = "black"),
          legend.key = element_blank(), legend.title = element_text(size = 15),
          axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1)))
  dev.off()
}

#######################################################################
# Patient scATAC-seq, step 6: chromVAR motif deviations in the malignant cells and motif-activity markers per state
#
# Input : patient_scatac_signac_unclassified.rds  (from 04_unclassified_state_annotation.R)
# Output: patient_scatac_malignant_chromvar.rds  (malignant cells with state MES1/MES2/AC/NPC1/NPC2/OPC; assay chromvar,
#         746 JASPAR2020 vertebrate CORE motifs; ATAC_major_4_state, ATAC_major_2_state)
#         scATAC_malignant_motif_activity_{4state,2state}.rds  (presto Wilcoxon table of chromVAR z-scores: group, logFC, auc, padj, gene)
#
# Packages: Signac, Seurat, JASPAR2020, TFBSTools, BSgenome.Hsapiens.UCSC.hg38, presto
#######################################################################
library(Signac)
library(Seurat)
library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Hsapiens.UCSC.hg38)
library(presto)
source("02_patient_scatac/motif_helper_functions.r")   # collapse_state2()

#---------------- paths (edit) ----------------
patient_atac_file <- "output/patient_scatac/patient_scatac_signac_unclassified.rds"
out_dir <- "output/patient_scatac"

#---------------- 1. malignant cells with a state call (unclassified cells removed) ----------------
patient_atac <- readRDS(patient_atac_file)
atac_malignant <- subset(patient_atac, ATAC_major_state %in% c("MES1", "MES2", "AC", "NPC1", "NPC2", "OPC"))
DefaultAssay(atac_malignant) <- "ATAC"

#---------------- 2. motifs + chromVAR ----------------
pfm <- getMatrixSet(x = JASPAR2020, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
atac_malignant <- AddMotifs(atac_malignant, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)
atac_malignant <- RunChromVAR(atac_malignant, genome = BSgenome.Hsapiens.UCSC.hg38)

atac_malignant$ATAC_major_4_state <- gsub("^MES[12]$", "MES", gsub("^NPC[12]$", "NPC", atac_malignant$ATAC_major_state))
atac_malignant$ATAC_major_2_state <- collapse_state2(atac_malignant$ATAC_major_4_state)    # AC_MES vs NPC_OPC
saveRDS(atac_malignant, file.path(out_dir, "patient_scatac_malignant_chromvar.rds"))

#---------------- 3. motif activity (chromVAR z-score) markers per state, 4 states and 2 states ----------------
for (g in c("4", "2")) {
  tab <- wilcoxauc(atac_malignant, group_by = paste0("ATAC_major_", g, "_state"), assay = "data", seurat_assay = "chromvar")
  tab$gene <- ConvertMotifID(atac_malignant, id = tab$feature)     # motif ID -> TF name
  saveRDS(tab, file.path(out_dir, paste0("scATAC_malignant_motif_activity_", g, "state.rds")))
}

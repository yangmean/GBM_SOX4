#######################################################################
# Patient scATAC-seq, step 10: reproducibility of the TF ranking in individual sample-state groups (replicates)
#
# Input : patient_scatac_malignant_chromvar.rds   (06_chromvar_motif_deviation.R)
#         patient_scatac_motif_rank_clustering.rds     (08_motif_activity_heatmap_clustering.R; TF class / cluster annotation)
#         patient_scrna_malignant_unclassified.rds             (04_unclassified_state_annotation.R)
# Output: figures/scATAC_top50_motifs_each_sample_state_rank.pdf  (rank of the top-50 motifs of each sample-state)
#         patient_scrna_tf_expression_per_sample_state.rds                (average TF expression per sample-state, scRNA)
#
# Only sample-state groups with enough cells (> 30; chosen by hand from the cell-count table printed below) are used.
# Packages: Seurat, presto, dplyr, reshape2, pheatmap, RColorBrewer
#######################################################################
library(Seurat)
library(Signac)
library(presto)
library(dplyr)
library(reshape2)
library(pheatmap)
library(RColorBrewer)
source("02_patient_scatac/motif_helper_functions.r")   # collapse_state4(), motif_gene_expression()

#---------------- paths (edit) ----------------
chromvar_file <- "output/patient_scatac/patient_scatac_malignant_chromvar.rds"
heatmap_data_file <- "output/patient_scatac/patient_scatac_motif_rank_clustering.rds"
patient_rna_malignant_file <- "output/patient_scrna/patient_scrna_malignant_unclassified.rds"
out_dir <- "output/patient_scatac"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# sample-state groups kept (> 30 cells); order = column order of the heatmap
ATAC_keep <- c("BWH4_AC", "BWH8_AC", "BWH2_MES", "BWH4_MES", "BWH8_MES", "MGH235_MES", "BWH2_NPC", "BWH8_NPC", "MGH237_NPC", "MGH244_NPC",
               "BWH4_OPC", "MGH244_OPC")
RNA_keep <- c("BWH2_AC", "BWH4_AC", "MGH237_AC", "BWH2_MES", "BWH4_MES", "MGH235_MES", "MGH237_MES", "BWH2_NPC", "MGH237_NPC", "BWH4_OPC")
n_top <- 50
n_cells <- 100            # cells per sample-state (down-sampling; no fixed seed in the original)

#---------------- 1. scATAC: motif activity rank in each sample-state ----------------
atac_malignant <- readRDS(chromvar_file)
atac_malignant$sample_state <- paste0(atac_malignant$Sample, "_", atac_malignant$ATAC_major_4_state)
print(table(atac_malignant$Sample, atac_malignant$ATAC_major_4_state))     # cell counts, used to choose ATAC_keep
atac_rep <- subset(atac_malignant, sample_state %in% ATAC_keep)
atac_rep@active.ident <- factor(atac_rep$sample_state, levels = ATAC_keep)
atac_rep <- subset(atac_rep, downsample = n_cells)

rep_motif <- wilcoxauc(atac_rep, group_by = "sample_state", assay = "data", seurat_assay = "chromvar")
rep_motif$gene <- ConvertMotifID(atac_rep, id = rep_motif$feature)
n_motif <- length(unique(rep_motif$gene))
rep_motif <- rep_motif %>% group_by(group) %>% mutate(rank = n_motif + 1 - rank(avgExpr)) %>% ungroup()    # 1 = highest mean z-score
top_tf <- rep_motif %>% group_by(group) %>% slice_min(rank, n = n_top)
rank_mat <- dcast(rep_motif, gene ~ group, value.var = "rank")
rank_mat <- rank_mat[rank_mat$gene %in% unique(top_tf$gene), ]
rownames(rank_mat) <- rank_mat$gene
rank_mat <- rank_mat[, ATAC_keep]

heatmap_data <- readRDS(heatmap_data_file)          # TF class / TF cluster annotation and colours of step 8
pdf(file.path(fig_dir, "scATAC_top50_motifs_each_sample_state_rank.pdf"), width = 25, height = 25)
pheatmap(rank_mat, scale = "none", cluster_rows = TRUE, cluster_cols = FALSE, color = brewer.pal(11, "RdYlBu"),
         annotation_row = heatmap_data$row_anno, annotation_colors = heatmap_data$anno_color)
dev.off()

#---------------- 2. scRNA: average TF expression in each sample-state ----------------
rna_malignant <- readRDS(patient_rna_malignant_file)
rna_malignant$state_4 <- collapse_state4(rna_malignant$state)
rna_malignant <- subset(rna_malignant, state_4 != "unclassify")
rna_malignant$sample_state <- paste0(rna_malignant$sample, "_", rna_malignant$state_4)
rna_rep <- subset(rna_malignant, sample_state %in% RNA_keep)
rna_avg <- wilcoxauc(rna_rep, group_by = "sample_state", assay = "data", seurat_assay = "RNA")
rna_avg <- dcast(rna_avg, feature ~ group, value.var = "avgExpr")
rownames(rna_avg) <- rna_avg$feature
rna_avg$feature <- NULL
motif_expr <- motif_gene_expression(unique(rep_motif$gene), rna_avg, fusion = TRUE)
saveRDS(motif_expr, file.path(out_dir, "patient_scrna_tf_expression_per_sample_state.rds"))

#######################################################################
# Patient scATAC-seq, step 8: single-cell motif-activity heatmap (746 motifs x 1,926 cells) with TF clustering
#
# Input : patient_scatac_malignant_chromvar.rds  (from 06_chromvar_motif_deviation.R)
# Output: patient_scatac_motif_rank_clustering.rds  (plot data: ordered matrix, row/col annotation, colours, labels)
#         figures/scATAC_746_motifs_1926_cells_rank_all.{pdf,tiff}, scATAC_746_motifs_1926_cells_rank_all_subcells.pdf
#
# Method: in every cell the motifs are ranked by chromVAR z-score; up to 500 cells per state (MES, AC, NPC, OPC) are randomly
#         sampled (no fixed seed in the original run, hence 1,926 cells); motifs are clustered (1 - Pearson correlation of the
#         ranks, hclust) and cut into 3 TF clusters. Cells are ordered by state.
# Packages: Seurat, JASPAR2020, TFBSTools, parallelDist, pheatmap, RColorBrewer
#######################################################################
library(Seurat)
library(Signac)
library(JASPAR2020)
library(TFBSTools)
library(parallelDist)
library(pheatmap)
library(RColorBrewer)

#---------------- paths (edit) ----------------
chromvar_file <- "output/patient_scatac/patient_scatac_malignant_chromvar.rds"
out_dir <- "output/patient_scatac"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
state_order <- c("MES", "AC", "NPC", "OPC")
n_cells_per_state <- 500
n_tf_clusters <- 3

#---------------- 1. chromVAR matrix with TF names, rank of the motifs within each cell ----------------
atac_malignant <- readRDS(chromvar_file)
motif_names <- unlist(Motifs(atac_malignant)@motif.names)             # motif ID -> TF name
chromvar <- as.matrix(GetAssayData(atac_malignant, assay = "chromvar"))
rownames(chromvar) <- motif_names[rownames(chromvar)]
chromvar_rank <- apply(chromvar, 2, rank)

#---------------- 2. sample cells per state; cell order = state order ----------------
atac_malignant@active.ident <- factor(atac_malignant$ATAC_major_4_state)
atac_ds <- subset(atac_malignant, downsample = n_cells_per_state)
col_anno <- data.frame(state = factor(atac_ds$ATAC_major_4_state, levels = state_order), row.names = colnames(atac_ds))
col_anno <- col_anno[order(col_anno$state), , drop = FALSE]
col_anno$sample <- gsub("_.*", "", rownames(col_anno))
cell_order <- rownames(col_anno)
mat <- chromvar_rank[, cell_order]

#---------------- 3. cluster the TFs ----------------
TF_hclust <- hclust(parDist(1 - cor(t(mat))))
tf_cluster <- cutree(TF_hclust, k = n_tf_clusters)

# TF family / class from JASPAR
pfm <- getMatrixSet(x = JASPAR2020, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
tf_info <- data.frame(TF = vapply(pfm@listData, function(x) x@name, ""),
                      class = vapply(pfm@listData, function(x) paste(x@matrixClass, collapse = "::"), ""))
tf_info <- tf_info[!duplicated(tf_info$TF), ]
rownames(tf_info) <- tf_info$TF
tf_anno <- data.frame(class = tf_info[rownames(mat), "class"], TF_cluster = tf_cluster[rownames(mat)], row.names = rownames(mat))
mat <- mat[TF_hclust$order, ]
tf_anno <- tf_anno[rownames(mat), ]

#---------------- 4. colours, labelled TFs ----------------
heatmap_color <- rev(brewer.pal(n = 11, "Spectral")[2:11])
sample_color <- c(brewer.pal(9, "Set1"), "#83C0AA")
sample_color <- c(sample_color[1:5], "#CD950C", sample_color[7:10])
names(sample_color) <- c("BWH2", "BWH4", "MGH244", "BWH8", "BWH9", "MGH235", "MGH245", "MGH238", "BWH7", "MGH237")
class_levels <- unique(tf_anno$class)
class_color <- c(brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"), brewer.pal(12, "Set3"), brewer.pal(5, "Pastel1"))[seq_along(class_levels)]
annotation_color <- list(class = setNames(class_color, class_levels),
                         state = c(MES = "#D97A86", AC = "#EEAD0E", OPC = "#228B22", NPC = "#5596BF"),
                         TF_cluster = setNames(c("#527CB8", "#5A9D3D", "#5E50A2"), seq_len(n_tf_clusters)),
                         sample = sample_color)
row_labels <- rownames(mat)       # only SOX / FOS / JUN / NFI / TCF4 / POU TFs are labelled
row_labels[!grepl("SOX|Sox|FOS|JUN|NFI|TCF4|^POU", row_labels)] <- ""

saveRDS(list(data = mat, row_anno = tf_anno, col_anno = col_anno, anno_color = annotation_color,
             row_label = row_labels, heatmap_color = heatmap_color),
        file.path(out_dir, "patient_scatac_motif_rank_clustering.rds"))

#---------------- 5. heatmaps ----------------
draw_heatmap <- function(m) {
  pheatmap(m, cluster_rows = FALSE, cluster_cols = FALSE, scale = "none", show_rownames = TRUE, show_colnames = FALSE, fontsize = 2,
           annotation_row = tf_anno, annotation_col = col_anno, color = heatmap_color, annotation_colors = annotation_color,
           labels_row = row_labels)
}
tiff(file.path(fig_dir, "scATAC_746_motifs_1926_cells_rank_all.tiff"), width = 1500, height = 800)
draw_heatmap(mat)
dev.off()
pdf(file.path(fig_dir, "scATAC_746_motifs_1926_cells_rank_all.pdf"), width = 10, height = 8)
draw_heatmap(mat)
dev.off()
pdf(file.path(fig_dir, "scATAC_746_motifs_1926_cells_rank_all_subcells.pdf"), width = 10, height = 8)   # legend-only version (first 10 cells)
draw_heatmap(mat[, 1:10])
dev.off()

#######################################################################
# Gliomasphere bulk RNA-seq: DESeq2 SOX4 vs control for every cell line (SOX4-OE and SOX4-KD)
#
# Input : output/bulk_rnaseq/Gliomasphere_RNAseq_count_mat.csv   (from 01_assemble_count_matrix.R)
#           -> MGG23_OE, MGG72_OE, MGG87_OE, MGG123_OE, MGG75_KD
#         count_file_extra: raw count table (Merge_count.csv) of the later sequencing batch
#           (batch 3) -> MGG123_KD (not part of the released matrix)
# Output (output/bulk_rnaseq/deseq2/):
#         <line>_SOX4_vs_CTRL_DESeq2.csv      full DESeq2 result table per cell line (SOX4 / CTRL, genes with complete statistics)
#         bulk_rnaseq_deseq2_results.rds   named list of the DESeq2 results (one DESeqResults per line)
#         bulk_rnaseq_log2fc.rds          named list of log2FC vectors, sorted decreasing (GSEA input)
#         bulk_rnaseq_cpm.rds              named list of CPM matrices (samples of each line only)
#
# Packages: DESeq2
#######################################################################
library(DESeq2)

#---------------- paths (edit) ----------------
count_file       <- "output/bulk_rnaseq/Gliomasphere_RNAseq_count_mat.csv"
count_file_extra <- "/path/to/bulk_rnaseq_batch3/Merge_count.csv"
out_dir <- "output/bulk_rnaseq/deseq2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#---------------- 0. sample table: one row per cell line ----------------
# sample columns are named <line>_<CTRL|SOX4>_R<n>, e.g. MGG75_KD_CTRL_R1 / MGG75_KD_SOX4_R1
# source "matrix" = released count matrix; "extra" = count_file_extra, restricted to the replicates kept in the original analysis
# (MGG123_KD_CTRL_R1 was excluded after the replicate check)
cell_lines <- c("MGG23_OE", "MGG72_OE", "MGG87_OE", "MGG123_OE", "MGG75_KD", "MGG123_KD")
source_of  <- c(MGG23_OE = "matrix", MGG72_OE = "matrix", MGG87_OE = "matrix", MGG123_OE = "matrix",
                MGG75_KD = "matrix", MGG123_KD = "extra")
extra_keep <- c("MGG123_KD_CTRL_R2", "MGG123_KD_CTRL_R3", "MGG123_KD_SOX4_R1", "MGG123_KD_SOX4_R2", "MGG123_KD_SOX4_R3")

read_counts <- function(f) {
  x <- read.table(f, sep = ",", check.names = FALSE, header = TRUE)
  rownames(x) <- x$Gene
  x$Gene <- NULL
  x
}
count_mat   <- read_counts(count_file)
count_extra <- read_counts(count_file_extra)[, extra_keep]

get_line_counts <- function(line) {
  tb <- if (source_of[[line]] == "matrix") count_mat else count_extra
  tb[, grepl(paste0("^", line, "_(CTRL|SOX4)_R"), colnames(tb)), drop = FALSE]
}

#---------------- 1. DESeq2 per cell line ----------------
deseq_list <- list()
fc_list    <- list()
cpm_list   <- list()
for (line in cell_lines) {
  data_tb <- get_line_counts(line)
  group   <- sub("_R[0-9]+$", "", colnames(data_tb))                       # <line>_CTRL / <line>_SOX4
  group   <- factor(group, levels = paste0(line, c("_CTRL", "_SOX4")))     # CTRL = reference
  print(table(group))
  colData <- data.frame(row.names = colnames(data_tb), conditions = group)
  dds <- DESeqDataSetFromMatrix(countData = data_tb, colData = colData, design = ~ conditions)
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("conditions", paste0(line, "_SOX4"), paste0(line, "_CTRL")))   # SOX4 vs CTRL
  res <- res[complete.cases(res), ]                                        # unshrunk log2FC, raw p-values (as in the original)
  deseq_list[[line]] <- res

  fc <- res$log2FoldChange
  names(fc) <- rownames(res)
  fc_list[[line]] <- sort(fc, decreasing = TRUE)

  # CPM = count / library size (all genes of the table) * 1e6
  cpm_list[[line]] <- data.frame(t(t(data_tb) / colSums(data_tb) * 1e6), check.names = FALSE)

  write.csv(data.frame(gene = rownames(res), as.data.frame(res)),
            file = file.path(out_dir, paste0(line, "_SOX4_vs_CTRL_DESeq2.csv")), row.names = FALSE)
}
saveRDS(deseq_list, file = file.path(out_dir, "bulk_rnaseq_deseq2_results.rds"))
saveRDS(fc_list,    file = file.path(out_dir, "bulk_rnaseq_log2fc.rds"))
saveRDS(cpm_list,   file = file.path(out_dir, "bulk_rnaseq_cpm.rds"))

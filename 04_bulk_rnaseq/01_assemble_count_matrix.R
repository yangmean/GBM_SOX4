#######################################################################
# Gliomasphere bulk RNA-seq: assemble the raw-count matrix used for the data release
#
# Input : two gene x sample raw count tables (Merge_count.csv) from the sequencing pipeline
#           count_tb1: batch 1  (MGG75 SOX4-KD, MGG123 / MGG87 / MGG72 SOX4-OE)
#           count_tb2: batch 2  (MGG23 SOX4-OE)
# Output: Gliomasphere_RNAseq_count_mat.csv  (genes x 26 samples, only genes present in both tables)
#
# (the original wrote the file with the extension ".cvs" by mistake)
#######################################################################
count_file1 <- "/path/to/bulk_rnaseq_batch1/Merge_count.csv"
count_file2 <- "/path/to/bulk_rnaseq_batch2/Merge_count.csv"
out_file    <- "output/bulk_rnaseq/Gliomasphere_RNAseq_count_mat.csv"
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

count_tb1 <- read.table(count_file1, sep = ",", check.names = FALSE, header = TRUE)
count_tb2 <- read.table(count_file2, sep = ",", check.names = FALSE, header = TRUE)

#---------------- table 1: pick the samples of each cell line and put them in CTRL -> SOX4 order ----------------
# the vector gives the column order within the matched columns (control replicates first)
sample_order <- list(MGG75_KD  = c(2, 5, 6, 3, 1, 4),
                     MGG123_OE = c(6, 3, 1, 4),
                     MGG87_OE  = c(3, 1, 5, 2, 4),
                     MGG72_OE  = c(6, 2, 3, 1, 4, 5))
count1_list <- lapply(names(sample_order), function(g) {
  count_tb1[, grep(g, colnames(count_tb1))][, sample_order[[g]]]
})
merge_count1 <- cbind(count_tb1[, "Gene", drop = FALSE], do.call(cbind, count1_list))

#---------------- table 2: MGG23 SOX4-OE ----------------
rownames(count_tb2) <- count_tb2$Gene
count_tb2$Gene <- NULL
count_tb2 <- count_tb2[, order(colnames(count_tb2))]
colnames(count_tb2) <- c("MGG23_OE_CTRL_R1", "MGG23_OE_CTRL_R2", "MGG23_OE_CTRL_R3",
                         "MGG23_OE_SOX4_R1", "MGG23_OE_SOX4_R2", "MGG23_OE_SOX4_R3",
                         "SOX4_DIL_OE_1", "SOX4_DIL_OE_2", "SOX4_DIL_OE_3")
MGG23_OE_count <- count_tb2[, c(1, 3, 4:6)]          # CTRL_R1, CTRL_R3, SOX4_R1-R3 (CTRL_R2 and the DIL samples are not used)
MGG23_OE_count$Gene <- rownames(MGG23_OE_count)

#---------------- merge ----------------
merge_count <- merge(merge_count1, MGG23_OE_count, by = "Gene", all = FALSE)
write.table(merge_count, file = out_file, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE)

#######################################################################
# Gliomasphere scRNA-seq SOX4 OE / KD, step 8: score all cells with the MPs, assign states, state composition and score shifts
#
# Input : output/gliomasphere_scrna/gliomasphere_scrna_all_samples.rds                 (02_merge_all_samples.R)
#         output/gliomasphere_scrna/meta_programmes/refined_MP_signatures.rds, comparison_table.csv   (05_meta_program_generation.R)
# Output: output/gliomasphere_scrna/state_composition/
#           centered_score_table_with_state.rds   per cell: AC, MES, CC, OPC, NPC score (treated cells centred on the control median),
#                                                 max_state, is_Cycling, state, x_axis / y_axis (4-state scatter coordinates)
#           raw_score_table.rds                   same axes, raw (un-centred) module scores
#           state_composition.csv / _cell_proportion_pie.pdf    cells per state in every sample (summary figure)
#           raw_score_shift_stats.csv / _barplot.pdf            treated vs control change of the raw scores (Wilcoxon, BH FDR)
#
# Method, for every comparison (control vs SOX4-OE or -KD sample of the same cell line; see comparison_table.csv):
#   1. control + treated cells: log-normalise, module score (AddModuleScore) of the refined MPs of the cell line.
#   2. MP -> axis: AC_like = AC, MES1_like / MES2_like = MES, CC_like = CC, OPC_like = OPC, NPC1_like = NPC (an axis without MP = NA).
#   3. treated-cell scores are centred by subtracting the median score of the control cells (control cells stay raw).
#   4. state: NA axes set to -10; "unclassify" if the highest score < 0.2 (unclassify_identity(max = 0.2)), otherwise the
#      axis with the highest score; cells whose top axis is CC are flagged is_Cycling and given their best non-cycling state (AC/MES/OPC/NPC).
#   5. composition: percentage of cells per state per sample; shift: mean raw score treated - control, Wilcoxon test, BH FDR per comparison.
#
# Packages: Seurat (v4), dplyr, ggplot2, reshape2
#######################################################################
library(Seurat)
library(dplyr)
library(ggplot2)
source("R_functions/sc_functions.R")   # unclassify_identity(), State_scatter(), malignant_state_color

#---------------- paths (edit) ----------------
out_dir <- "output/gliomasphere_scrna"
mp_dir <- file.path(out_dir, "meta_programmes")
res_dir <- file.path(out_dir, "state_composition")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

patient_rna <- readRDS(file.path(out_dir, "gliomasphere_scrna_all_samples.rds"))
MP_all <- readRDS(file.path(mp_dir, "refined_MP_signatures.rds"))
comparison_table <- read.csv(file.path(mp_dir, "comparison_table.csv"))

axes <- c("AC", "MES", "CC", "OPC", "NPC")
axis_pattern <- c(AC = "^AC_like", MES = "^MES[12]_like", CC = "^CC_like", OPC = "^OPC_like", NPC = "^NPC[12]_like")
noncycling_axes <- c("AC", "MES", "OPC", "NPC")
mp_to_axis <- function(score) {
  out <- sapply(axes, function(a) {
    m <- grep(axis_pattern[[a]], colnames(score))
    if (length(m) == 0) rep(NA_real_, nrow(score)) else apply(score[, m, drop = FALSE], 1, max)
  })
  rownames(out) <- rownames(score)
  data.frame(out)
}

#---------------- 1. MP scores of control and treated cells, centred on the control median ----------------
raw_list <- list()
centered_list <- list()
for (i in seq_len(nrow(comparison_table))) {
  cmp <- comparison_table[i, ]
  mp <- MP_all[[cmp$mp_source]]
  ob <- subset(patient_rna, sample %in% c(cmp$control, cmp$treated))
  ob <- NormalizeData(ob)
  ob <- AddModuleScore(ob, features = mp, name = names(mp))
  score <- ob@meta.data[, paste0(names(mp), seq_along(mp)), drop = FALSE]
  colnames(score) <- names(mp)

  is_ctrl <- ob$sample == cmp$control
  ctrl_median <- apply(score[is_ctrl, , drop = FALSE], 2, median)
  score_c <- score
  score_c[!is_ctrl, ] <- sweep(score[!is_ctrl, , drop = FALSE], 2, ctrl_median)

  raw_list[[cmp$comparison]] <- cbind(sample = ob$sample, mp_to_axis(score))
  centered_list[[cmp$comparison]] <- cbind(sample = ob$sample, mp_to_axis(score_c))
}
raw_tb <- do.call(rbind, raw_list)
centered_tb <- do.call(rbind, centered_list)
rownames(raw_tb) <- sub("^[^.]*\\.", "", rownames(raw_tb))        # drop the comparison prefix added by rbind
rownames(centered_tb) <- sub("^[^.]*\\.", "", rownames(centered_tb))

#---------------- 2. state assignment (centred scores) ----------------
score_mat <- as.matrix(centered_tb[, axes])
score_mat[is.na(score_mat)] <- -10                                  # axis without MP in this cell line
centered_tb$max_score <- apply(score_mat, 1, max)
unclassified <- apply(score_mat, 1, function(x) unclassify_identity(x, max = 0.2))
centered_tb$max_state <- axes[max.col(score_mat, ties.method = "first")]
centered_tb$is_Cycling <- centered_tb$max_state == "CC" & !unclassified
centered_tb$non_cycle_state <- noncycling_axes[max.col(score_mat[, noncycling_axes], ties.method = "first")]
centered_tb$state <- case_when(unclassified ~ "unclassify",
                               centered_tb$is_Cycling ~ centered_tb$non_cycle_state,
                               TRUE ~ centered_tb$max_state)

score_mat[score_mat == -10] <- 0
centered_tb[, axes] <- score_mat
invisible(capture.output(xy <- State_scatter(data.frame(score_mat), x1 = "MES", x2 = "AC", y1 = "NPC", y2 = "OPC")))   # State_scatter prints every row
centered_tb <- cbind(centered_tb, xy)
saveRDS(centered_tb, file = file.path(res_dir, "centered_score_table_with_state.rds"))

#---------------- 3. state composition (summary figure) ----------------
sample_order <- as.vector(rbind(comparison_table$control, comparison_table$treated))
state_summary <- data.frame(table(sample = centered_tb$sample, state = centered_tb$state))
state_summary <- state_summary %>%
  group_by(sample) %>%
  mutate(percent = Freq / sum(Freq) * 100) %>%
  ungroup()
state_summary$sample <- factor(state_summary$sample, levels = sample_order)
write.csv(state_summary, file.path(res_dir, "state_composition.csv"), row.names = FALSE)

pdf(file.path(res_dir, "state_composition_cell_proportion_pie.pdf"), width = 10, height = 15)
ggplot(state_summary, aes(x = "", y = Freq, fill = state)) +
  geom_col() +
  facet_wrap(~ sample, ncol = 2) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = malignant_state_color) +
  theme_bw() +
  geom_text(aes(label = ifelse(Freq > 0, paste0(round(percent, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 4, color = "white")
dev.off()

#---------------- 4. shift of the raw scores, treated vs control ----------------
raw_score <- raw_tb
raw_score[, axes][is.na(raw_score[, axes])] <- -10                  # axes without MP are constant and drop out below (diff = 0)
saveRDS(raw_score, file = file.path(res_dir, "raw_score_table.rds"))
raw_melt <- reshape2::melt(raw_score, id.vars = "sample")
colnames(raw_melt) <- c("sample", "Signature", "Score")

stats_all <- data.frame()
for (i in seq_len(nrow(comparison_table))) {
  ctrl <- comparison_table$control[i]
  trt <- comparison_table$treated[i]
  sub <- raw_melt[raw_melt$sample %in% c(ctrl, trt), ]
  sub$sample <- as.character(sub$sample)
  stats <- sub %>%
    group_by(Signature) %>%
    summarise(mean_ctrl = mean(Score[sample == ctrl], na.rm = TRUE),
              mean_treat = mean(Score[sample == trt], na.rm = TRUE),
              pvalue = suppressWarnings(wilcox.test(Score ~ sample)$p.value)) %>%
    mutate(FDR = p.adjust(pvalue, method = "BH"),
           sig_label = case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**", FDR < 0.05 ~ "*", TRUE ~ "ns"),
           condition = paste0(trt, "_vs_", ctrl))
  stats_all <- rbind(stats_all, stats)
}
stats_all$diff <- stats_all$mean_treat - stats_all$mean_ctrl
stats_all <- stats_all[stats_all$diff != 0, ]                       # drops the axes without MP
stats_all$logDIFF <- log2(abs(stats_all$diff)) * -sign(stats_all$diff)
write.csv(stats_all, file.path(res_dir, "raw_score_shift_stats.csv"), row.names = FALSE)

pdf(file.path(res_dir, "raw_score_shift_barplot.pdf"))
ggplot(stats_all[stats_all$Signature %in% c("MES", "OPC", "NPC"), ]) +
  geom_bar(aes(x = Signature, y = logDIFF, fill = Signature), stat = "identity") +
  facet_wrap(~ condition) +
  scale_fill_manual(values = malignant_state_color) +
  theme_bw() +
  theme(panel.grid = element_blank())
dev.off()

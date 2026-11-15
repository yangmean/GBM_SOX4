#######################################################################
# Patient scATAC-seq, step 7: TF (motif) ranking in each malignant state
#
# Input : patient_scatac_motif_activity_4state.rds  (from 06_chromvar_motif_deviation.R)
# Output: patient_scatac_tf_rank_4states.rds  (list per state: motif table with rank / anno = Top30 / Tail30 / NO)
#         Top70_TF_per_state_activity.csv
#         figures/scATAC_TF_rank_4states_separate{,_annotation}.pdf
#
# Packages: ggplot2, patchwork, dplyr
#######################################################################
library(ggplot2)
library(patchwork)
library(dplyr)
source("R_functions/sc_functions.R")   # theme_ym

#---------------- paths (edit) ----------------
motif_file <- "output/patient_scatac/patient_scatac_motif_activity_4state.rds"
out_dir <- "output/patient_scatac"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
n_label <- 30      # number of top / bottom motifs highlighted

motif_tab <- readRDS(motif_file)    # one row per motif x state; logFC = difference of mean chromVAR z-score (state vs other states)

#---------------- 1. rank of all motifs in each state (by logFC) ----------------
rank_list <- list(); p_plain <- list(); p_anno <- list()
for (g in unique(motif_tab$group)) {
  sub <- motif_tab[motif_tab$group == g, ]
  sub$rank <- rank(sub$logFC)
  sub$anno <- "NO"
  sub$anno[sub$rank > nrow(sub) - n_label] <- "Top30"
  sub$anno[sub$rank <= n_label] <- "Tail30"
  sub$anno <- factor(sub$anno, levels = c("Top30", "Tail30", "NO"))
  sub_anno <- sub[sub$anno != "NO", ]
  p <- ggplot() +
    geom_point(sub, mapping = aes(x = rank, y = logFC, color = anno), size = 2) +
    scale_color_manual(values = c("darkred", "darkblue", "grey")) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    labs(title = g) + theme_ym + theme(legend.position = "none")
  rank_list[[g]] <- sub
  p_plain[[g]] <- p
  p_anno[[g]] <- p + annotate(geom = "text", x = sub_anno$rank, y = sub_anno$logFC, label = sub_anno$gene, size = 1)
}
pdf(file.path(fig_dir, "scATAC_TF_rank_4states_separate.pdf"), width = 19, height = 5)
print(wrap_plots(p_plain, ncol = 4))
dev.off()
pdf(file.path(fig_dir, "scATAC_TF_rank_4states_separate_annotation.pdf"), width = 19, height = 5)
print(wrap_plots(p_anno, ncol = 4))
dev.off()
saveRDS(rank_list, file.path(out_dir, "patient_scatac_tf_rank_4states.rds"))

#---------------- 2. table: top 70 motifs per state ----------------
top70 <- motif_tab %>% group_by(group) %>% top_n(n = 70, logFC)
write.csv(top70, file.path(out_dir, "Top70_TF_per_state_activity.csv"), row.names = FALSE, quote = FALSE)

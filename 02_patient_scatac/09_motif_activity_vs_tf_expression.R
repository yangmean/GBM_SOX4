#######################################################################
# Patient scATAC-seq, step 9: TF motif activity (scATAC) vs TF expression (scRNA) in the malignant states
#
# Input : patient_scatac_malignant_chromvar.rds             (06_chromvar_motif_deviation.R)
#         scATAC_malignant_motif_activity_{4state,2state}.rds            (06_chromvar_motif_deviation.R)
#         patient_scrna_malignant_unclassified.rds                      (04_unclassified_state_annotation.R)
# Output: figures/scRNA_scATAC_comparing_{4,2}states_dotplot*.pdf        (motif logFC: RNA vs ATAC, by quadrant)
#         figures/motif_activity_expression_{4,2}_states{,_anno}.pdf     (rank of motif activity vs TF expression)
#         figures/motif_expression_rank_{4,2}_states{,_anno}.pdf         (TF expression rank)
#         Top70_TF_per_state_expression.csv
#
# 4 states = MES, AC, NPC, OPC; 2 states = AC_MES ("stem-like / MES-AC") vs NPC_OPC. "unclassify" cells are excluded everywhere.
# Packages: Seurat, ggplot2, patchwork, reshape2, presto
#######################################################################
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)
library(reshape2)
library(presto)
source("R_functions/sc_functions.R")                   # theme_ym
source("02_patient_scatac/motif_helper_functions.r")   # collapse_state4(), collapse_state2(), motif_gene_expression(), ...

#---------------- paths (edit) ----------------
chromvar_file <- "output/patient_scatac/patient_scatac_malignant_chromvar.rds"
motif_act_file <- c(`4` = "output/patient_scatac/patient_scatac_motif_activity_4state.rds",
                    `2` = "output/patient_scatac/patient_scatac_motif_activity_2state.rds")
patient_rna_malignant_file <- "output/patient_scrna/patient_scrna_malignant_unclassified.rds"
out_dir <- "output/patient_scatac"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
expr_cutoff <- 3          # TFs with average log-expression above this value are labelled in the rank plots

#---------------- 1. scRNA malignant cells with 4-state / 2-state labels ----------------
rna_malignant <- readRDS(patient_rna_malignant_file)
rna_malignant$state_4 <- collapse_state4(rna_malignant$state)
rna_malignant$state_2 <- collapse_state2(rna_malignant$state_4)
rna_malignant <- subset(rna_malignant, state_4 != "unclassify")
atac_malignant <- readRDS(chromvar_file)

#---------------- 2. logFC of TF expression (RNA) vs logFC of motif activity (ATAC) ----------------
# quadrants: label the TFs with low RNA / high ATAC, high RNA / high ATAC and high RNA / low ATAC
quadrants <- c("Low_RNA_High_ATAC", "High_RNA_High_ATAC", "High_RNA_Low_ATAC")
for (k in c("4", "2")) {
  atac_tab <- readRDS(motif_act_file[[k]])
  rna_fc <- wilcoxauc(rna_malignant, group_by = paste0("state_", k), assay = "data", seurat_assay = "RNA")
  rna_fc <- dcast(rna_fc, feature ~ group, value.var = "logFC")
  rownames(rna_fc) <- rna_fc$feature
  rna_fc$feature <- NULL
  motif_fc <- motif_gene_expression(unique(atac_tab$gene), rna_fc, fusion = TRUE)
  df <- combine_rna_atac_logfc(motif_fc, atac_tab)
  ncol_p <- as.integer(k); w <- c(`4` = 20, `2` = 10)[[k]]

  pdf(file.path(fig_dir, paste0("scRNA_scATAC_comparing_", k, "states_dotplot.pdf")), width = w * 0.75, height = 4)
  print(ggplot() + geom_point(df, mapping = aes(x = logFC_RNA, y = logFC_ATAC), size = 1, alpha = 0.6) +
    facet_wrap(~ group, nrow = 1, scales = "free") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") + geom_hline(yintercept = 0, linetype = "dashed", color = "gray") + theme_ym)
  dev.off()
  for (q in quadrants) {
    pdf(file.path(fig_dir, paste0("scRNA_scATAC_comparing_", k, "states_dotplot_", q, ".pdf")), width = w, height = 5)
    print(wrap_plots(plot_rna_vs_atac_logfc(df, annotate_class = q, label_size = if (k == "4" && q == "High_RNA_High_ATAC") 1 else 2), ncol = ncol_p))
    dev.off()
  }
}

#---------------- 3. rank of motif activity vs TF expression (average over cells) ----------------
# average chromVAR z-score per state, TF names
atac_malignant@active.ident <- factor(atac_malignant$ATAC_major_4_state)
act <- data.frame(AverageExpression(atac_malignant, slot = "data", assay = "chromvar")$chromvar, check.names = FALSE)
rownames(act) <- ConvertMotifID(atac_malignant, id = rownames(act))
# average log-normalised RNA expression per state
expr <- AverageExpression(rna_malignant, assays = "RNA", slot = "data", group.by = "state_4")$RNA
motif_expr <- motif_gene_expression(rownames(act), expr)            # motif x {AC, MES, NPC, OPC}

# 2-state versions: mean of the two states
merge2 <- function(m) data.frame(AC_MES = (m$AC + m$MES) / 2, NPC_OPC = (m$NPC + m$OPC) / 2, row.names = rownames(m))
sets <- list(
  `4` = list(act = act, expr = motif_expr, reverse = FALSE, ncol = 4, w = 18),
  `2` = list(act = merge2(act), expr = merge2(motif_expr), reverse = TRUE, ncol = 2, w = 9))
# NOTE: in the original, the 4-state plots use rank 1 = LOWEST activity, the 2-state plots 1 = HIGHEST activity (reverse = TRUE).
for (k in names(sets)) {
  s <- sets[[k]]
  act_rank <- activity_rank(s$act, reverse = s$reverse); act_rank$motif <- rownames(act_rank)
  act_rank_long <- melt(act_rank, id.vars = "motif", variable.name = "state", value.name = "motif_activity_rank")
  expr_long <- melt(data.frame(s$expr, motif = rownames(s$expr), check.names = FALSE), id.vars = "motif", variable.name = "state", value.name = "avg_RNA")
  d <- merge(expr_long, act_rank_long, by = c("motif", "state"), all.x = TRUE)
  d_anno <- d[d$avg_RNA > expr_cutoff, ]

  pdf(file.path(fig_dir, paste0("motif_activity_expression_", k, "_states.pdf")), width = s$w, height = 5)
  print(ggplot() + geom_point(d, mapping = aes(x = avg_RNA, y = motif_activity_rank), alpha = 0.7, color = "#4F4F4F") +
    facet_wrap(~ state, scales = "free_x", ncol = s$ncol) + theme_bw())
  dev.off()
  p_list <- list()
  for (st in unique(d$state)) {
    p_list[[st]] <- ggplot() +
      geom_point(d[d$state == st, ], mapping = aes(x = avg_RNA, y = motif_activity_rank), alpha = 0.7, color = "#4F4F4F") +
      geom_point(d_anno[d_anno$state == st, ], mapping = aes(x = avg_RNA, y = motif_activity_rank), color = "darkblue") +
      annotate(geom = "text", x = d_anno$avg_RNA[d_anno$state == st], y = d_anno$motif_activity_rank[d_anno$state == st],
               label = d_anno$motif[d_anno$state == st], size = 2) +
      labs(title = st) + theme_bw()
  }
  pdf(file.path(fig_dir, paste0("motif_activity_expression_", k, "_states_anno.pdf")), width = s$w + 2, height = 5)
  print(wrap_plots(p_list, ncol = s$ncol))
  dev.off()

  # TF expression rank only
  p_plain <- list(); p_lab <- list()
  for (st in colnames(s$expr)) {
    e <- data.frame(motif_RNA_expression = s$expr[, st], row.names = rownames(s$expr))
    e$rank <- nrow(e) + 1 - rank(e$motif_RNA_expression, ties.method = "first")
    e_anno <- e[!is.na(e$motif_RNA_expression) & e$motif_RNA_expression > expr_cutoff, ]
    p <- ggplot() + geom_point(e, mapping = aes(x = rank, y = motif_RNA_expression)) +
      geom_point(e_anno, mapping = aes(x = rank, y = motif_RNA_expression), size = 2, color = "darkblue") +
      labs(title = st) + theme_bw()
    p_plain[[st]] <- p
    p_lab[[st]] <- p + annotate(geom = "text", x = e_anno$rank + 1, y = e_anno$motif_RNA_expression, label = rownames(e_anno), color = "red", size = 2)
  }
  pdf(file.path(fig_dir, paste0("motif_expression_rank_", k, "_states.pdf")), width = s$w, height = 5)
  print(wrap_plots(p_plain, ncol = s$ncol))
  dev.off()
  pdf(file.path(fig_dir, paste0("motif_expression_rank_", k, "_states_anno.pdf")), width = s$w + 2, height = 5)
  print(wrap_plots(p_lab, ncol = s$ncol))
  dev.off()
}


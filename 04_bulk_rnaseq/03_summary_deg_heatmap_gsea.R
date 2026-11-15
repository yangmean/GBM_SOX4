#######################################################################
# Gliomasphere bulk RNA-seq summary across cell lines: DEG tables, volcano plots, common-gene heatmaps, GSEA
#
# Input : output/bulk_rnaseq/deseq2/*.rds      (from 02_deseq2_differential_expression.R)
#         reference/Signatures_GBM.rds         (GBM state signatures; AC, G1S, G2M, MES1, MES2, NPC1, NPC2, OPC, MHCI, ... )
#         Gene sets from msigdbr (Hallmark, GO BP/CC/MF = C5, curated C2 pathways), Homo sapiens
#         The Neftel GSEA gene-set table is rebuilt here from
#         Signatures_GBM.rds (term / gene for every signature; identical content)
# Output (output/bulk_rnaseq/summary/):
#         SOX4_<OE|KD>_up_regulated_merged_table.csv / _down_regulated_merged_table.csv   DEGs of all lines (log2FC and p cut-offs below)
#         volcano_SOX4_<OE|KD>.pdf                 volcano plots (labelled / unlabelled)
#         heatmap_*.pdf, common_changed_genes_*.csv   min-max scaled CPM heatmaps of the commonly changed genes
#         bulk_rnaseq_gsea.rds            GSEA objects, list(Neftel, HM, C5, C2) x cell line
#         GSEA_*_barplot.pdf / GSEA_*_dotplot*.pdf / GSEA_Hallmark_top5.csv / GSEA_Neftel_NES_heatmap.pdf
#
# Packages: ggplot2, ggrepel, patchwork, pheatmap, RColorBrewer, msigdbr, clusterProfiler, dplyr, tidyr
#######################################################################
library(ggplot2)
library(ggrepel)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(msigdbr)
library(clusterProfiler)
library(dplyr)
library(tidyr)

#---------------- paths (edit) ----------------
deseq_dir <- "output/bulk_rnaseq/deseq2"
out_dir   <- "output/bulk_rnaseq/summary"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

min_max_fun <- function(v) (v - min(v)) / (max(v) - min(v))

deseq_all <- readRDS(file.path(deseq_dir, "bulk_rnaseq_deseq2_results.rds"))
fc_all    <- readRDS(file.path(deseq_dir, "bulk_rnaseq_log2fc.rds"))
cpm_all   <- readRDS(file.path(deseq_dir, "bulk_rnaseq_cpm.rds"))
gbm_signatures   <- readRDS("reference/Signatures_GBM.rds")

#---------------- settings ----------------
# OE: MGG23, MGG72, MGG87, MGG123 (GS143 excluded: not significant);  KD: MGG75 (MGG123 KD is computed and plotted in the volcano
# only; it is excluded from the GSEA / heatmap summaries)
# note: the original comment says "remove MGG72 (too many DEGs)" but the code still keeps MGG72 in every OE plot -> kept here
OE_lines <- c("MGG23_OE", "MGG72_OE", "MGG87_OE", "MGG123_OE")
KD_lines <- c("MGG75_KD", "MGG123_KD")
KD_plot_lines <- "MGG75_KD"
# DEG cut-offs (unadjusted p-value, as in the original)
deg_cut <- list(OE = list(lfc = 1,   p = 0.05), KD = list(lfc = 0.5, p = 0.05))
# colours (RColorBrewer Paired)
paired <- brewer.pal(12, "Paired")
line_color <- c(MGG123_OE = paired[2], MGG23_OE = paired[4], MGG72_OE = paired[8], MGG87_OE = paired[10], MGG75_KD = paired[1])
heatmap_color <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)
NPC_like <- c("NPC1", "NPC2", "OPC")
MES_like <- c("MES1", "MES2", "AC")
set.seed(0)   # kmeans in pheatmap and GSEA permutations (the original runs were not seeded; see note in section 3)

#---------------- 2. DEG tables and volcano plots ----------------
# OE: up = NPC/OPC-like genes labelled (+SOX4), down = MES/AC-like labelled; KD: reversed
for (type in c("OE", "KD")) {
  lines   <- if (type == "OE") OE_lines else KD_lines
  cut     <- deg_cut[[type]]
  lab_up  <- if (type == "OE") NPC_like else MES_like
  lab_dn  <- if (type == "OE") MES_like else NPC_like
  up_tab <- data.frame(); down_tab <- data.frame()
  p_label <- list(); p_plain <- list()
  for (s in lines) {
    deseq <- as.data.frame(deseq_all[[s]])
    tf_up <- deseq[deseq$log2FoldChange > cut$lfc & deseq$pvalue < cut$p, ]
    tf_up$change <- "up";   tf_up$sample <- s;   tf_up$gene <- rownames(tf_up)
    tf_down <- deseq[deseq$log2FoldChange < -cut$lfc & deseq$pvalue < cut$p, ]
    tf_down$change <- "down"; tf_down$sample <- s; tf_down$gene <- rownames(tf_down)
    up_tab   <- rbind(up_tab, tf_up)
    down_tab <- rbind(down_tab, tf_down)

    label_up   <- intersect(rownames(tf_up),   unique(unlist(gbm_signatures[lab_up])))
    label_down <- intersect(rownames(tf_down), unique(unlist(gbm_signatures[lab_dn])))
    label_genes <- if (type == "OE") c("SOX4", label_up, label_down) else c(label_up, "SOX4", label_down)
    label_genes <- intersect(unique(label_genes), rownames(deseq))
    label_anno <- deseq[label_genes, ]
    label_anno$gene <- rownames(label_anno)
    tf_anno <- rbind(tf_up, tf_down)
    p <- ggplot() +
      geom_point(deseq, mapping = aes(x = log2FoldChange, y = -log10(pvalue)), color = "darkgray") +
      geom_point(tf_anno, mapping = aes(x = log2FoldChange, y = -log10(pvalue), color = change)) +
      scale_color_manual(values = c(down = "darkblue", up = "darkred")) +
      labs(title = paste0(s, ", up:", nrow(tf_up), ", down:", nrow(tf_down))) +
      theme_bw() + theme(panel.grid = element_blank())
    p_plain[[s]] <- p
    p_label[[s]] <- p + geom_text_repel(label_anno, mapping = aes(x = log2FoldChange, y = -log10(pvalue), label = gene),
                                        max.overlaps = 20, size = 3, box.padding = 0.5, segment.color = "grey50")
  }
  write.csv(up_tab,   file.path(out_dir, paste0("SOX4_", type, "_up_regulated_merged_table.csv")),   row.names = FALSE)
  write.csv(down_tab, file.path(out_dir, paste0("SOX4_", type, "_down_regulated_merged_table.csv")), row.names = FALSE)
  assign(paste0(type, "_up_tab"),   up_tab)
  assign(paste0(type, "_down_tab"), down_tab)
  h <- if (type == "OE") 13 else 6.5
  pdf(file.path(out_dir, paste0("volcano_SOX4_", type, ".pdf")), width = 15, height = h)
  print(wrap_plots(p_label, ncol = 2)); print(wrap_plots(p_plain, ncol = 2))     # page 1 labelled, page 2 unlabelled
  dev.off()
}

#---------------- 3. heatmaps of the commonly changed genes ----------------
# CPM of each line is min-max scaled per gene within the line (genes with zero CPM in the line removed),
# lines are merged on the shared genes; DEG genes (union over lines) are clustered by kmeans (pheatmap, kmeans_k) and the
# cluster of consistently changed genes is plotted. NOTE: the kmeans cluster id (cl_up / cl_down) was picked by eye in the original
# run (the kmeans were not seeded, except for OE-only down); check that the printed gene numbers match the expected ones
# (646 / 717 for OE only; 701 / 761 for OE + MGG75 KD) and change the cluster id if not.
norm_cpm <- function(line) {
  m <- cpm_all[[line]]
  m <- m[rowSums(m) > 0, ]
  m <- data.frame(t(apply(m, 1, min_max_fun)), check.names = FALSE)
  m$gene <- rownames(m)
  m
}
common_heatmap <- function(lines, up_genes, down_genes, k_up, cl_up, k_down, cl_down, gaps_col = NULL, tag, seed = 0) {
  merged <- Reduce(function(x, y) merge(x, y, by = "gene", all = FALSE), lapply(lines, norm_cpm))
  rownames(merged) <- merged$gene; merged$gene <- NULL
  res <- list()
  for (dir in c("up", "down")) {
    genes <- if (dir == "up") up_genes else down_genes
    k     <- if (dir == "up") k_up else k_down
    cl    <- if (dir == "up") cl_up else cl_down
    hl    <- if (dir == "up") unlist(gbm_signatures[NPC_like]) else unlist(gbm_signatures[MES_like])
    mat   <- merged[rownames(merged) %in% genes, ]
    set.seed(seed)
    p <- pheatmap(mat, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE, show_rownames = FALSE, silent = TRUE,
                  color = heatmap_color, clustering_method = "ward.D2", kmeans_k = k, gaps_col = gaps_col)
    common <- names(p$kmeans$cluster[p$kmeans$cluster %in% cl])
    mat_c  <- mat[rownames(mat) %in% common, ]
    message(tag, " ", dir, ": ", nrow(mat_c), " genes (kmeans cluster ", paste(cl, collapse = ","), " of k = ", k, ")")
    show   <- ifelse(rownames(mat_c) %in% intersect(rownames(mat_c), hl), rownames(mat_c), "")   # label NPC/OPC (up) or MES/AC (down) genes
    pdf(file.path(out_dir, sprintf("heatmap_%s_common_%s_%d_genes.pdf", tag, dir, nrow(mat_c))), width = 10, height = 10)
    pheatmap(mat_c, scale = "row", cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = TRUE,
             color = heatmap_color, labels_row = show, gaps_col = gaps_col)
    dev.off()
    write.csv(mat_c, file.path(out_dir, sprintf("common_changed_genes_%s_%s.csv", tag, dir)))
    res[[dir]] <- mat_c
  }
  invisible(res)
}
# 3a. SOX4-OE only (MGG23, MGG72, MGG87, MGG123): kmeans k = 6 (up, cluster 4) / k = 7 (down, cluster 2)
common_OE <- common_heatmap(OE_lines, unique(OE_up_tab$gene), unique(OE_down_tab$gene),
                            k_up = 6, cl_up = 4, k_down = 7, cl_down = 2, tag = "SOX4_OE")
saveRDS(common_OE, file.path(out_dir, "sox4_oe_common_changed_genes.rds"))
# 3b. SOX4-OE up / MGG75 SOX4-KD down (and vice versa): 20 OE samples | MGG75 KD samples, kmeans k = 6 (up, cluster 3; down, cluster 6)
KD75_up   <- KD_up_tab[KD_up_tab$sample == "MGG75_KD", ]
KD75_down <- KD_down_tab[KD_down_tab$sample == "MGG75_KD", ]
up_in_OE_down_in_KD <- unique(c(OE_up_tab$gene,   KD75_down$gene))
down_in_OE_up_in_KD <- unique(c(OE_down_tab$gene, KD75_up$gene))
common_OE_KD <- common_heatmap(c(OE_lines, "MGG75_KD"), up_in_OE_down_in_KD, down_in_OE_up_in_KD,
                               k_up = 6, cl_up = 3, k_down = 6, cl_down = 6, gaps_col = 20, tag = "SOX4_OE_MGG75KD")

#---------------- 4. GSEA on the SOX4/CTRL log2FC ranking (all genes) ----------------
# gene-set tables
gbm_gmt <- do.call(rbind, lapply(names(gbm_signatures), function(n) data.frame(term = n, gene = gbm_signatures[[n]])))
sel <- function(x) data.frame(x %>% dplyr::select(gs_name, gene_symbol))
# (msigdbr < 10 argument names; for newer versions use collection = "C5", subcollection = "GO:BP" etc.)
h_df  <- sel(msigdbr(species = "Homo sapiens", category = "H"))
C5_df <- rbind(sel(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")),
               sel(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "CC")),
               sel(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "MF")))
C2_df <- sel(msigdbr(species = "Homo sapiens", category = "C2"))
gsea_lines <- c(OE_lines, KD_lines)
run_gsea <- function(t2g, ...) lapply(fc_all[gsea_lines], function(x) GSEA(geneList = x, TERM2GENE = t2g, pvalueCutoff = 1, ...))
merge_gsea <- list(Neftel = run_gsea(gbm_gmt), HM = run_gsea(h_df), C5 = run_gsea(C5_df), C2 = run_gsea(C2_df))
saveRDS(merge_gsea, file.path(out_dir, "bulk_rnaseq_gsea.rds"))

# collapsed signatures: NPC1/NPC2/OPC -> NPC_OPC and MES1/MES2/AC -> MES_AC
gbm_gmt_reordered <- gbm_gmt
gbm_gmt_reordered$term[gbm_gmt_reordered$term %in% NPC_like] <- "NPC_OPC"
gbm_gmt_reordered$term[gbm_gmt_reordered$term %in% MES_like] <- "MES_AC"
gbm_gmt_reordered <- gbm_gmt_reordered[!duplicated(gbm_gmt_reordered), ]
neftel_collapsed <- run_gsea(gbm_gmt_reordered, minGSSize = 1, maxGSSize = 5000)

#---------------- 5. GSEA summary plots ----------------
collect_gsea <- function(gsea_list, lines) {
  do.call(rbind, lapply(lines, function(s) {
    r <- gsea_list[[s]]@result
    if (nrow(r) > 0) r$sample <- s
    r
  }))
}
# plot sets: OE lines / MGG75 KD / OE + MGG75 KD
sets <- list(OE = OE_lines, KD = KD_plot_lines, OE_KD = c("MGG123_OE", "MGG23_OE", "MGG72_OE", "MGG87_OE", "MGG75_KD"))

# 5a. Neftel signature NES barplots (6 state signatures, and the collapsed NPC_OPC / MES_AC)
bar_nes <- function(df, ids, lines, file) {
  df <- df[df$ID %in% ids, ]
  df$sample <- factor(df$sample, levels = lines)
  pdf(file, width = 10, height = 10)
  print(ggplot(df) + geom_bar(aes(x = NES, y = ID, fill = sample), stat = "identity", position = "dodge", width = 0.8) +
          scale_fill_manual(values = line_color[lines]) + theme_bw() + theme(panel.grid = element_blank()))
  dev.off()
}
states <- c("NPC1", "NPC2", "AC", "MES1", "MES2", "OPC")
for (nm in names(sets)) {
  bar_nes(collect_gsea(merge_gsea$Neftel, sets[[nm]]), states, sets[[nm]], file.path(out_dir, paste0("GSEA_Neftel_barplot_", nm, ".pdf")))
  if (nm != "OE_KD")
    bar_nes(collect_gsea(neftel_collapsed, sets[[nm]]), c("NPC_OPC", "MES_AC"), sets[[nm]],
            file.path(out_dir, paste0("GSEA_Neftel_collapsed_barplot_", nm, ".pdf")))
}

# 5b. Neftel NES heatmap of the OE lines
nes_wide <- collect_gsea(merge_gsea$Neftel, OE_lines) %>% filter(ID %in% states) %>% dplyr::select(ID, sample, NES) %>%
  pivot_wider(names_from = sample, values_from = NES) %>% data.frame(check.names = FALSE)
rownames(nes_wide) <- nes_wide$ID; nes_wide$ID <- NULL
pdf(file.path(out_dir, "GSEA_Neftel_NES_heatmap.pdf"), width = 5, height = 4)
pheatmap(nes_wide, scale = "none", cluster_rows = TRUE, cluster_cols = TRUE, color = colorRampPalette(c("blue", "white", "red"))(100))
dev.off()

# 5c. Hallmark: significant sets (p < 0.05), top 5 NES per line
hm_top5 <- collect_gsea(merge_gsea$HM, gsea_lines) %>% filter(pvalue < 0.05) %>% group_by(sample) %>% top_n(n = 5, NES)
write.csv(hm_top5, file.path(out_dir, "GSEA_Hallmark_top5.csv"), row.names = FALSE)

# 5d. C5 (GO) and C2 (curated) dot plots, NES vs -log10(p); non-significant sets (p >= 0.05) in grey; hand-picked sets labelled
anno_C5_OE <- c("GOBP_RIBOSOME_BIOGENESIS", "GOCC_REPLICATION_FORK", "GOCC_RIBOSOME", "GOBP_DNA_REPLICATION_INITIATION",
                "GOBP_NEUROTRANSMITTER_RECEPTOR_TRANSPORT", "GOBP_CELL_CELL_ADHESION_MEDIATED_BY_CADHERIN", "GOCC_NEURON_PROJECTION_MEMBRANE",
                "GOBP_INTERLEUKIN_4_PRODUCTION", "GOCC_EXTERNAL_SIDE_OF_PLASMA_MEMBRANE",
                "GOMF_OXIDOREDUCTION_DRIVEN_ACTIVE_TRANSMEMBRANE_TRANSPORTER_ACTIVITY", "GOBP_REGULATION_OF_VASCULAR_PERMEABILITY",
                "GOCC_CELL_SURFACE", "GOBP_CIRCULATORY_SYSTEM_PROCESS")
anno_C5_KD <- c("GOBP_OXIDATIVE_PHOSPHORYLATION", "GOMF_OXIDOREDUCTION_DRIVEN_ACTIVE_TRANSMEMBRANE_TRANSPORTER_ACTIVITY",
                "GOCC_MITOCHONDRIAL_PROTEIN_CONTAINING_COMPLEX", "GOBP_ATP_SYNTHESIS_COUPLED_ELECTRON_TRANSPORT",
                "GOBP_HOMOPHILIC_CELL_ADHESION_VIA_PLASMA_MEMBRANE_ADHESION_MOLECULES", "GOBP_RESPONSE_TO_FIBROBLAST_GROWTH_FACTOR",
                "GOBP_NEUROMUSCULAR_JUNCTION_DEVELOPMENT", "GOBP_EMBRYONIC_PATTERN_SPECIFICATION")
anno_C2_OE <- c("VERHAAK_GLIOBLASTOMA_PRONEURAL", "REACTOME_SYNTHESIS_OF_DNA", "ZHOU_CELL_CYCLE_GENES_IN_IR_RESPONSE_6HR", "KONG_E2F3_TARGETS",
                "ISHIDA_E2F_TARGETS", "REACTOME_THE_ROLE_OF_GTSE1_IN_G2_M_PROGRESSION_AFTER_G2_CHECKPOINT", "ELVIDGE_HYPOXIA_UP",
                "MENSE_HYPOXIA_UP", "FARDIN_HYPOXIA_11", "VERHAAK_GLIOBLASTOMA_MESENCHYMAL", "SANA_TNF_SIGNALING_UP",
                "WP_DIFFERENTIATION_OF_WHITE_AND_BROWN_ADIPOCYTE")
anno_C2_KD <- c("KEGG_OXIDATIVE_PHOSPHORYLATION", "WP_ELECTRON_TRANSPORT_CHAIN_OXPHOS_SYSTEM_IN_MITOCHONDRIA", "MOOTHA_GLUCONEOGENESIS",
                "KIM_MYC_AMPLIFICATION_TARGETS_DN", "REACTOME_SIGNALING_BY_BMP")
anno_list <- list(C5 = list(OE = anno_C5_OE, KD = anno_C5_KD, OE_KD = c(anno_C5_OE, anno_C5_KD)),
                  C2 = list(OE = anno_C2_OE, KD = anno_C2_KD, OE_KD = c(anno_C2_OE, anno_C2_KD)))
for (db in c("C5", "C2")) {
  for (nm in names(sets)) {
    lines <- sets[[nm]]
    df <- collect_gsea(merge_gsea[[db]], lines)
    df$sample[df$pvalue >= 0.05] <- "Not Significant"
    df$sample <- factor(df$sample, levels = c(lines, "Not Significant"))
    lab <- filter(df, pvalue < 0.05 & ID %in% anno_list[[db]][[nm]])
    p <- ggplot() + geom_point(df, mapping = aes(x = NES, y = -log10(pvalue), color = sample)) +
      scale_color_manual(values = c(line_color[lines], "Not Significant" = "lightgray")) +
      theme_bw() + theme(panel.grid = element_blank())
    p_lab <- p + geom_text_repel(lab, mapping = aes(x = NES, y = -log10(pvalue), label = ID), max.overlaps = 50,
                                 min.segment.length = 0, segment.color = "gray30")
    pdf(file.path(out_dir, sprintf("GSEA_%s_dotplot_label_%s.pdf", db, nm)),   width = 25,   height = 20); print(p_lab); dev.off()
    pdf(file.path(out_dir, sprintf("GSEA_%s_dotplot_unlabel_%s.pdf", db, nm)), width = 11.5, height = 10); print(p);     dev.off()
  }
}

#######################################################################
# Helper functions shared by 06-10 (motif analysis of the patient scATAC-seq malignant cells)
#######################################################################

# 6 malignant states -> 4 states (MES1/MES2 -> MES, NPC1/NPC2 -> NPC); other labels (e.g. "unclassify") unchanged
collapse_state4 <- function(x) {
  x <- gsub("^NPC[12]$", "NPC", x)
  gsub("^MES[12]$", "MES", x)
}

# 4 states -> 2 states (AC/MES = "AC_MES", NPC/OPC = "NPC_OPC")
collapse_state2 <- function(x) {
  x <- as.character(x)
  x[x %in% c("AC", "MES")] <- "AC_MES"
  x[x %in% c("NPC", "OPC")] <- "NPC_OPC"
  x
}

# Gene expression (rows = genes, columns = groups) of every motif / TF.
# JASPAR names such as "FOS::JUN(var.2)" or "Sox10" are converted to upper-case gene symbols; for heterodimer motifs the
# values of the partners are averaged. Motifs without any matching gene are dropped. `fusion = TRUE` adds the EWSR1-FLI1
# motif as the mean of EWSR1 and FLI1.
motif_gene_expression <- function(motif_features, expr_mat, fusion = FALSE) {
  expr_mat <- as.data.frame(expr_mat)
  res <- list()
  for (feature in unique(as.character(motif_features))) {
    genes <- toupper(unlist(strsplit(gsub("\\(.*\\)", "", feature), "::")))
    if (any(genes %in% rownames(expr_mat))) {
      res[[feature]] <- colMeans(expr_mat[genes, , drop = FALSE])    # NA if only one heterodimer partner is expressed/annotated
    } else {
      message("no expression data for motif: ", feature)
    }
  }
  res <- as.data.frame(do.call(rbind, res), check.names = FALSE)
  if (fusion) res["EWSR1-FLI1", ] <- colMeans(expr_mat[c("EWSR1", "FLI1"), , drop = FALSE])
  res
}

# Rank of motif activity (rows = motifs, columns = groups). reverse = FALSE: highest activity = largest rank;
# reverse = TRUE: highest activity = rank 1.
activity_rank <- function(act_mat, reverse = FALSE) {
  r <- apply(act_mat, 2, rank)
  if (reverse) r <- nrow(act_mat) + 1 - r
  data.frame(r, check.names = FALSE)
}

# Scatter of the motif logFC (RNA vs ATAC), one panel per group. `annotate_class` labels the points of one quadrant.
plot_rna_vs_atac_logfc <- function(df, annotate_class = NULL, label_size = 2) {
  plots <- list()
  for (g in unique(df$group)) {
    sub <- df[df$group == g, ]
    p <- ggplot() +
      geom_point(sub, mapping = aes(x = logFC_RNA, y = logFC_ATAC), size = 1, alpha = 0.6) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
      geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
      labs(title = g) + theme_ym
    if (!is.null(annotate_class)) {
      anno <- sub[sub$quadrant == annotate_class, ]
      p <- p + annotate(geom = "text", x = anno$logFC_RNA, y = anno$logFC_ATAC, color = "darkred", label = anno$gene, size = label_size)
    }
    plots[[g]] <- p
  }
  plots
}

# Combine the per-state RNA logFC (matrix: motif x group) with the ATAC motif-activity logFC (presto table with `group`,
# `logFC`, `gene`) and classify each motif/state into quadrants.
combine_rna_atac_logfc <- function(rna_fc, atac_tab) {
  rna_fc$gene <- rownames(rna_fc)
  rna_long <- reshape2::melt(rna_fc, id.vars = "gene")
  colnames(rna_long) <- c("gene", "group", "logFC_RNA")
  atac <- atac_tab[, c("group", "logFC", "gene")]
  colnames(atac)[2] <- "logFC_ATAC"
  df <- merge(rna_long, atac, by = c("group", "gene"), all.x = TRUE)
  df$quadrant <- "No"
  df$quadrant[df$logFC_RNA < 0 & df$logFC_ATAC > 0] <- "Low_RNA_High_ATAC"
  df$quadrant[df$logFC_RNA > 0 & df$logFC_ATAC < 0] <- "High_RNA_Low_ATAC"
  df$quadrant[df$logFC_RNA > 0 & df$logFC_ATAC > 0] <- "High_RNA_High_ATAC"
  df
}

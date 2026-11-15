#######################################################################
# Gliomasphere scRNA-seq SOX4 OE / KD, step 7: cell-state meta-programmes (MPs) from the NMF of the control samples
#
# Input : output/gliomasphere_scrna/gliomasphere_scrna_all_samples.rds        (02_merge_all_samples.R)
#         output/gliomasphere_scrna/NMF/NMF_out/<name>.NMF_rank.rds            (04_nmf_run.R)
#         reference/Signatures_GBM.rds
# Output: output/gliomasphere_scrna/meta_programmes/
#           refined_MP_signatures.rds / .csv   (25 genes per MP; list of lists: [[mp_source]][[MP]])
#           comparison_table.csv               (control / treated sample and MP set used for every SOX4 OE / KD comparison)
#           <mp_source>_NMF_vs_GBM_signature_correlation.pdf   (basis for the manual programme -> state assignment)
#
# Method (fixed k, control samples only):
#   1. NMF programmes at rank k = 6 of the control sample; programme = top 50 genes of a basis column.
#   2. Programmes were assigned by hand to a state-like MP from their correlation (module score across control cells)
#      with the GBM state signatures (AC, MES1, MES2, NPC1, NPC2, OPC, cell cycle = max(G1S, G2M)); programmes that
#      represent the same state are merged (union of genes).  The assignment is the `programs` list below.
#   3. MP refinement: for every MP, the 25 genes (out of the merged programme genes) with the highest Pearson correlation
#      (log-normalised expression, control cells) with the module score of the matching GBM signature (CC_like <-> CC, ...).
#   MP sets: MGG75_KD (control of the MGG75 SOX4-KD experiment; also used for the MGG75 SOX4-OE experiment), GS143_OE,
#   MGG23_KD, MGG87_KD.  Scoring of the OE / KD cells is in 06_state_scoring_and_composition.R.
#
# Packages: Seurat (v4), NMF, pheatmap
#######################################################################
library(Seurat)
library(NMF)          # basis() used by get_prog_list()
library(pheatmap)
source("R_functions/sc_functions.R")   # get_prog_list()

#---------------- paths (edit) ----------------
out_dir <- "output/gliomasphere_scrna"
nmf_out_dir <- file.path(out_dir, "NMF/NMF_out")
mp_dir <- file.path(out_dir, "meta_programmes")
dir.create(mp_dir, recursive = TRUE, showWarnings = FALSE)

gbm_signatures <- readRDS("reference/Signatures_GBM.rds")
gbm_signatures_sub <- gbm_signatures[1:8]            # AC, G1S, G2M, MES1, MES2, NPC1, NPC2, OPC

k <- 6            # NMF rank used
n_prog_gene <- 50 # genes per NMF programme
n_refine <- 25    # genes per refined MP

#---------------- MP sets: control sample, NMF name and manual programme -> state-like MP assignment ----------------
# programs: MP name = index(es) of the rank-6 NMF programmes (<nmf>.k6.<index>) that were merged
mp_defs <- list(
  MGG75_KD = list(control = "MGG75_SOX4kd_CTRL", nmf = "MGG75_SOX4kd_CTRL",
                  programs = list(CC_like = c(4, 6), MES1_like = 3, AC_like = 5, OPC_like = 1, NPC1_like = 2)),
  GS143_OE = list(control = "GS143_SOX4oe_CTRL", nmf = "GS143_SOX4oe_CTRL",
                  programs = list(CC_like = 4, AC_like = 6, OPC_like = c(1, 5), MES2_like = c(2, 3))),
  MGG23_KD = list(control = "MGG23_SOX4kd_control", nmf = "MGG23_SOX4kd_CTRL",
                  programs = list(CC_like = 1, AC_like = 4, OPC_like = c(2, 5), MES2_like = c(3, 6))),
  MGG87_KD = list(control = "MGG87_SOX4kd_CTRL", nmf = "MGG87_SOX4kd_CTRL",
                  programs = list(CC_like = c(2, 3), MES1_like = 6, OPC_like = c(1, 5)))
)

# SOX4 OE / KD comparisons (control vs treated sample)
comparison_table <- data.frame(
  comparison = c("MGG75_OE", "MGG75_KD", "GS143_OE", "MGG23_KD", "MGG87_KD"),
  control    = c("MGG75_SOX4oe_CTRL", "MGG75_SOX4kd_CTRL", "GS143_SOX4oe_CTRL", "MGG23_SOX4kd_control", "MGG87_SOX4kd_CTRL"),
  treated    = c("MGG75_SOX4oe_OE", "MGG75_SOX4kd_KD", "GS143_SOX4oe_OE", "MGG23_SOX4kd_sg2", "MGG87_SOX4kd_KD"),
  mp_source  = c("MGG75_KD", "MGG75_KD", "GS143_OE", "MGG23_KD", "MGG87_KD"))
write.csv(comparison_table, file.path(mp_dir, "comparison_table.csv"), row.names = FALSE)

#---------------- 1. refine MPs: top-correlated genes with the matching GBM signature ----------------
refine_mp <- function(mp_genes, expr, gbm_score, n = 25) {
  sapply(names(mp_genes), function(g) {
    genes <- intersect(unique(mp_genes[[g]]), rownames(expr))
    state <- sub("_like$", "", g)                                            # CC_like -> CC, MES1_like -> MES1, ...
    r <- cor(gbm_score[, state], t(as.matrix(expr[genes, , drop = FALSE])))[1, ]
    names(sort(r, decreasing = TRUE))[seq_len(n)]
  }, simplify = FALSE)
}

patient_rna <- readRDS(file.path(out_dir, "gliomasphere_scrna_all_samples.rds"))
MP_refine_all <- list()
for (src in names(mp_defs)) {
  d <- mp_defs[[src]]

  # NMF programmes (rank k): top genes of every basis column
  nmf_res <- readRDS(file.path(nmf_out_dir, paste0(d$nmf, ".NMF_rank.rds")))
  prog <- get_prog_list(setNames(list(nmf_res), d$nmf))[[d$nmf]]
  prog <- prog[, paste0(d$nmf, ".k", k, ".", seq_len(k))]
  prog_gene <- apply(prog, 2, function(y) names(sort(y, decreasing = TRUE)[seq_len(n_prog_gene)]))
  prog_gene_list <- setNames(lapply(seq_len(k), function(i) prog_gene[, i]), colnames(prog_gene))

  # module scores of the NMF programmes and the GBM signatures in the control cells
  ob <- subset(patient_rna, sample == d$control)
  ob <- NormalizeData(ob)
  expr <- GetAssayData(ob, assay = "RNA", slot = "data")
  ob <- AddModuleScore(ob, features = prog_gene_list, name = "prog")
  ob <- AddModuleScore(ob, features = gbm_signatures_sub, name = "sig")
  prog_score <- ob@meta.data[, paste0("prog", seq_len(k))]
  colnames(prog_score) <- names(prog_gene_list)
  gbm_score <- ob@meta.data[, paste0("sig", seq_along(gbm_signatures_sub))]
  colnames(gbm_score) <- names(gbm_signatures_sub)
  gbm_score$CC <- pmax(gbm_score$G1S, gbm_score$G2M)

  # programme vs GBM signature correlation (guide for the manual assignment in mp_defs)
  prog_cor <- cor(prog_score, gbm_score[, c("MES1", "MES2", "AC", "NPC1", "NPC2", "OPC", "G1S", "G2M")])
  pdf(file.path(mp_dir, paste0(src, "_NMF_vs_GBM_signature_correlation.pdf")), width = 10, height = 10)
  pheatmap(prog_cor, scale = "none", cluster_rows = FALSE, cluster_cols = FALSE,
           color = colorRampPalette(c("blue", "white", "red"))(100))
  dev.off()

  # merge programmes into MPs and refine
  mp_genes <- lapply(d$programs, function(idx) unique(as.vector(prog_gene[, paste0(d$nmf, ".k", k, ".", idx)])))
  MP_refine_all[[src]] <- refine_mp(mp_genes, expr, gbm_score, n = n_refine)
}

#---------------- 2. save ----------------
saveRDS(MP_refine_all, file = file.path(mp_dir, "refined_MP_signatures.rds"))
MP_long <- do.call(rbind, lapply(names(MP_refine_all), function(src) {
  do.call(rbind, lapply(names(MP_refine_all[[src]]), function(mp) {
    data.frame(mp_source = src, MP = mp, gene = MP_refine_all[[src]][[mp]])
  }))
}))
write.csv(MP_long, file.path(mp_dir, "refined_MP_signatures.csv"), row.names = FALSE)

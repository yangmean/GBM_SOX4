#######################################################################
# Patient scATAC-seq, step 5: differential peaks (major cell types; malignant states), genomic annotation, SOX4 / SOX11 loci
#
# Input : patient_scatac_signac_unclassified.rds  (from 04_unclassified_state_annotation.R)
# Output: patient_scatac_major_celltype_diff_peaks.rds, patient_scatac_malignant_state_diff_peaks.rds   (GRanges lists)
#         figures/*_Differential_Peaks_Genomic_anno_barplot.pdf, *_TSS_binding_site_distribution.pdf, *_pathway_enrichment_dotplot.pdf,
#         figures/{SOX4,SOX11}_peak_4_major_states.pdf
#
# Packages: Signac, Seurat, ChIPseeker, TxDb.Hsapiens.UCSC.hg38.knownGene, org.Hs.eg.db, ReactomePA, clusterProfiler, RColorBrewer
#######################################################################
library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(RColorBrewer)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(ReactomePA)
library(clusterProfiler)
source("R_functions/sc_functions.R")   # malignant_state_color

#---------------- paths (edit) ----------------
patient_atac_file <- "output/patient_scatac/patient_scatac_signac_unclassified.rds"
out_dir <- "output/patient_scatac"
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

#---------------- 1. object ----------------
patient_atac <- readRDS(patient_atac_file)
DefaultAssay(patient_atac) <- "ATAC"
states6 <- c("MES1", "MES2", "AC", "NPC1", "NPC2", "OPC")

# the two comparisons: cells to keep, grouping column, order of the groups, output name
comparisons <- list(
  major_cell_types = list(cells = colnames(patient_atac)[patient_atac$major_final != "Others"], group = "major_final",
                          levels = c("Malignant_cell", "Oligodendrocyte", "Macrophage", "T_cell"), title = "Major types"),
  malignant_state = list(cells = colnames(patient_atac)[patient_atac$ATAC_major_state %in% states6], group = "ATAC_major_state",
                         levels = states6, title = "malignant states"))
file_prefix <- c(major_cell_types = "scATAC_major_types", malignant_state = "scATAC_malignant_state")
rds_name <- c(major_cell_types = "patient_scatac_major_celltype_diff_peaks.rds",
              malignant_state = "patient_scatac_malignant_state_diff_peaks.rds")

set.seed(1)
feature_color <- sample(c(brewer.pal(8, "Set2"), brewer.pal(8, "Dark2")), 11)    # genomic feature colours (shared by both plots)

#---------------- 2. differential peaks (Wilcoxon, positive markers) + ChIPseeker annotation ----------------
for (cmp in names(comparisons)) {
  cfg <- comparisons[[cmp]]
  ob <- subset(patient_atac, cells = cfg$cells)
  ob@active.ident <- factor(ob@meta.data[[cfg$group]])
  DA <- FindAllMarkers(ob, test.use = "wilcox", min.pct = 0.25, assay = "ATAC", only.pos = TRUE, logfc.threshold = 0.25)
  da_list <- lapply(split(DA$gene, DA$cluster), function(peaks) StringToGRanges(peaks, sep = c("-", "-")))    # peak names "chr-start-end"
  saveRDS(da_list, file.path(out_dir, rds_name[[cmp]]))

  da_anno <- lapply(da_list, function(x) annotatePeak(x, tssRegion = c(-3000, 3000), TxDb = txdb, annoDb = "org.Hs.eg.db"))
  anno_df <- do.call(rbind, lapply(names(da_anno), function(cl) transform(da_anno[[cl]]@annoStat, cluster = cl)))
  anno_df$cluster <- factor(anno_df$cluster, levels = cfg$levels)

  pdf(file.path(fig_dir, paste0(file_prefix[[cmp]], "_Differential_Peaks_Genomic_anno_barplot.pdf")), width = 10, height = 10)
  print(ggplot() +
    geom_bar(anno_df, mapping = aes(x = cluster, y = Frequency, fill = Feature), stat = "identity", position = "fill") +
    scale_fill_manual(values = feature_color) +
    labs(title = paste("Differential Peak genome annotation -", cfg$title)) + theme_bw())
  dev.off()
  pdf(file.path(fig_dir, paste0(file_prefix[[cmp]], "_TSS_binding_site_distribution.pdf")), width = 10, height = 10)
  print(plotDistToTSS(da_anno))
  dev.off()

  # Reactome pathway enrichment of the genes annotated to the differential peaks
  genes <- lapply(da_anno, function(i) as.data.frame(i)$geneId)
  names(genes) <- sub("_", "\n", names(genes))
  compRA <- compareCluster(geneCluster = genes, fun = "enrichPathway", pvalueCutoff = 0.05, pAdjustMethod = "BH")
  pdf(file.path(fig_dir, paste0(file_prefix[[cmp]], "_pathway_enrichment_dotplot.pdf")), width = 12, height = 10)
  print(dotplot(compRA, showCategory = 10, title = "RA Pathway Enrichment Analysis", label_format = 50))
  dev.off()
}

#---------------- 3. SOX4 / SOX11 accessibility in the 4 malignant states ----------------
atac_malignant <- subset(patient_atac, cells = comparisons$malignant_state$cells)
for (g in c("SOX4", "SOX11")) {
  pdf(file.path(fig_dir, paste0(g, "_peak_4_major_states.pdf")), width = 10, height = 10)
  print(CoveragePlot(object = atac_malignant, region = g, extend.upstream = 1000, extend.downstream = 1000,
                     group.by = "ATAC_major_4_state") & scale_fill_manual(values = malignant_state_color))
  dev.off()
}

#######################################################################
# Patient scATAC-seq, step 2: copy-number inference from scATAC fragments -> malignant call (cna_pass / malignant)
#
# Input : ArchR project from 01_archr_qc_cluster_major.R  (`major` = Macrophage / T_cell / Oligodendrocyte / Malignant_cell)
#         10x multiome ATAC ArchR project with annotated normal cells (`multiome_archr_proj`; used ONLY to enlarge the normal reference,
#         e.g. endothelial cells, see "Dependency" below)
# Output: patient_scatac_cell_metadata.rds  (cellColData of the merged ArchR project; columns used later:
#         Sample, QC metrics, scATAC_major, cna_pass, infercna_pass, malignant)
#
# Dependency (NOT yet included in this repository): the 10x multiome ATAC ArchR object (`multiome_proj`, path block below).
#   Its normal cells (Macrophage, Oligodendrocyte, EC, Astrocyte, neurons, OPC, Pericyte, T cell) are added to the scATAC normal
#   cells as the CNV reference.
#######################################################################
library(ArchR)
library(BSgenome.Hsapiens.UCSC.hg38)
addArchRThreads(threads = 40)
addArchRGenome("hg38")
source("R_functions/scATAC_CNV_functions.R")   # clip(), makeWindows(), scCNA(), cna_cor_fun(), cna_hclust_fun(), %ni%

#---------------- paths (edit) ----------------
scATAC_proj_dir  <- "output/patient_scatac/01.save_scATAC_proj"
multiome_proj    <- "/path/to/multiome_atac_archr_project.rds"
merged_arrow_dir <- "output/patient_scatac/merged_arrows"     # arrow files of the 10 scATAC samples + multiome samples
blacklist_bed    <- "/path/to/hg38-blacklist.v2.bed"
out_dir          <- "output/patient_scatac"

archr_proj    <- loadArchRProject(scATAC_proj_dir)
multiome_archr_proj <- readRDS(multiome_proj)
archr_proj$scATAC_major <- archr_proj$major

#---------------- 1. merged project, normal reference cells ----------------
arrow_files <- list.files(merged_arrow_dir, pattern = "\\.arrow$", full.names = TRUE)
archr_merged_proj <- ArchRProject(ArrowFiles = arrow_files, outputDirectory = file.path(out_dir, "01.atac_merge"), copyArrows = FALSE)
archr_merged_proj <- archr_merged_proj[archr_merged_proj$cellNames %in% c(archr_proj$cellNames, multiome_archr_proj$cellNames), ]
atac_major_df <- data.frame(cellname   = c(archr_proj$cellNames, multiome_archr_proj$cellNames),
                         atac_major = c(archr_proj$scATAC_major, multiome_archr_proj$scATAC_major))
archr_merged_proj <- addCellColData(archr_merged_proj, data = atac_major_df$atac_major, cells = atac_major_df$cellname, name = "scATAC_major")

blacklist <- rtracklayer::import.bed(blacklist_bed)
windows <- makeWindows(genome = BSgenome.Hsapiens.UCSC.hg38, blacklist = blacklist)   # 10 Mb windows, 2 Mb sliding

normal <- archr_merged_proj[archr_merged_proj$scATAC_major != "Malignant_cell", ]
malignant <- archr_merged_proj[archr_merged_proj$scATAC_major == "Malignant_cell", ]
# up to 500 cells per normal cell type (EC and Pericyte: all cells)
normal_cells <- unlist(lapply(c("EC", "Macrophage", "Oligodendrocyte", "Astrocyte", "Exc_neuron", "Inh_neuron", "OPC", "Pericyte", "T_cell"), function(ct) {
  cells <- normal$cellNames[normal$scATAC_major == ct]
  if (ct %in% c("EC", "Pericyte")) cells else sample(cells, min(500, length(cells)))
}))
# reference cells for CNV normalisation: 200 each of Macrophage, EC, Oligodendrocyte (sampled from the cells above)
refcells <- lapply(c(Macrophage = "Macrophage", EC = "EC", Oligodendrocyte = "Oligodendrocyte"), function(ct) {
  cells <- intersect(normal_cells, normal$cellNames[normal$scATAC_major == ct])
  sample(cells, min(200, length(cells)))
})
normal_downsample <- normal[normal$cellNames %in% normal_cells, ]

#---------------- 2. scATAC CNV per sample ----------------
# only samples with > 100 malignant cells: BWH2, BWH4, BWH8, BWH9, MGH235, MGH237, MGH244
cna_samples <- c("BWH2", "BWH4", "BWH8", "BWH9", "MGH235", "MGH237", "MGH244")
cnv_object_list <- list()
for (s in cna_samples) {
  mal_s <- malignant[malignant$Sample == s, ]
  normal_s <- if (length(mal_s$cellNames) < length(normal_downsample$cellNames)) {
    normal_downsample[sample(normal_downsample$cellNames, length(mal_s$cellNames)), ]   # match the number of normal cells to malignant cells
  } else normal_downsample
  cells <- unique(c(normal_s$cellNames, mal_s$cellNames))
  fragments <- getFragmentsFromProject(ArchRProj = archr_merged_proj, cellNames = cells)
  cnv_object_list[[s]] <- scCNA(windows = windows, fragments = unlist(fragments), neighbors = 100, LFC = 1.5, FDR = 0.1,
                            force = FALSE, remove = c("chrM", "chrY", "chrX"), refcells = refcells, noise = 0.2)
}
saveRDS(cnv_object_list, file = file.path(out_dir, "patient_scatac_cnv_objects.rds"))

#---------------- 3. CNA correlation, hclust, tumor cluster ----------------
CNA_log2FC <- lapply(cnv_object_list, function(obj) {
  m <- clip(obj@assays@data$log2FC_correct, range(-1.5, 1.5))
  colnames(m) <- colnames(obj); rownames(m) <- obj@rowRanges$name
  m
})
atac_cna_hclust <- lapply(lapply(CNA_log2FC, cna_cor_fun), cna_hclust_fun, threads = 30)   # ward.D2 on 1 - correlation

# k and the tumor-cluster ids were chosen by eye from the correlation heatmaps
tumor_clusters <- list(BWH2 = list(k = 2, tumor = 2), BWH4 = list(k = 2, tumor = 1), BWH8 = list(k = 2, tumor = 2),
                       BWH9 = list(k = 2, tumor = 2), MGH235 = list(k = 2, tumor = 2),
                       MGH237 = list(k = 5, tumor = c(3, 4, 5)), MGH244 = list(k = 3, tumor = c(2, 3)))
cna_tumor_cells <- unlist(lapply(names(atac_cna_hclust), function(s) {
  tree <- cutree(atac_cna_hclust[[s]], k = tumor_clusters[[s]]$k)
  names(tree)[tree %in% tumor_clusters[[s]]$tumor]
}))

#---------------- 4. malignant call ----------------
# cna_pass: non-malignant clusters = "Normal"; Malignant_cell clusters with tumor CNA = "pass", otherwise "Unsolved"
# (samples not in cna_samples - BWH7, MGH238, MGH245 - have no CNA call, so their Malignant_cell cells are "Unsolved")
cna_pass <- data.frame(cellname = archr_proj$cellNames, scATAC_major = archr_proj$scATAC_major, cna_pass = "Normal")
is_mal <- cna_pass$scATAC_major == "Malignant_cell"
cna_pass$cna_pass[is_mal & cna_pass$cellname %in% cna_tumor_cells]  <- "pass"
cna_pass$cna_pass[is_mal & !cna_pass$cellname %in% cna_tumor_cells] <- "Unsolved"
# For the scATAC samples infercna_pass is the same as cna_pass (no matched RNA);
# malignant = "Malignant" if both pass, "Normal" if both Normal, otherwise "Unsolved"
cna_pass$infercna_pass <- cna_pass$cna_pass
cna_pass$malignant <- "Unsolved"
cna_pass$malignant[cna_pass$cna_pass == "pass"]   <- "Malignant"
cna_pass$malignant[cna_pass$cna_pass == "Normal"] <- "Normal"
for (col in c("cna_pass", "infercna_pass", "malignant")) {
  archr_merged_proj <- addCellColData(archr_merged_proj, data = cna_pass[[col]], cells = cna_pass$cellname, name = col, force = TRUE)
}

#---------------- 5. LSI / clustering on the merged project and export of the cell metadata ----------------
archr_merged_proj <- addIterativeLSI(archr_merged_proj, useMatrix = "TileMatrix", name = "IterativeLSI1", iterations = 2, varFeatures = 25000, dimsToUse = 1:30,
                                 clusterParams = list(resolution = c(0.1, 0.2, 0.4, 0.6, 0.8, 1), sampleCells = 10000, n.start = 10), force = TRUE)
archr_merged_proj <- addClusters(archr_merged_proj, reducedDims = "IterativeLSI1", method = "Seurat", name = "Clusters", resolution = 0.6, force = TRUE, maxClusters = 30)
archr_merged_proj <- addUMAP(archr_merged_proj, reducedDims = "IterativeLSI1", name = "UMAP", nNeighbors = 30, minDist = 0.5, metric = "cosine", force = TRUE)
archr_merged_proj <- addHarmony(archr_merged_proj, reducedDims = "IterativeLSI1", name = "Harmony", groupBy = "Sample", force = TRUE)
archr_merged_proj <- addUMAP(archr_merged_proj, reducedDims = "Harmony", name = "UMAPHarmony", nNeighbors = 30, minDist = 0.5, metric = "cosine")
saveArchRProject(archr_merged_proj, outputDirectory = file.path(out_dir, "01.atac_merge"), load = FALSE)

saveRDS(data.frame(archr_merged_proj@cellColData, check.names = FALSE), file = file.path(out_dir, "patient_scatac_cell_metadata.rds"))

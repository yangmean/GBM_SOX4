#######################################################################
# Patient scATAC-seq (10 GBM samples), step 1: fragments -> ArchR project, QC, clustering, major cell types
#
# Input : Cell Ranger ATAC `fragments.tsv.gz` of each sample
# Output: ArchR project (01.save_scATAC_proj) with `Sample`, QC metrics, `Clusters`, `major`
#
# Packages: ArchR, BSgenome.Hsapiens.UCSC.hg38 ; R 4.1.2 on the server
#######################################################################
library(ArchR)
addArchRThreads(threads = 30)
addArchRGenome("hg38")

#---------------- paths (edit) ----------------
cellranger_atac_dir <- "/path/to/cellranger_atac"  # <sample dir>/outs/fragments.tsv.gz
out_dir <- "output/patient_scatac/01.save_scATAC_proj"

#---------------- samples (name used in the project -> Cell Ranger ATAC folder) ----------------
sample_dirs <- c(BWH2 = "BWH2_count", BWH4 = "BWH4_count", BWH7 = "BWH7_count", BWH8 = "BWH8_2_count", BWH9 = "BWH9_count",
                 MGH235 = "MGH235_count", MGH237 = "MGH237_count", MGH238 = "MGH238_count",
                 MGH244 = "MGH244_count", MGH245 = "MGH245_count")
inputFiles <- file.path(cellranger_atac_dir, sample_dirs, "outs/fragments.tsv.gz")
names(inputFiles) <- names(sample_dirs)

#---------------- 1. Arrow files, doublet scores ----------------
# ArchR default cell filter at this stage: TSS enrichment >= 4 and >= 1000 fragments
ArrowFiles <- createArrowFiles(inputFiles = inputFiles, sampleNames = names(inputFiles),
                               minTSS = 4, minFrags = 1000, addTileMat = TRUE, addGeneScoreMat = TRUE)
# (the original run called addDoubletScores three times on groups of samples; ArchR scores each sample independently)
addDoubletScores(input = ArrowFiles, k = 10, knnMethod = "UMAP", LSIMethod = 1)

#---------------- 2. project, doublet removal, cell QC ----------------
archr_proj_raw <- ArchRProject(ArrowFiles = ArrowFiles, outputDirectory = out_dir, copyArrows = TRUE)
archr_proj <- filterDoublets(archr_proj_raw, filterRatio = 1)
keep <- archr_proj$cellNames[which(archr_proj$TSSEnrichment >= 7 & archr_proj$nFrags >= 5000)]   # final QC: TSS >= 7, nFrags >= 5000
archr_proj <- archr_proj[keep, ]

#---------------- 3. dimension reduction and clustering ----------------
archr_proj <- addIterativeLSI(archr_proj, useMatrix = "TileMatrix", name = "IterativeLSI1", iterations = 2, varFeatures = 25000, dimsToUse = 1:30,
                              clusterParams = list(resolution = c(0.1, 0.2, 0.4), sampleCells = 10000, n.start = 10))
archr_proj <- addHarmony(archr_proj, reducedDims = "IterativeLSI1", name = "Harmony", groupBy = "Sample", force = TRUE)
archr_proj <- addClusters(archr_proj, reducedDims = "IterativeLSI1", method = "Seurat", name = "Clusters", resolution = 0.8)
archr_proj <- addUMAP(archr_proj, reducedDims = "IterativeLSI1", name = "UMAP", nNeighbors = 30, minDist = 0.5, metric = "cosine")
archr_proj <- addUMAP(archr_proj, reducedDims = "Harmony", name = "UMAPHarmony", nNeighbors = 30, minDist = 0.5, metric = "cosine")

#---------------- 4. major cell types ----------------
# Clusters were annotated manually with gene-score markers
# (Mac: CD14, AIF1, FCER1G, CSF1R...; T cell: CD3E, CD28, RUNX3...; Oligodendrocyte: MOG, PLP1, MAG, SOX10, OLIG2...)
#   C2-C6 = Macrophage, C1 = T_cell, C16 = Oligodendrocyte, all other clusters = Malignant_cell
major_map <- c(C1 = "T_cell", C2 = "Macrophage", C3 = "Macrophage", C4 = "Macrophage", C5 = "Macrophage", C6 = "Macrophage",
               C16 = "Oligodendrocyte")
major <- unname(major_map[archr_proj$Clusters])
major[is.na(major)] <- "Malignant_cell"
archr_proj <- addCellColData(archr_proj, data = major, cells = archr_proj$cellNames, name = "major", force = TRUE)

saveArchRProject(archr_proj, outputDirectory = out_dir, load = FALSE)

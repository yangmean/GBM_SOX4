#######################################################################
# Patient scATAC-seq, step 3: Signac object on a common peak set + RNA-based annotation
#
# Input : Cell Ranger ATAC outputs (raw_peak_bc_matrix.h5 not needed; singlecell.csv, fragments.tsv.gz, peaks.bed)
#         patient_scatac_cell_metadata.rds   (from 02_scatac_cnv_malignant_call.R)
#         patient scRNA objects        (from ../01_patient_scrna/02_cnv_refine_malignant_and_state.R)
# Output: patient_scatac_signac.rds  (Seurat/Signac, 18,014 cells, assays ATAC + RNA(gene activity))
#
# Packages: Signac, Seurat (v4), EnsDb.Hsapiens.v86, GenomicRanges
#######################################################################
library(Signac)
library(Seurat)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
source("R_functions/sc_functions.R")   # Assign_sig(), scATAC_frag_process(), scRNA.process()

#---------------- paths (edit) ----------------
cellranger_atac_dir <- "/path/to/cellranger_atac"
atac_meta_file <- "output/patient_scatac/patient_scatac_cell_metadata.rds"
patient_rna_file <- "output/patient_scrna/patient_scrna_annotated.rds"
patient_rna_malignant_file <- "output/patient_scrna/patient_scrna_malignant.rds"
out_dir <- "output/patient_scatac"
gbm_signatures <- readRDS("reference/Signatures_GBM.rds")

sample_dirs <- c(BWH2 = "BWH2_count", BWH4 = "BWH4_count", BWH7 = "BWH7_count", BWH8 = "BWH8_2_count", BWH9 = "BWH9_count",
                 MGH235 = "MGH235_count", MGH237 = "MGH237_count", MGH238 = "MGH238_count", MGH244 = "MGH244_count", MGH245 = "MGH245_count")
samples <- names(sample_dirs)

#---------------- 1. gene annotation, ArchR cell metadata ----------------
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- "UCSC"
genome(annotations) <- "hg38"
atac_cell_meta <- readRDS(atac_meta_file)    # rownames: "<sample>#<barcode>"

#---------------- 2. common peak set (union of the per-sample Cell Ranger peaks) ----------------
sample_peaks <- lapply(samples, function(s) {
  makeGRangesFromDataFrame(read.table(file.path(cellranger_atac_dir, sample_dirs[[s]], "outs/peaks.bed"), col.names = c("chr", "start", "end")))
})
combined_peaks <- reduce(do.call(c, sample_peaks))
combined_peaks <- combined_peaks[width(combined_peaks) < 10000 & width(combined_peaks) > 20]

#---------------- 3. per-sample object: cells passing ArchR QC, counts on the common peaks, gene activity ----------------
atac_by_sample <- list()
for (s in samples) {
  out <- file.path(cellranger_atac_dir, sample_dirs[[s]], "outs")
  singlecell <- read.table(file.path(out, "singlecell.csv"), sep = ",", header = TRUE, row.names = 1, stringsAsFactors = FALSE)[-1, ]
  barcodes <- gsub(".*#", "", rownames(atac_cell_meta)[atac_cell_meta$Sample == s])     # cells kept by ArchR QC / doublet removal
  singlecell <- singlecell[intersect(barcodes, rownames(singlecell)), ]
  frag <- CreateFragmentObject(path = file.path(out, "fragments.tsv.gz"), cells = rownames(singlecell))
  counts <- FeatureMatrix(fragments = frag, features = combined_peaks, cells = rownames(singlecell))
  ob <- CreateChromatinAssay(counts, fragments = frag, sep = c(":", "-"))
  ob <- CreateSeuratObject(ob, assay = "ATAC", meta.data = singlecell)
  Annotation(ob) <- annotations
  ob <- ob[as.vector(seqnames(granges(ob)) %in% standardChromosomes(granges(ob))), ]          # standard chromosomes only
  ob[["RNA"]] <- CreateAssayObject(counts = GeneActivity(ob, assay = "ATAC"))                  # gene activity score
  atac_by_sample[[s]] <- ob
}

#---------------- 4. merge, LSI, UMAP, add ArchR metadata ----------------
patient_atac <- merge(atac_by_sample[[1]], y = atac_by_sample[-1], add.cell.ids = samples)
patient_atac <- RunTFIDF(patient_atac)
patient_atac <- FindTopFeatures(patient_atac, min.cutoff = 20)
patient_atac <- RunSVD(patient_atac)
patient_atac <- RunUMAP(patient_atac, dims = 2:50, reduction = "lsi")

atac_cell_meta$major_final <- atac_cell_meta$scATAC_major     # removed again before upload
atac_cell_meta$major_final[atac_cell_meta$major_final == "Malignant_cell" & atac_cell_meta$malignant == "Unsolved"] <- "Others"
atac_cell_meta_sub <- atac_cell_meta[atac_cell_meta$Sample %in% samples, ]
rownames(atac_cell_meta_sub) <- gsub("#", "_", rownames(atac_cell_meta_sub))
patient_atac <- AddMetaData(patient_atac, metadata = atac_cell_meta_sub)

Annotation(patient_atac) <- annotations
DefaultAssay(patient_atac) <- "RNA"
patient_atac <- CellCycleScoring(patient_atac, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)

#---------------- 5. annotation of malignant cells: gene-activity score with the GBM signatures ----------------
sig <- gbm_signatures[c(1, 4:8)]    # AC, MES1, MES2, NPC1, NPC2, OPC
atac_malignant <- subset(patient_atac, malignant == "Malignant")     # only cells with a CNA call
tmp <- Assign_sig(atac_malignant, sig = sig, unclassify = FALSE, hybrid = FALSE)
state_meta <- tmp@meta.data[, c(paste0(names(sig), seq_along(sig)), "state")]
rm(tmp)
colnames(state_meta) <- gsub("[0-9]$", "", colnames(state_meta))
state_meta$state <- gsub("[0-9]$", "", state_meta$state)
colnames(state_meta)[ncol(state_meta)] <- "ATAC_Activity_state"
atac_malignant <- AddMetaData(atac_malignant, metadata = state_meta)

#---------------- 6. annotation by label transfer from the patient scRNA-seq (CCA, gene activity vs RNA) ----------------
## non-malignant cells
atac_nonmalignant <- subset(patient_atac, scATAC_major != "Malignant_cell")
DefaultAssay(atac_nonmalignant) <- "ATAC"
atac_nonmalignant <- scATAC_frag_process(atac_nonmalignant, res = 0.4)
patient_rna <- readRDS(patient_rna_file)
rna_nonmalignant <- scRNA.process(subset(patient_rna, major != "Malignant cells"), res = 0.4)
rna_nonmalignant@active.ident <- factor(rna_nonmalignant$major)
rna_nonmalignant_ds <- scRNA.process(subset(rna_nonmalignant, downsample = 500), res = 0.4)     # 500 cells per cell type
DefaultAssay(atac_nonmalignant) <- "RNA"
anchors <- FindTransferAnchors(reference = rna_nonmalignant_ds, query = atac_nonmalignant, reduction = "cca")
nonmalignant_pred <- TransferData(anchorset = anchors, refdata = rna_nonmalignant_ds$major,
                                  weight.reduction = atac_nonmalignant[["lsi"]], dims = 2:30)[, "predicted.id", drop = FALSE]
atac_nonmalignant <- AddMetaData(atac_nonmalignant, metadata = nonmalignant_pred)

## malignant cells (transfer the scRNA malignant states)
atac_malignant@active.ident <- factor(atac_malignant$ATAC_Activity_state)
DefaultAssay(atac_malignant) <- "ATAC"
atac_malignant <- scATAC_frag_process(atac_malignant, res = 0.4)
rna_malignant <- scRNA.process(readRDS(patient_rna_malignant_file), res = 0.4)
rna_malignant@active.ident <- factor(rna_malignant$state)
rna_malignant_ds <- scRNA.process(subset(rna_malignant, downsample = 500), res = 0.4)
DefaultAssay(atac_malignant) <- "RNA"
anchors <- FindTransferAnchors(reference = rna_malignant_ds, query = atac_malignant, reduction = "cca")
malignant_pred <- TransferData(anchorset = anchors, refdata = rna_malignant_ds$state,
                               weight.reduction = atac_malignant[["lsi"]], dims = 2:30)[, "predicted.id", drop = FALSE]
atac_malignant <- AddMetaData(atac_malignant, metadata = malignant_pred)

#---------------- 7. add predicted.id and Activity_anno to the full object ----------------
unsolved <- patient_atac@meta.data[patient_atac$malignant == "Unsolved", "malignant", drop = FALSE]   # Malignant_cell without CNA call
colnames(unsolved) <- "predicted.id"
atac_predicted <- rbind(malignant_pred, nonmalignant_pred, unsolved)

activity <- rbind(setNames(atac_nonmalignant@meta.data[, "scATAC_major", drop = FALSE], "Activity_anno"),
                  setNames(atac_malignant@meta.data[, "ATAC_Activity_state", drop = FALSE], "Activity_anno"),
                  setNames(unsolved, "Activity_anno"))
patient_atac <- AddMetaData(patient_atac, metadata = atac_predicted)
patient_atac <- AddMetaData(patient_atac, metadata = activity)

saveRDS(patient_atac, file = file.path(out_dir, "patient_scatac_signac.rds"))

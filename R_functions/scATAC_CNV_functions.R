# scATAC CNV functions (scCNA() and helpers used by 02_patient_scatac/02_scatac_cnv_malignant_call.R)
library(ArchR)
library(Matrix)
library("RColorBrewer")
library(pheatmap)
library(SummarizedExperiment)
library(matrixStats)
library(readr)
library(GenomicRanges)
library(magrittr)
library(edgeR)
library(Seurat)
library(BSgenome.Hsapiens.UCSC.hg38)
library(RColorBrewer)
library(infercna)
library(scalop)
library(bigstatsr)
library(parallelDist)

#Functions
clip <- function(m, range = c(-3, 3)) {
  m = as.matrix(m)
  m[m < range[[1]]] <- range[[1]]
  m[m > range[[2]]] <- range[[2]]
  m
}
"%ni%" <- Negate("%in%")

countInsertions <- function(query, fragments, by = "RG") {
  #Count By Fragments Insertions
  inserts <- c(
    GRanges(
      seqnames = seqnames(fragments),
      ranges = IRanges(
        start(fragments),
        start(fragments)
      ),
      RG = mcols(fragments)[, by]
    ),
    GRanges(
      seqnames = seqnames(fragments),
      ranges = IRanges(
        end(fragments),
        end(fragments)
      ),
      RG = mcols(fragments)[, by]
    )
  )
  by <- "RG"
  overlapDF <- DataFrame(findOverlaps(query, inserts,
                                      ignore.strand = TRUE,
                                      maxgap = -1L,
                                      minoverlap = 0L,
                                      type = "any"
  ))
  overlapDF$name <- mcols(inserts)[overlapDF[, 2], by]
  overlapTDF <- transform(overlapDF, id = match(name, unique(name)))
  # Calculate Overlap Stats
  inPeaks <- table(overlapDF$name)
  total <- table(mcols(inserts)[, by])
  total <- total[names(inPeaks)]
  frip <- inPeaks / total
  # Summarize
  sparseM <- Matrix::sparseMatrix(
    i = overlapTDF[, 1],
    j = overlapTDF[, 4],
    x = rep(1, nrow(overlapTDF)),
    dims = c(length(query), length(unique(overlapDF$name)))
  )
  colnames(sparseM) <- unique(overlapDF$name)
  total <- total[colnames(sparseM)]
  frip <- frip[colnames(sparseM)]
  out <- list(counts = sparseM, frip = frip, total = total)
  return(out)
}

makeWindows <- function(genome, blacklist, windowSize = 10e6, slidingSize = 2e6) {
  chromSizes <- GRanges(names(seqlengths(genome)), IRanges(1, seqlengths(genome)))
  chromSizes <- GenomeInfoDb::keepStandardChromosomes(chromSizes, pruning.mode = "coarse")
  windows <- slidingWindows(x = chromSizes, width = windowSize, step = slidingSize) %>%
    unlist() %>%
    .[which(width(.) == windowSize), ]
  mcols(windows)$wSeq <- as.character(seqnames(windows))
  mcols(windows)$wStart <- start(windows)
  mcols(windows)$wEnd <- end(windows)
  message("Subtracting Blacklist...")
  windowsBL <- lapply(seq_along(windows), function(x) {
    if (x %% 100 == 0) {
      message(sprintf("%s of %s", x, length(windows)))
    }
    gr <- GenomicRanges::setdiff(windows[x, ], blacklist)
    mcols(gr) <- mcols(windows[x, ])
    return(gr)
  })
  names(windowsBL) <- paste0("w", seq_along(windowsBL))
  windowsBL <- unlist(GRangesList(windowsBL), use.names = TRUE)
  mcols(windowsBL)$name <- names(windowsBL)
  message("Adding Nucleotide Information...")
  windowSplit <- split(windowsBL, as.character(seqnames(windowsBL)))
  windowNuc <- lapply(seq_along(windowSplit), function(x) {
    message(sprintf("%s of %s", x, length(windowSplit)))
    chrSeq <- Biostrings::getSeq(
      genome,
      chromSizes[which(as.character(seqnames(chromSizes)) == names(windowSplit)[x])]
    )
    grx <- windowSplit[[x]]
    aFreq <- alphabetFrequency(Biostrings::Views(chrSeq[[1]], ranges(grx)))
    mcols(grx)$GC <- rowSums(aFreq[, c("G", "C")]) / rowSums(aFreq)
    mcols(grx)$AT <- rowSums(aFreq[, c("A", "T")]) / rowSums(aFreq)
    return(grx)
  }) %>%
    GRangesList() %>%
    unlist() %>%
    sortSeqlevels() %>%
    sort()
  windowNuc$N <- 1 - (windowNuc$GC + windowNuc$AT)
  windowNuc
}

scCNA <- function(windows, fragments, neighbors = 100, LFC = 1.5, FDR = 0.1, force = FALSE, remove = c("chrM", "chrX", "chrY"), refcells = NULL, noise = 0.1) {
  # Keep only regions in filtered chromosomes
  windows <- GenomeInfoDb::keepStandardChromosomes(windows, pruning.mode = "coarse")
  fragments <- GenomeInfoDb::keepStandardChromosomes(fragments, pruning.mode = "coarse")
  windows <- windows[seqnames(windows) %ni% remove]
  fragments <- fragments[seqnames(fragments) %ni% remove]
  
  # Count Insertions in windows
  message("Getting Counts...")
  counts <- countInsertions(windows, fragments, by = "RG")[[1]]
  message("Summarizing...")
  windowSummary <- GRangesList()
  countSummary <- matrix(nrow = length(unique(windows$name)), ncol = ncol(counts))
  refcells_index <- lapply(refcells, function(x) which(colnames(counts) %in% x))
  #Calculate windows features (GC content) and summary counts in each windows
  for (x in seq_along(unique(mcols(windows)$name))) {
    if (x %% 100 == 0) {
      message(sprintf("%s of %s", x, length(unique(mcols(windows)$name))))
    }
    idx <- which(mcols(windows)$name == unique(mcols(windows)$name)[x])
    wx <- windows[idx, ]
    wo <- GRanges(mcols(wx)$wSeq, ranges = IRanges(mcols(wx)$wStart, mcols(wx)$wEnd))[1, ]
    mcols(wo)$name <- mcols(wx)$name[1]
    mcols(wo)$effectiveLength <- sum(width(wx))
    mcols(wo)$percentEffectiveLength <- 100 * sum(width(wx)) / width(wo)
    mcols(wo)$GC <- sum(mcols(wx)$GC * width(wx)) / width(wo)
    mcols(wo)$AT <- sum(mcols(wx)$AT * width(wx)) / width(wo)
    mcols(wo)$N <- sum(mcols(wx)$N * width(wx)) / width(wo)
    countSummary[x, ] <- Matrix::colSums(counts[idx, , drop = FALSE])
    windowSummary[[x]] <- wo
  }
  windowSummary <- unlist(windowSummary)
  
  # Keep only regions/windows with less than 0.1% N
  keep <- which(windowSummary$N < 0.001)
  windowSummary <- windowSummary[keep, ]
  countSummary <- countSummary[keep, ]
  
  # Now determine the nearest neighbors by GC content
  message("Computing Background...")
  bdgMean <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  bdgSd <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  log2FC <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  z <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  pval <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  log2FC_clip <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary))
  log2FC_ref_correct <- matrix(nrow = nrow(countSummary), ncol = ncol(countSummary)) #Add refcell correct matrix 
  
  for (x in seq_len(nrow(countSummary))) {
    if (x %% 100 == 0) {
      message(sprintf("%s of %s", x, nrow(countSummary)))
    }
    # Get Nearest Indices
    idxNN <- head(order(abs(windowSummary$GC[x] - windowSummary$GC)), neighbors + 1)
    idxNN <- idxNN[idxNN %ni% x]
    # Background
    if (any(colMeans(countSummary[idxNN, ]) == 0)) {
      if (force) {
        message("Warning! Background Mean = 0 Try a higher neighbor count or remove cells with 0 in colMins")
      } else {
        stop("Background Mean = 0!")
      }
    }
    bdgMean[x, ] <- colMeans(countSummary[idxNN, ])
    bdgSd[x, ] <- matrixStats::colSds(countSummary[idxNN, ])
    log2FC[x, ] <- log2((countSummary[x, ] + 1e-5) / (bdgMean[x, ] + 1e-5))
    z[x, ] <- (countSummary[x, ] - bdgMean[x, ]) / bdgSd[x, ]
    pval[x, ] <- 2 * pnorm(-abs(z[x, ]))
    
    #de-noise to reference cells
    if (!is.null(refcells)){
      log2FC_clip[x, ] <- clip(log2FC[x, ], range(-3, 3))
      log2FC_ref_range <- refRange(log2FC_clip[x, ], refcells_index)
      log2FC_ref_correct[x, ] <- refCorrect(log2FC_clip[x, ], min = log2FC_ref_range$min, max = log2FC_ref_range$max, noise = noise)
    }
  }
  padj <- apply(pval, 2, function(x) p.adjust(x, method = "fdr"))
  CNA <- matrix(0, nrow = nrow(countSummary), ncol = ncol(countSummary))
  CNA[which(log2FC >= LFC & padj <= FDR)] <- 1
  
  se <- SummarizedExperiment(
    assays = SimpleList(
      CNA = CNA,
      counts = countSummary,
      log2FC = log2FC,
      log2FC_correct = log2FC_ref_correct, 
      padj = padj,
      pval = pval,
      z = z,
      bdgMean = bdgMean,
      bdgSd = bdgSd
    ),
    rowRanges = windowSummary
  )
  colnames(se) <- colnames(counts)
  return(se)
}

refRange <- function(v, refcells_index){
  ref_avg <- lapply(refcells_index, function(x) mean(v[x]))
  baseMin = min(unlist(ref_avg))
  baseMax = max(unlist(ref_avg))
  return(list(min = baseMin, max = baseMax))
}

refCorrect <- function(v, min, max, noise = NULL){
  if (!is.null(noise)){
    min = min - noise
    max = max + noise
  }
  above = v > max
  below = v < min
  normal = !above & !below
  v[above] <- v[above] - max
  v[below] <- v[below] - min
  v[normal] <- 0
  v
}

scATAC_CNV_plot <- function(CNVobj, anno_color = NULL, save_dir = NULL, sample = NULL, ref_correct = T){
  anno_color <- list(chromosome = rep(c("lightgray", "black"), 11))
  names(anno_color$chromosome) <- paste0("chr", 1:22)
  print(paste0("Plot CNV heatmap for sample: ", sample))
  if (ref_correct){
    print("Plot with corrected log2FC values...")
    cnv.fc <- CNVobj@assays@data$log2FC_correct
  }else{
    print("Plot with raw log2FC values...")
    cnv.fc <- CNVobj@assays@data$log2FC
  }
  cnv.fc <- clip(cnv.fc, range(-1.5, 1.5))
  cnv.fc <- data.frame(t(cnv.fc))
  rownames(cnv.fc) <- CNVobj@colData@rownames 
  colnames(cnv.fc) <- CNVobj@rowRanges$name
  cnv.gr <- CNVobj@rowRanges
  cnv.gr <- cnv.gr[cnv.gr$percentEffectiveLength>90, ]
  anno_col <- data.frame(row.names = cnv.gr$name, chromosome = seqnames(cnv.gr))
  cnv.fc <- cnv.fc[, cnv.gr$name]
  #plot
  bk = seq(-1.5, 1.5, length.out = 100)
  heatmap_color <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)
  tiff(paste0(save_dir, sample, "_scATAC_CNV.tiff"), width = ncol(cnv.fc), height = nrow(cnv.fc)/3)
  pheatmap(cnv.fc, annotation_col = anno_col, scale = "none", cluster_cols = F, cluster_rows = T, clustering_method = "ward.D2", 
            show_rownames = F, show_colnames = F, treeheight_row = 0, annotation_colors = anno_color, 
            color = heatmap_color, breaks = bk)
  dev.off()
}

cna_cor_fun <- function(cna_m){
  cna_cor <- bigstatsr::big_cor(as_FBM(cna_m))
  cna_cor.t <- data.frame(as.matrix(cna_cor[1:nrow(cna_cor), 1:nrow(cna_cor)]), check.names = F)
  colnames(cna_cor.t) <- colnames(cna_m)
  rownames(cna_cor.t) <- colnames(cna_m)
  return(cna_cor.t)
}
cna_hclust_fun <- function(cna_cor, threads = 20){
  cna_cor.hclust <- hclust(parallelDist::parDist((1-as.matrix(cna_cor)), threads = threads, method = "euclidean"), method = "ward.D2")
  return(cna_cor.hclust)
}
#If want to add gaps between chromosomes in the heatmap: gaps_col = cumsum(table(anno_col$chromosome)


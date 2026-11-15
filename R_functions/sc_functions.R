# Helper functions used by the scripts in this repository (sourced as R_functions/sc_functions.R)

library(Seurat)

library(ggplot2)

library("DoubletFinder")

"%ni%" <- Negate("%in%")

####################single cell transcriptome sequence processing####################
scRNA.process <- function(object, res = 0.6){
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2000)
  object <- ScaleData(object, features = VariableFeatures(object))
  object <- RunPCA(object, features = VariableFeatures(object), npcs = 50)
  object <- RunUMAP(object, dims = 1:30)
  object <- FindNeighbors(object, dims = 1:30)
  object <- FindClusters(object, resolution = res)
  return(object)
}

clip <- function (m, range = c(-3, 3)) 
{
  m = as.matrix(m)
  m[m < range[[1]]] = range[[1]]
  m[m > range[[2]]] = range[[2]]
  m
}

count2tpm <- function(x){
  count_sum = colSums(x)
  tpmmat = t(apply(x, 1, function(x) x/count_sum * 1000000))
  return(tpmmat)
}

tpm2log <- function(x, center = FALSE){
  logged = log2(x/10 + 1)
  if(center){
    logged <- sweep(logged, 1, rowMeans(logged))
  }
  return(logged)
}

####################################preparing data for NMF running#########################################
cell_gene_matrix <- function(object, 
                             variable = TRUE, 
                             nvariable = 2000, 
                             nhigh = 7000, 
                             normalize = TRUE, 
                             normalize_method = "LogNormalize", 
                             remove = FALSE, 
                             assay = "RNA", 
                             return = "scale", 
                             min_thresh = NULL){
  DefaultAssay(object) <- assay
  object <- FindVariableFeatures(object, nfeatures = nvariable)
  if(normalize == FALSE){
    mat <- as.matrix(GetAssayData(object, slot = "data", assay = assay))
    mat.center <- as.matrix(GetAssayData(object, slot = "scale.data", assay = assay))
    print("No Normalization!")
  }
  if(normalize == TRUE & normalize_method == "LogNormalize"){
    object <- NormalizeData(object, normalization.method = "LogNormalize")
    object <- ScaleData(object, features = rownames(object))
    mat <- as.matrix(GetAssayData(object, slot = "data", assay = assay))
    mat.center <- as.matrix(GetAssayData(object, slot = "scale.data", assay = assay))
    print("LogNormalization!")
  }
  if(normalize == TRUE & normalize_method == "RC"){
    object <- NormalizeData(object, normalization.method = "RC", scale.factor = 1000000)
    mat <- as.matrix(GetAssayData(object, slot = "data", assay = assay))
    mat <- log2(mat/10 + 1)
    mat.center <- scalop::rowcenter(mat, by = "mean")
    print("RC Normalizeation!")
  }
  if(remove == TRUE){
    mat <- mat[remove_gene(rownames(mat)), ]
    print("Remove MT- and LINC genes!")
  }
  mat.mean <- rowMeans(mat)
  if(!is.null(min_thresh)){
    print("no min_thresh")
    mat <- mat[names(mat.mean)[mat.mean>min_thresh], ]
  }
  if(nrow(mat) > nhigh){
    high_genes <- names(sort(rowMeans(mat), decreasing = TRUE)[1:nhigh])
  }else{
    high_genes <- rownames(mat)
  }
  if(variable == TRUE){
    genes <- unique(union(high_genes, VariableFeatures(object)))
    print("Using highly expressed and variable genes!")
  }else{
    genes <- high_genes
  }
  mat.center <- mat.center[genes, ]
  mat.center[mat.center<0] <- 0
  if(return == "scale"){
    print("Return scale data!")
    return(mat.center)
  }
  if(return == "tpm"){
    print("Return normalized data!")
    return(mat)
  }
}

########################################Assign the signature score and cell signature state to different cell and identify hybrid cells########################################
#input: seurat object and the signature should be a list
hybrid_identify <- function(x, sig_score = NULL){
  hybrid = FALSE
  sort_x = sort(x, decreasing = TRUE)
  second_value = sort_x[2]
  second_state = names(sort_x[2])
  second_var = sort_x[2] - sort_x[3]
  if(second_value>1 & second_var>0.3 & second_value > sig_score[second_state, ]$top10){
    hybrid = TRUE
  }
  return(hybrid)
}

unclassify_identity <- function(x, diff = 0.1, max = 0.3){
  unclassify = FALSE
  sort_x = sort(x, decreasing = TRUE)
  first_value = sort_x[1]
  second_value = sort_x[2]
  diff = first_value - second_value
  if(first_value < max || diff < diff){
    unclassify = TRUE
  }
  return(unclassify)
}

Assign_sig <- function(seurat.object = NULL, sig = NULL, hybrid = TRUE, state = T, col.name = "state", unclassify = F){
  seurat.object <- AddModuleScore(seurat.object, features = sig, name = names(sig))
  metadata <- seurat.object@meta.data
  signature_len <- length(sig)
  metadata_len <- ncol(metadata)
  meta_start = metadata_len-signature_len + 1
  meta_end = metadata_len
  metadata[, col.name] <- apply(metadata[, meta_start : meta_end], 1, function(x) {names(sort(x, decreasing = TRUE)[1])})
  #identify hybrid
  if(hybrid){
    top10.score <- data.frame()
    for (n in colnames(metadata)[meta_start : meta_end]) {
      score = metadata[rownames(metadata)[metadata[, col.name] %in% n], n]
      top10.score = rbind(top10.score, c(n, score.top10 = quantile(sort(score, decreasing = TRUE), 0.9)))
    }
    colnames(top10.score) <- c("sig", "top10")
    rownames(top10.score) <- top10.score$sig
    metadata$hybrid <- apply(metadata[, meta_start : meta_end], 1, function(x) hybrid_identify(x, top10.score))
    print(paste0("Hybrid cells: ", sum(metadata$hybrid)))
    if(sum(metadata$hybrid)>0){
      metadata[metadata$hybrid == TRUE, col.name] <- "hybrid"
    }
  }
  if(unclassify){
    metadata$unclassify <- apply(metadata[, meta_start : meta_end], 1, function(x) unclassify_identity(x))
    print(paste0("Unclassified cells: ", sum(metadata$unclassify)))
    if(sum(metadata$unclassify)>0){
      metadata[metadata$unclassify == TRUE, col.name] <- "unclassify"
    }
  }
  meta.state <- metadata[, col.name]
  names(meta.state) <- metadata$cellname
  if(state){
    seurat.object <- AddMetaData(seurat.object, metadata = list(meta.state), col.name = col.name)
  }
  return(seurat.object)
}

######################################## Generate robust gene programs and MPs with NMF ########################################
get_prog_list <- function(nmf_sample_list){
  prog_list = list()
  for (s in names(nmf_sample_list)) {
    print(s)
    nmf.res <- nmf_sample_list[[s]]
    nmf_mats <- c()
    for (n in names(nmf.res$fit)) {
      pro_basis <- basis(nmf.res$fit[[n]])
      colnames(pro_basis) <- paste0(s, ".k", n, ".", 1:n)
      nmf_mats <- cbind(nmf_mats, pro_basis)
    }
    prog_list[[s]] <- nmf_mats
  }
  return(prog_list)
}

remove_gene <- function(c, lnc_gene = T, MT_gene = T){
  if(lnc_gene){
    c <- c[grep("^A.[0-9].*\\.[0-9]$", c, invert = T)]
  }
  if(MT_gene){
    c <- c[grep("^MT-.*", c, invert = T)]
  }
  return(c)
}

###########Define gradient color 
library(viridis)

custom_magma <- c(colorRampPalette(c("white", rev(magma(323, begin = 0.15))[1]))(10), rev(magma(323, begin = 0.18)))#for similarity, correlation

####################single cell ATAC-seq processing####################
scATAC_frag_process <- function(object, res = 0.3){
  object <- RunTFIDF(object) #Normalize
  object <- FindTopFeatures(object, min.cutoff = "q0")#using all features
  object <- RunSVD(object)
  object <- RunUMAP(object, reduction = "lsi", dims = 2:30)
  object <- FindNeighbors(object, reduction = "lsi", dims = 2:30)
  object <- FindClusters(object, verbose = F, algorithm = 3, resolution = res)
  return(object)
}

#############################DoubletFinder to find doublets
#start from one.sample.seurat object
#pK value 
DoubletFun <- function(object, doubeltrate = 0.055){
  sweep.list <- paramSweep_v3(object, PCs = 1:30, sct = F)
  sweep.stats <- summarizeSweep(sweep.list, GT = FALSE)
  sweep.bcmvn <- find.pK(sweep.stats)
  sweep.bcmvn <- sweep.bcmvn$pK[which.max(sweep.bcmvn$BCmetric)] %>% as.character() %>% as.numeric()
  
  doubeltrate <- doubeltrate ## Assuming 5.5% doublet formation rate when loading 12,000 cells - tailor for your dataset
  #one.sample.seurat.doublet.celltype <- modelHomotypic(one.sample.seurat$subname) 
  nExp_poi <- round(doubeltrate*ncol(object)) #predicte the number of doublets
  doublet <- doubletFinder_v3(object, PCs = 1:30, pN = 0.25, pK = sweep.bcmvn, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  col.index <- grep("DF.classifications_.*", colnames(doublet@meta.data))
  object <- AddMetaData(doublet, metadata = doublet@meta.data[, col.index], col.name = "doublet")
  object@meta.data[, c(col.index-1, col.index)] <- NULL
  return(object)
}

########################################Scatter plot for four state###############################
State_scatter <- function(x, x1 = "MES", x2 = "AC", y1 = "NPC", y2 = "OPC"){
  x_axis <- c()
  y_axis <- c()
  npc <- x[, y1]
  opc <- x[, y2]
  mes <- x[, x1]
  ac <- x[, x2]
  for (r in seq(1, nrow(x), 1)) {
    print(r)
    npc_s = npc[r]
    opc_s = opc[r]
    ac_s = ac[r]
    mes_s = mes[r]
    y = max(npc_s, opc_s) - max(ac_s, mes_s)
    y.scale = sign(y) * log2(abs(y) + 1)
    if(y > 0){
      x = npc_s - opc_s
      
    }else{
      x = mes_s - ac_s
    }
    x.scale = sign(x) * log2(abs(x) + 1)
    x_axis <- append(x_axis, x.scale)
    y_axis <- append(y_axis, y.scale)
  }
  scatter_df = data.frame(x_axis, y_axis)
}

#Calculate cna value correlation and clustering 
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

min_max_fun <- function(v){
  v.min = min(v)
  v.max = max(v)
  v.nor <- (v - v.min)/(v.max - v.min)
  return(v.nor)
}

theme_ym <- theme(panel.grid = element_blank(),
                  panel.background = element_rect(fill = "white", color = "black"), 
                  axis.title = element_text(size = 18),
                  plot.title = element_text(size = 25), 
                  legend.background = element_rect(fill = "white", colour = "black"), 
                  legend.key = element_blank(), 
                  legend.title = element_text(size = 15))

#Set color code for all cell types
malignant_state_color <- c("#D97A86", "#D97A86", "#D97A86", "#FA8072", "#FA8072", "#EEAD0E", "#228B22", "#22B0AB", "#5596BF", "#5596BF", "#A07833", "#D53D8B", "#BFEFFF", "#8B5F65", "#EE7600", 
                           "#FF6A6A", "#2E8B57", "#2E8B57", "#2E8B57", "#62BBC7", "#BD80FF", "gray", "darkgrey", "darkgrey", 
                           "#EEE685", "#66CD00", "#8B3A62", "#551A8B", "#0000CD", "#6CA6CD")

names(malignant_state_color) <- c("MES1", "MES", "MES2", "Hypoxia", "MES_Hypoxia", "AC", "OPC", "NPC1", "NPC2", "NPC", "GPC", "CC", "Neuron", "Stress", "Cilia", 
                                  "Macrophage", "Malignant_cell", "Malignant cells", "Malignant", "Oligodendrocyte", "T_cell", "Others", "unclassify", "unresolved", 
                                  "Inh_neuron", "Exc_neuron", "EC", "OPC_normal", "Pericyte", "Astrocyte")

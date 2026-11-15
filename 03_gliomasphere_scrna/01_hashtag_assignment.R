#######################################################################
# Gliomasphere scRNA-seq with cell hashing, step 1: assign each 10x cell barcode to a hashtag (sample)
#
# Run once per 10x run, on the hashtag-library FASTQ files (R1 = cell barcode, R2 = hashtag):
#   Rscript 01_hashtag_assignment.R -a <hashtag_R1.fastq.gz> -b <hashtag_R2.fastq.gz> -o <outdir>/ -f A0251,A0252[,A0253,A0254]
# Output (in <outdir>): CB_hash_count.csv, CB_hash_count_CPM_nor.csv, CB_hash_assign.csv (+ distribution pdfs)
#   - hashtag read = 15 bp, allowing 1 mismatch to the BioLegend TotalSeq-A barcode (reference/BioLegend_TotalA_Human_Barcode.csv)
#   - a cell-hash pair needs > 3 reads; hashtag counts are CPM-normalised; a cell is assigned to a hashtag when its enrichment
#     score (hashtag CPM relative to the other hashtags, see the code) is > 10, otherwise it stays 'unassigned'
#######################################################################
suppressPackageStartupMessages({
  library("ShortRead", verbose = F, quietly = T)
  library("edgeR", verbose = F, quietly = T)
  library("ggplot2", verbose = F, quietly = T)
  library("dplyr", verbose = F, quietly = T)
  library("optparse", verbose = F, quietly = T)
})

option_list <- list(make_option(c("-a", "--read1"), type = "character", default = NULL, help = "R1 read"), 
                    make_option(c("-b", "--read2"), type = "character", default = NULL, help = "R2 read"), 
                    make_option(c("-o", "--outdir"), type = "character", default = NULL, help = "The output directory"), 
                    make_option(c("-f", "--hashtag"), type = "character", default = NULL, help = "HashTag ID, eg. A0251,A0252"))
opt_parser <- OptionParser(usage = "Usage: %prog [options]\nDescription: This script will extract the hash tag information and 10x cell barcode for all cells.", 
                           option_list = option_list)
opt <- parse_args(opt_parser)
if(is.null(opt$read1)){
  print_help(opt_parser)
  stop("Please enter the R1 read")
}

if(is.null(opt$read2)){
  print_help(opt_parser)
  stop("Please enter the R2 read")
}

if(is.null(opt$outdir)){
  print_help(opt_parser)
  stop("Please enter the output directory")
}

if(is.null(opt$hashtag)){
  print_help(opt_parser)
  stop("Please enter the HashTag ID")
}

#Define function
min_max_fun <- function(v){
  v.min = min(v)
  v.max = max(v)
  v_nor <- (v - v.min)/(v.max - v.min)
  return(v_nor)
}

hash_tag_id <- unlist(strsplit(opt$hashtag, ","))
print(hash_tag_id)
R1 = opt$read1
print(R1)
R2 = opt$read2
print(R2)
outdir = opt$outdir
#read in hash-tag barcode sequence
hash_tag <- read.table("reference/BioLegend_TotalA_Human_Barcode.csv", sep = ",", header = T, check.names = F)
#read in sequenced feature barcode sequence reads
print("Process R1...")
CB = as.character(sread(readFastq(R1)))
CB = substr(CB, start = 1, stop = 16)
print("Process R2...")
FB = as.character(sread(readFastq(R2)))
FB = substr(FB, start = 1, stop = 15)

CB_FB <- data.frame(CB = CB, FB = FB)
cell_hash_count_list <- list()
print("Match process...")
for (b in hash_tag_id) {
  hash = hash_tag[hash_tag$ID == b, ]$Barcode
  print(paste0(b, ": ", hash))
  hash_match = adist(hash, CB_FB$FB)
  hash_match = CB_FB[hash_match < 2, ] #allow 1 mismatch
  cell_count = table(hash_match$CB)
  cell_fileter = cell_count[cell_count>3]
  cell_hash_count = data.frame(CB = names(cell_fileter), value = as.numeric(cell_fileter))
  colnames(cell_hash_count)[2] = b
  cell_hash_count_list[[b]] = cell_hash_count
}
cell_hash_count_merge = Reduce(function(x, y) merge(x, y, by = "CB", all = T), cell_hash_count_list)
cell_hash_count_merge[is.na(cell_hash_count_merge)] = 0
rownames(cell_hash_count_merge) = cell_hash_count_merge$CB
cell_hash_count_merge$CB <- NULL
write.table(cell_hash_count_merge, file = paste0(outdir, "CB_hash_count.csv"), sep = ",", col.names = T, row.names = T, quote = F)

#normalize
cell_hash_count_merge_nor = data.frame(edgeR::cpm(cell_hash_count_merge), check.names = F)
write.table(cell_hash_count_merge_nor, file = paste0(outdir, "CB_hash_count_CPM_nor.csv"), sep = ",", col.names = T, row.names = T, quote = F)

cell_hash_count_merge_nor_min_max = data.frame(t(apply(cell_hash_count_merge_nor, 1, min_max_fun)), check.names = F)
for (i in colnames(cell_hash_count_merge_nor_min_max)) {
  p <- ggplot(cell_hash_count_merge_nor_min_max, aes(x = .data[[i]])) + 
    geom_histogram(bins = 100) + 
    theme_bw() + 
    labs(title = paste0(i, "_HashTag_distribution"))
  ggsave(filename = paste0(outdir, i, "_distribution.pdf"), plot = p, width = 10, height = 10)
}
#Assign hash tag information to 10x CB 
hash_tag_id = colnames(cell_hash_count_merge_nor)
CB_hash_assign = data.frame(row.names = rownames(cell_hash_count_merge_nor))
CB_hash_assign$assignment <- "unassigned"
for (h in hash_tag_id) {
  CB_hash_assign[, h] = (cell_hash_count_merge_nor[, h]) / (cell_hash_count_merge_nor[, setdiff(hash_tag_id, h)] + 0.000001)
}
CB_hash_assign <- CB_hash_assign %>%
  rowwise() %>%
  mutate(new_assignment = {cols_gt_10 <- hash_tag_id[c_across(all_of(hash_tag_id)) > 10] 
                            if (length(cols_gt_10) > 0) cols_gt_10[1] else assignment}) %>%
  ungroup() %>%
  mutate(assignment = new_assignment) %>% 
  select(-new_assignment)
CB_hash_assign$CB = rownames(cell_hash_count_merge_nor)
write.table(CB_hash_assign, file = paste0(outdir, "CB_hash_assign.csv"), sep = ",", col.names = T, row.names = F, quote = F)


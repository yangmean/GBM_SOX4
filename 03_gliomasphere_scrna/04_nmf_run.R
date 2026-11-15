#######################################################################
# Gliomasphere scRNA-seq SOX4 OE / KD, step 6: NMF on each control sample (run on the HPC cluster with MPI)
#
#   Rscript 04_nmf_run.R <nmf_dir>
#
# Input : <nmf_dir>/NMF_in/<name>.rds    (from 03_nmf_input_preparation.R; the file name before the first "." is the sample name)
# Output: <nmf_dir>/NMF_out/<name>.NMF_rank.rds   (NMF::nmf result for ranks 2-11; $fit is a list named "2" ... "11")
#   - method "snmf/r" (NMF package), rank range 2-11, default seed; negative values set to 0, genes with all-zero rows removed
#   - <nmf_dir>/NMF_out/ must exist before the run
#   - run with 30 MPI workers (doMPI); the original run used R 4.0.2 on the Partners HPC
# The programmes (columns of the gene basis matrix, one set per rank) are read in 05_meta_program_generation.R.
#
# Packages: NMF, doMPI (Rmpi)
#######################################################################
library(NMF)
library(doMPI)

cl <- startMPIcluster(30)
registerDoMPI(cl)

args <- commandArgs(trailingOnly = TRUE)
nmf_dir <- args[1]
rank_lb <- 2
rank_ub <- 11

#---------------- NMF for every input matrix ----------------
files <- list.files(file.path(nmf_dir, "NMF_in"))
for (f in files) {
  name <- unlist(strsplit(f, "\\."))[1]
  m <- readRDS(file.path(nmf_dir, "NMF_in", f))
  m[m < 0] <- 0                 # NMF needs non-negative input
  m <- na.omit(m)
  m <- m[rowSums(m) > 0, ]
  res <- NMF::nmf(x = m, rank = c(rank_lb, rank_ub), method = "snmf/r", .opt = "vP", .pbackend = NULL)
  saveRDS(res, file = file.path(nmf_dir, "NMF_out", paste0(name, ".NMF_rank.rds")))
}
closeCluster(cl)
mpi.quit()

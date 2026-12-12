# Readers of the cell-line sets for calib-cell-lines.R and
# calib-reference.R: counts (genes x cells, sparse) and the true line of
# each cell (NA where it cannot be told). See calib-cell-lines.R for the
# files and the truth.

read_10x <- function(data_dir, set) {
  p <- file.path(data_dir, "10x", set, "filtered_matrices_mex", "hg19")
  m <- methods::as(Matrix::readMM(file.path(p, "matrix.mtx")), "CsparseMatrix")
  genes <- utils::read.delim(file.path(p, "genes.tsv"), header = FALSE)
  dimnames(m) <- list(make.unique(genes$V2), readLines(file.path(p, "barcodes.tsv")))
  xist <- m["XIST", ]
  cd3 <- Matrix::colSums(m[c("CD3D", "CD3E", "CD3G"), ])
  share <- xist / (xist + cd3)
  truth <- ifelse(share > 0.9, "293T", ifelse(share < 0.1, "Jurkat", NA))
  if (set == "293t") truth[] <- "293T"
  if (set == "jurkat") truth[] <- "Jurkat"
  list(counts = m, truth = truth)
}

# The five-line set. `mixology/5cl_counts.rds`, if present, is used in place
# of the .RData: the list this function returns, saved on a machine that has
# SingleCellExperiment, for one that does not.
read_5cl <- function(data_dir) {
  plain <- file.path(data_dir, "mixology", "5cl_counts.rds")
  if (file.exists(plain)) return(readRDS(plain))
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("SingleCellExperiment is needed to read the five-line set")
  }
  e <- new.env()
  load(file.path(data_dir, "mixology", "sincell_with_class_5cl.RData"), envir = e)
  s <- e$sce_sc_10x_5cl_qc
  s <- s[, s$demuxlet_cls == "SNG"]
  m <- methods::as(SingleCellExperiment::counts(s), "CsparseMatrix")
  list(counts = m, truth = as.character(s$cell_line_demuxlet))
}

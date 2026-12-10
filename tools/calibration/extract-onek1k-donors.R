# Extract every cell of the n donors with the most cells from the OneK1K
# h5ad (CELLxGENE, raw counts in CSR), as a cells x genes dgCMatrix per donor
# with the annotated cell types. Input for calib-onek1k.R.
#
# Usage: Rscript extract-onek1k-donors.R <onek1k.h5ad> <out dir> <n donors>
# Needs rhdf5 and Matrix. Reads only the selected rows of the matrix.
suppressMessages({library(rhdf5); library(Matrix)})
a <- commandArgs(TRUE); f <- a[1]; out <- a[2]; n_donors <- as.integer(a[3])
ls <- h5ls(f, recursive = 2)
xg <- if ("raw" %in% ls$name[ls$group == "/"]) "raw/X" else "X"
vg <- if (xg == "raw/X") "raw/var" else "var"
enc <- h5readAttributes(f, xg); n_genes <- enc$shape[2]
cat_col <- function(nm) {
  g <- paste0("obs/", nm)
  codes <- as.integer(h5read(f, paste0(g, "/codes"))); cats <- as.character(h5read(f, paste0(g, "/categories")))
  cats[codes + 1L]
}
donor <- cat_col("donor_id"); ctype <- cat_col("cell_type")
vidx <- h5readAttributes(f, vg)[["_index"]]
genes <- as.character(h5read(f, paste0(vg, "/", vidx)))
sym <- tryCatch({ x <- h5read(f, paste0(vg, "/feature_name")); if (is.list(x)) as.character(x$categories)[as.integer(x$codes) + 1L] else as.character(x) }, error = function(e) rep(NA_character_, n_genes))
indptr <- as.numeric(h5read(f, paste0(xg, "/indptr"), bit64conversion = "double"))
tab <- sort(table(donor), decreasing = TRUE)
cat("cells per donor: median", median(tab), "top", head(as.integer(tab), n_donors), "\n")
for (k in seq_len(n_donors)) {
  d <- names(tab)[k]; rows <- which(donor == d)
  runs <- split(rows, cumsum(c(1L, diff(rows) != 1L)))
  parts <- lapply(runs, function(r) {
    lo <- indptr[r[1]] + 1; n <- indptr[r[length(r)] + 1] - indptr[r[1]]
    x <- as.numeric(h5read(f, paste0(xg, "/data"), start = lo, count = n))
    gi <- as.integer(h5read(f, paste0(xg, "/indices"), start = lo, count = n))
    ci <- rep.int(seq_along(r), diff(indptr[r[1]:(r[length(r)] + 1)]))
    sparseMatrix(i = ci, j = gi + 1L, x = x, dims = c(length(r), n_genes))
  })
  X <- do.call(rbind, parts)
  stopifnot(all(X@x == round(X@x)))
  keep <- colSums(X) > 0
  X <- X[, keep]; colnames(X) <- genes[keep]; rownames(X) <- paste0(d, "_", seq_len(nrow(X)))
  res <- list(counts = as(X, "CsparseMatrix"), cell_type = ctype[unlist(runs)], donor = d, symbol = sym[keep])
  saveRDS(res, file.path(out, sprintf("donor%d.rds", k)))
  cat(sprintf("\ndonor %d (%s): %d cells in %d runs, %d genes, median UMI %.0f\n", k, d, nrow(X), length(runs), ncol(X), median(rowSums(X))))
  print(sort(table(res$cell_type), decreasing = TRUE))
}

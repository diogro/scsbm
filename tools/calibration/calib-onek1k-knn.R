# The schist pipeline (lib-knn.R) on naive CD4 T cells of one donor, the set
# that the matched-noise divisive test (calib-onek1k.R) calls one cluster in
# every donor, and on negative binomial noise matched to those cells.
#
# Usage: Rscript tools/calibration/calib-onek1k-knn.R <donor dir> [out.csv] [cores]
# <donor dir> holds donor*.rds from extract-onek1k-donors.R. Needs
# rgraphtool >= 0.9.0, Matrix and igraph (Leiden).
#
# Per donor: up to 600 naive CD4 T cells (the same cells as calib-onek1k.R)
# and their 1000 genes with the most counts. Fitted to:
#   data      the cells' counts;
#   shuffled  the data's neighbour graph with edges shuffled, degrees kept
#             (the schist paper's control);
#   noise     NULL_KNN replicates of counts with the cells' library sizes,
#             gene means and per-gene NB dispersions but no cell structure
#             (nb_null_params() in lib-divisive.R), through the same
#             pipeline.
# If the neighbour-graph SBM finds as many blocks in matched noise as in the
# data, its blocks in the data are not evidence of cell structure.

suppressMessages({
  library(rgraphtool)
  library(Matrix)
})
stopifnot(packageVersion("rgraphtool") >= "0.9.0")
if (!requireNamespace("igraph", quietly = TRUE)) stop("igraph is needed for Leiden")
options(width = 200)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: calib-onek1k-knn.R <donor dir> [out.csv] [cores]")
donor_dir <- args[1L]
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-divisive.R"))   # nb_null_params(), simulate_null()
source(file.path(.here, "lib-knn.R"))

N_GENES <- 1000L
MAX_ONE <- 600L
NULL_KNN <- 3L
TYPE <- "naive thymus-derived CD4-positive, alpha-beta T cell"

files <- sort(list.files(donor_dir, pattern = "^donor[0-9]+\\.rds$", full.names = TRUE))
if (!length(files)) stop("no donor*.rds in ", donor_dir)
jobs <- merge(data.frame(f = seq_along(files)),
              data.frame(input = c("data", paste0("noise", seq_len(NULL_KNN)))))
jobs <- jobs[order(jobs$f, jobs$input), ]
rownames(jobs) <- NULL

# The naive CD4 T set of calib-onek1k.R: same seed (its job index), cells and
# genes.
load_set <- function(f) {
  d <- readRDS(files[f])
  set.seed((f - 1L) * 6L + 2L)
  w <- which(d$cell_type == TYPE)
  pick <- if (length(w) > MAX_ONE) sample(w, MAX_ONE) else w
  X <- d$counts[pick, , drop = FALSE]
  genes <- order(colSums(X), decreasing = TRUE)[seq_len(N_GENES)]
  X <- X[, genes]
  list(X = X[rowSums(X) > 0, , drop = FALSE], donor = d$donor, symbol = d$symbol[genes])
}

# Genes most different between the two largest blocks (see calib-onek1k.R).
split_genes <- function(X, labels, symbol, n = 5L) {
  big <- as.integer(names(sort(table(labels), decreasing = TRUE))[1:2])
  N <- X / rowSums(X) * median(rowSums(X))
  m1 <- colMeans(N[labels == big[1], , drop = FALSE])
  m2 <- colMeans(N[labels == big[2], , drop = FALSE])
  lfc <- log2((m1 + 0.05) / (m2 + 0.05))
  lfc[pmax(m1, m2) < 0.1] <- 0
  o <- order(abs(lfc), decreasing = TRUE)[seq_len(n)]
  paste0(symbol[o], ifelse(lfc[o] > 0, "+", "-"), collapse = " ")
}

levels_B <- function(m) {
  B <- vapply(m, function(b) length(unique(b)), integer(1))
  B[seq_len(which(B == 1L)[1L] %|na|% length(B))]
}
`%|na|%` <- function(a, b) if (is.na(a)) b else a

run_job <- function(i) {
  j <- jobs[i, ]
  s <- load_set(j$f)
  X <- s$X
  if (j$input != "data") {
    set.seed(5000L + i)
    X <- simulate_null(nb_null_params(X))
  }
  set.seed(100L + i)
  g <- knn_from_counts(X)
  t0 <- proc.time()[["elapsed"]]
  m <- fit_knn_sbm(g)
  B <- levels_B(m)
  sec <- proc.time()[["elapsed"]] - t0
  leiden <- fit_leiden(g)[[1L]]
  shuffled <- if (j$input == "data") levels_B(fit_knn_sbm(shuffle_graph(g)))[1L] else NA_integer_
  # coarsest level with more than one block
  top <- m[[max(which(B > 1L), 1L)]]
  data.frame(
    donor = s$donor, input = j$input, cells = nrow(X),
    sbm_levels = paste(B, collapse = "-"), sbm_fine = B[1L],
    sbm_top_sizes = paste(sort(table(top), decreasing = TRUE), collapse = "/"),
    leiden = length(unique(leiden)), shuffled = shuffled,
    top_genes = if (j$input == "data" && length(unique(top)) > 1L) split_genes(X, top, s$symbol) else "",
    sec = round(sec, 1)
  )
}

t_start <- proc.time()[["elapsed"]]
res_list <- if (cores > 1L) {
  parallel::mclapply(seq_len(nrow(jobs)), run_job, mc.cores = cores, mc.preschedule = FALSE)
} else {
  lapply(seq_len(nrow(jobs)), run_job)
}
failed <- vapply(res_list, inherits, logical(1), what = "try-error")
if (any(failed)) {
  stop("jobs failed: ", paste(which(failed), collapse = ", "), "\n",
       paste(unique(unlist(res_list[failed])), collapse = "\n"))
}
res <- do.call(rbind, res_list)
if (!is.na(out_file)) utils::write.csv(res, out_file, row.names = FALSE)

cat(sprintf("Naive CD4 T, %d donors, %d genes, %d matched-noise replicates, %.0f s\n\n",
            length(files), N_GENES, NULL_KNN, proc.time()[["elapsed"]] - t_start))
print(res[, c("donor", "input", "cells", "sbm_levels", "sbm_top_sizes", "leiden", "shuffled", "sec")],
      row.names = FALSE)
cat("\nGenes separating the two largest blocks at the coarsest level (data):\n")
print(res[res$top_genes != "", c("donor", "top_genes")], row.names = FALSE, right = FALSE)

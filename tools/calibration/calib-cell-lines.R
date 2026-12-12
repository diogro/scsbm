# cluster_cells() on cell lines, where the truth does not come from
# clustering: pure lines (one cluster expected), mixtures of two lines, and
# a mixture of five.
#
# Usage: Rscript tools/calibration/calib-cell-lines.R <data dir> [out.csv] [cores] [cells]
# Needs scsbm, rgraphtool >= 0.10.0, Matrix and SingleCellExperiment.
# <data dir> holds
#   10x/<set>/filtered_matrices_mex/hg19/{matrix.mtx,genes.tsv,barcodes.tsv}
#     for <set> in 293t, jurkat, jurkat_293t_50_50, jurkat_293t_99_1: the
#     10x Genomics v1 datasets "293T Cells", "Jurkat Cells" and the 50%:50%
#     and 99%:1% Jurkat:293T mixtures (Cell Ranger 1.1.0, CC BY 4.0),
#     https://cf.10xgenomics.com/samples/cell-exp/1.1.0/<set>/<set>_filtered_gene_bc_matrices.tar.gz
#     (the 50:50 set is named jurkat:293t_50:50 there).
#   mixology/sincell_with_class_5cl.RData: five lung cancer lines on 10x
#     (Tian et al. 2019), from the data folder of
#     https://github.com/LuyiTian/sc_mixology
#
# Truth. 293T is a female line and Jurkat a male T-cell line: in the pure
# sets XIST is seen in 99% of 293T cells and no Jurkat cell, and CD3D/E/G in
# every Jurkat cell and one 293T cell. In the mixtures a cell is 293T if
# XIST holds more than 90% of its XIST + CD3 counts, Jurkat if less than
# 10%, and otherwise unlabelled (doublets and ambient RNA); ARI is over the
# labelled cells. The five lines are labelled by genotype (demuxlet), and
# only its singlets are used.
#
# Each set is subsampled to `cells` cells (default 1000) and keeps its
# N_GENES genes with the most counts. Fitted: the nested bipartite SBM
# without a null, and cluster_cells() with the matched-noise test and with
# count splitting. A pure line is not pure noise: cycling cells differ, and
# any programme shared by many genes is structure to the test.

suppressMessages({
  library(rgraphtool)
  library(scsbm)
  library(Matrix)
})
options(width = 250)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: calib-cell-lines.R <data dir> [out.csv] [cores] [cells]")
data_dir <- args[1L]
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
n_cells <- if (length(args) >= 4L) as.integer(args[4L]) else 1000L
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))        # ari(), rare_f1(), fit_nested_gpa()
source(file.path(.here, "lib-cell-lines.R")) # read_10x(), read_5cl()

N_GENES <- 1000L
SETS <- c("293t", "jurkat", "jurkat_293t_50_50", "jurkat_293t_99_1", "5cl")

top_markers <- function(fit, n = 4L) {
  if (!nrow(fit$cluster_markers)) return("")
  m <- scsbm::cluster_markers(fit, n = n, by = "lfc")
  paste(vapply(split(m, m$cluster), function(d) sprintf("[%d] %s", d$n_cells[1L],
                                                        paste(d$gene, collapse = " ")), ""),
        collapse = "  ")
}

run_job <- function(i) {
  set <- SETS[i]
  d <- if (set == "5cl") read_5cl(data_dir) else read_10x(data_dir, set)
  set.seed(100L + i)
  pick <- if (ncol(d$counts) > n_cells) sort(sample(ncol(d$counts), n_cells)) else seq_len(ncol(d$counts))
  x <- d$counts[, pick]
  truth <- d$truth[pick]
  x <- x[order(Matrix::rowSums(x), decreasing = TRUE)[seq_len(N_GENES)], ]
  lab <- !is.na(truth)
  mixed <- length(unique(truth[lab])) > 1L
  rare <- names(which.min(table(truth[lab])))

  timed <- function(expr) {
    t0 <- proc.time()[["elapsed"]]
    v <- expr
    list(v = v, sec = proc.time()[["elapsed"]] - t0)
  }
  row <- function(method, cl, sec, fit = NULL) {
    data.frame(
      set = set, cells = ncol(x), unlabelled = sum(!lab), median_umi = stats::median(Matrix::colSums(x)),
      method = method, clusters = length(setdiff(unique(cl), 0L)),
      sizes = paste(sort(table(cl[cl > 0L]), decreasing = TRUE), collapse = "/"),
      outliers = sum(cl == 0L),
      ari = if (mixed) ari(cl[lab], truth[lab]) else NA_real_,
      rare_f1 = if (mixed) rare_f1(cl[lab], truth[lab] == rare) else NA_real_,
      root_gain = if (is.null(fit)) NA_real_ else fit$tree$gain[1L],
      root_threshold = if (is.null(fit)) NA_real_ else fit$tree$threshold[1L],
      sec = round(sec), markers = if (is.null(fit)) "" else top_markers(fit))
  }
  nested <- timed(fit_nested_gpa(Matrix::t(x)))
  null <- timed(scsbm::cluster_cells(x, genes = seq_len(nrow(x)), cores = 1L))
  split <- timed(scsbm::cluster_cells(x, genes = seq_len(nrow(x)), test = "split", cores = 1L))
  rbind(row("nested", nested$v, nested$sec),
        row("null", unname(null$v$cluster), null$sec, null$v),
        row("split", unname(split$v$cluster), split$sec, split$v))
}

t_start <- proc.time()[["elapsed"]]
res_list <- if (cores > 1L) {
  parallel::mclapply(seq_along(SETS), run_job, mc.cores = cores, mc.preschedule = FALSE)
} else {
  lapply(seq_along(SETS), run_job)
}
failed <- vapply(res_list, inherits, logical(1), what = "try-error")
if (any(failed)) {
  stop("jobs failed: ", paste(SETS[failed], collapse = ", "), "\n",
       paste(unique(unlist(res_list[failed])), collapse = "\n"))
}
res <- do.call(rbind, res_list)
if (!is.na(out_file)) utils::write.csv(res, out_file, row.names = FALSE)

cat(sprintf("Cell lines, up to %d cells and %d genes per set, %.0f s\n\n", n_cells, N_GENES,
            proc.time()[["elapsed"]] - t_start))
print(res[, c("set", "cells", "unlabelled", "median_umi", "method", "clusters", "sizes", "outliers",
              "ari", "rare_f1", "root_gain", "root_threshold", "sec")], row.names = FALSE, digits = 3)
cat("\nGenes with the largest log ratio in each cluster against the other cells:\n")
mk <- res[res$markers != "", c("set", "method", "markers")]
print(mk, row.names = FALSE, right = FALSE)

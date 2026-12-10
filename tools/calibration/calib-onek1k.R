# The matched-noise divisive test (lib-divisive.R) on real counts: cells of
# one annotated type from one donor, and mixtures of annotated types from one
# donor, from OneK1K (Yazar et al. 2022, CELLxGENE release).
#
# Usage: Rscript tools/calibration/calib-onek1k.R <donor dir> [out.csv] [cores]
# <donor dir> holds donor*.rds from extract-onek1k-donors.R. Needs
# rgraphtool >= 0.9.0 and Matrix.
#
# Sets, per donor:
#   one type   each of four large types (CM CD4 T, naive CD4 T, NK, naive B)
#              with at least MIN_SET cells, up to MAX_ONE of them. Not pure
#              noise: annotated types hold subtypes and cell states. A
#              calibrated test may split them, but the splits should be few
#              and follow interpretable genes, where the nested fit without a
#              null over-splits.
#   lineages   naive B, NK, naive CD4 T and EM CD8 T, up to MAX_MIX each.
#   CD4 states naive and central memory CD4 T, up to 2 * MAX_MIX each.
# Each set keeps the N_GENES genes with the most counts in it. The labels are
# CELLxGENE annotations, not ground truth.

suppressMessages({
  library(rgraphtool)
  library(Matrix)
})
stopifnot(packageVersion("rgraphtool") >= "0.9.0")
options(width = 200)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: calib-onek1k.R <donor dir> [out.csv] [cores]")
donor_dir <- args[1L]
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))       # ari()
source(file.path(.here, "lib-divisive.R"))

N_GENES <- 1000L
MIN_SET <- 150L
MAX_ONE <- 600L
MAX_MIX <- 150L

TYPES <- c(
  cd4_cm = "central memory CD4-positive, alpha-beta T cell",
  cd4_naive = "naive thymus-derived CD4-positive, alpha-beta T cell",
  nk = "natural killer cell",
  b_naive = "naive B cell",
  cd8_em = "effector memory CD8-positive, alpha-beta T cell"
)
SETS <- list(
  cd4_cm = "cd4_cm", cd4_naive = "cd4_naive", nk = "nk", b_naive = "b_naive",
  lineages = c("b_naive", "nk", "cd4_naive", "cd8_em"),
  cd4_states = c("cd4_naive", "cd4_cm")
)

files <- sort(list.files(donor_dir, pattern = "^donor[0-9]+\\.rds$", full.names = TRUE))
if (!length(files)) stop("no donor*.rds in ", donor_dir)
jobs <- merge(data.frame(file = files), data.frame(set = names(SETS)))
jobs <- jobs[order(jobs$file, match(jobs$set, names(SETS))), ]
rownames(jobs) <- NULL

# Genes most different between the two largest clusters (log2 ratio of
# normalised means, among genes with mean >= 0.1), as "SYMBOL+" / "SYMBOL-".
split_genes <- function(X, labels, symbol, n = 5L) {
  big <- as.integer(names(sort(table(labels), decreasing = TRUE))[1:2])
  N <- X / rowSums(X) * median(rowSums(X))
  m1 <- colMeans(N[labels == big[1], , drop = FALSE])
  m2 <- colMeans(N[labels == big[2], , drop = FALSE])
  ok <- pmax(m1, m2) >= 0.1
  lfc <- log2((m1 + 0.05) / (m2 + 0.05))
  lfc[!ok] <- 0
  o <- order(abs(lfc), decreasing = TRUE)[seq_len(n)]
  paste0(symbol[o], ifelse(lfc[o] > 0, "+", "-"), collapse = " ")
}

run_job <- function(i) {
  j <- jobs[i, ]
  d <- readRDS(j$file)
  types <- TYPES[SETS[[j$set]]]
  cap <- if (length(types) == 1L) MAX_ONE else if (j$set == "cd4_states") 2L * MAX_MIX else MAX_MIX
  set.seed(i)
  pick <- unlist(lapply(types, function(t) {
    w <- which(d$cell_type == t)
    if (length(w) > cap) sample(w, cap) else w
  }))
  if (length(types) == 1L && length(pick) < MIN_SET) return(NULL)
  X <- d$counts[pick, , drop = FALSE]
  genes <- order(colSums(X), decreasing = TRUE)[seq_len(N_GENES)]
  X <- X[, genes]
  X <- X[rowSums(X) > 0, , drop = FALSE]
  type <- match(d$cell_type[pick][rowSums(d$counts[pick, genes]) > 0], types)
  sym <- d$symbol[genes]

  t0 <- proc.time()[["elapsed"]]
  nested <- fit_nested_gpa(X)
  t1 <- proc.time()[["elapsed"]]
  dv <- divisive(X, "pooled")
  t2 <- proc.time()[["elapsed"]]
  mixed <- length(types) > 1L
  data.frame(
    donor = d$donor, set = j$set, cells = nrow(X), types = length(types),
    median_umi = stats::median(rowSums(X)),
    nested_clusters = length(unique(nested)),
    nested_ari = if (mixed) ari(nested, type) else NA_real_,
    null_clusters = length(setdiff(unique(dv$labels), 0L)),
    null_sizes = paste(sort(table(dv$labels[dv$labels > 0L]), decreasing = TRUE), collapse = "/"),
    outliers = sum(dv$labels == 0L),
    null_ari = if (mixed) ari(dv$labels, type) else NA_real_,
    root_gain_over_threshold = round(dv$tests$gain[1L] - dv$tests$threshold[1L]),
    tests = nrow(dv$tests),
    split_genes = if (length(setdiff(unique(dv$labels), 0L)) > 1L) split_genes(X[dv$labels > 0L, ], dv$labels[dv$labels > 0L], sym) else "",
    nested_sec = round(t1 - t0), null_sec = round(t2 - t1)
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

cat(sprintf("OneK1K, %d donors, %d genes per set, %d null replicates per test, alpha %.2f, %.0f s\n\n",
            length(files), N_GENES, NULL_REPS, ALPHA, proc.time()[["elapsed"]] - t_start))
print(res[, c("donor", "set", "cells", "median_umi", "nested_clusters", "nested_ari",
              "null_clusters", "null_sizes", "outliers", "null_ari", "root_gain_over_threshold",
              "tests", "nested_sec", "null_sec")], row.names = FALSE)
cat("\nGenes separating the two largest clusters of the null fit:\n")
sp <- res[res$split_genes != "", c("donor", "set", "split_genes")]
print(sp, row.names = FALSE, right = FALSE)

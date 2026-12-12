# Are the divisions that cluster_cells() makes inside one annotated cell type
# strata of cell quality? In calib-onek1k.R most first divisions of one-type
# sets set ribosomal genes against MALAT1 and mitochondrial genes.
#
# Usage: Rscript tools/calibration/calib-onek1k-quality.R <donor dir> [out.csv] [cores]
# <donor dir> holds donor*.rds from extract-onek1k-donors.R. Needs scsbm,
# rgraphtool >= 0.10.0 and Matrix.
#
# Per donor and annotated type (up to MAX_ONE cells), two fits:
#   all     the N_GENES genes with the most counts;
#   no_q    the N_GENES genes with the most counts among genes that are not
#           quality genes (mitochondrial, ribosomal protein, MALAT1, NEAT1).
# Check 1: the two parts of the first division of the `all` fit are compared
#   on per-cell quality measures computed from every gene: total UMI, genes
#   detected, and the fractions of counts that are mitochondrial, ribosomal
#   and MALAT1. Reported as the median in each part (larger part first) and
#   the AUC, the chance that a cell of the larger part exceeds one of the
#   smaller (0.5 = no difference). Also the share of the division's score
#   (scsbm::division_markers()) carried by quality genes, next to their
#   share of the counts, which is what a division unrelated to them gives.
# Check 2: clusters found by `no_q`, and its ARI with `all`.

suppressMessages({
  library(rgraphtool)
  library(scsbm)
  library(Matrix)
})
options(width = 250)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: calib-onek1k-quality.R <donor dir> [out.csv] [cores]")
donor_dir <- args[1L]
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))       # ari(), cluster_all_genes()

N_GENES <- 1000L
MIN_SET <- 150L
MAX_ONE <- 600L
TYPES <- c(
  cd4_cm = "central memory CD4-positive, alpha-beta T cell",
  cd4_naive = "naive thymus-derived CD4-positive, alpha-beta T cell",
  nk = "natural killer cell",
  b_naive = "naive B cell"
)
is_mito <- function(s) grepl("^MT-", s)
is_ribo <- function(s) grepl("^RP[SL][0-9]|^RPLP[0-9]|^RPSA$", s)
is_quality <- function(s) is_mito(s) | is_ribo(s) | s %in% c("MALAT1", "NEAT1")

files <- sort(list.files(donor_dir, pattern = "^donor[0-9]+\\.rds$", full.names = TRUE))
if (!length(files)) stop("no donor*.rds in ", donor_dir)
jobs <- merge(data.frame(file = files), data.frame(set = names(TYPES)))
jobs <- jobs[order(jobs$file, match(jobs$set, names(TYPES))), ]
rownames(jobs) <- NULL

auc <- function(a, b) {
  r <- rank(c(a, b))
  (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b))
}

# The child of the root that each cell descends from (NA if the root was not
# divided).
root_part <- function(fit) {
  tree <- fit$tree
  node <- unname(fit$node)
  if (!tree$divided[1L]) return(rep(NA_integer_, length(node)))
  repeat {
    up <- tree$parent[node]
    move <- !is.na(up) & up != 1L
    if (!any(move)) break
    node[move] <- up[move]
  }
  node
}

fit_top <- function(X, keep) {
  genes <- order(colSums(X) * keep, decreasing = TRUE)[seq_len(N_GENES)]
  Xs <- X[, genes]
  ok <- rowSums(Xs) > 0
  fit <- cluster_all_genes(Xs[ok, ])
  cl <- rep(0L, nrow(X))
  cl[ok] <- unname(fit$cluster)
  part <- rep(NA_integer_, nrow(X))
  part[ok] <- root_part(fit)
  list(fit = fit, cluster = cl, part = part)
}

run_job <- function(i) {
  j <- jobs[i, ]
  d <- readRDS(j$file)
  sym <- as.character(d$symbol)
  w <- which(d$cell_type == TYPES[[j$set]])
  set.seed(i)
  if (length(w) > MAX_ONE) w <- sample(w, MAX_ONE)
  if (length(w) < MIN_SET) return(NULL)
  X <- d$counts[w, , drop = FALSE]
  colnames(X) <- make.unique(sym)
  lib <- rowSums(X)
  q <- data.frame(umi = lib, genes = rowSums(X > 0),
                  mito = rowSums(X[, is_mito(sym)]) / lib,
                  ribo = rowSums(X[, is_ribo(sym)]) / lib,
                  malat1 = as.numeric(X[, "MALAT1"]) / lib)

  all <- fit_top(X, rep(TRUE, ncol(X)))
  no_q <- fit_top(X, !is_quality(sym))
  n_cl <- function(f) length(setdiff(unique(f$cluster), 0L))
  out <- data.frame(donor = d$donor, set = j$set, cells = nrow(X),
                    all_clusters = n_cl(all), noq_clusters = n_cl(no_q),
                    ari_all_noq = ari(all$cluster, no_q$cluster),
                    quality_genes = sum(is_quality(all$fit$genes)))
  m <- all$fit$markers
  out$divisions <- length(unique(m$node))
  share <- vapply(split(m, m$node), function(e) sum(e$score[is_quality(e$gene)]) / sum(e$score),
                  numeric(1))
  out$divisions_quality <- sum(share > 0.5)
  out$count_share <- sum(X[, all$fit$genes[is_quality(all$fit$genes)]]) / sum(X[, all$fit$genes])
  out$root_score_share <- if (length(share)) share[["1"]] else NA_real_
  parts <- names(sort(table(all$part), decreasing = TRUE))
  big <- !is.na(all$part) & all$part == parts[1L]
  small <- !is.na(all$part) & all$part != parts[1L]
  out$parts <- if (length(parts)) paste(sum(big), sum(small), sep = "/") else ""
  for (v in names(q)) {
    has <- length(parts) > 1L && sum(small) >= 5L
    out[[paste0(v, "_big")]] <- if (has) stats::median(q[[v]][big]) else NA_real_
    out[[paste0(v, "_small")]] <- if (has) stats::median(q[[v]][small]) else NA_real_
    out[[paste0(v, "_auc")]] <- if (has) auc(q[[v]][big], q[[v]][small]) else NA_real_
  }
  out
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

cat(sprintf("OneK1K, %d donors, %d genes per fit, %.0f s\n\n", length(files), N_GENES,
            proc.time()[["elapsed"]] - t_start))
cat("Check 2: clusters with and without quality genes\n")
print(res[, c("donor", "set", "cells", "all_clusters", "noq_clusters", "ari_all_noq",
              "quality_genes", "divisions", "divisions_quality")], row.names = FALSE, digits = 2)
cat("\nCheck 1: the two parts of the first division (larger/smaller part)\n")
r1 <- res[res$parts != "", ]
fmt <- function(v, d) sprintf(paste0("%.", d, "f/%.", d, "f (%.2f)"), r1[[paste0(v, "_big")]],
                              r1[[paste0(v, "_small")]], r1[[paste0(v, "_auc")]])
print(data.frame(donor = r1$donor, set = r1$set, parts = r1$parts,
                 count_share = round(r1$count_share, 2), score_share = round(r1$root_score_share, 2),
                 umi = fmt("umi", 0), genes = fmt("genes", 0), mito = fmt("mito", 3),
                 ribo = fmt("ribo", 3), malat1 = fmt("malat1", 3)), row.names = FALSE)

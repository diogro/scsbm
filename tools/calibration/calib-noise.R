# Noise and overdispersion calibration of the cell-grouping methods.
#
# Usage: Rscript tools/calibration/calib-noise.R [reps] [out.csv] [cores]
# Needs rgraphtool >= 0.9.0 and Matrix; igraph for the Leiden baseline.
#
# Simulated UMI counts, cells x genes. Library sizes and gene means vary in
# every scenario. Counts are Poisson (size = Inf) or negative binomial with
# NB size `size` for every gene and cell (smaller is more overdispersed; UMI
# data within a cell type is often in the range 10-100).
#   noise:   one cell type. Every method should find one cell block. The
#            question is whether overdispersion within a type creates blocks.
#   planted: six types (30, 25, 20, 13, 10 and 2% of cells), each with its
#            own 25 marker genes raised by exp(lfc), NB size 30 or 10.
#
# Methods (all fitted by rgraphtool):
#   knn_sbm   log-normalised counts -> 20 PCs -> knn_graph(k = 15) -> nested
#             SBM (degree-corrected), best of 3 starts.
#   knn_leiden  Leiden (modularity, resolution 1) on the same graph: the
#             baseline the schist paper used.
#   knn_shuffled  (noise only) the nested SBM on the neighbour graph with its
#             edges shuffled and degrees kept: the schist paper's control.
#   bip_yl    nested bipartite SBM on the counts (weight_mode = "count"),
#             Yen & Larremore edge prior, best of 3 starts.
#   bip_gpa   the same with edge_prior = "unipartite" (graph-tool's
#             BlockState(pclabel = type), the hSBM of Gerlach et al. 2018).
#
# Reported per fit: cell blocks per hierarchy level (finest first), the
# finest number of cell blocks, the best ARI over levels and its number of
# blocks, and the best F1 of any block for the rare (2%) type.

suppressMessages({
  library(rgraphtool)
  library(Matrix)
})
stopifnot(packageVersion("rgraphtool") >= "0.9.0")
has_igraph <- requireNamespace("igraph", quietly = TRUE)
if (!has_igraph) warning("igraph is not installed: the knn_leiden baseline is skipped")
options(width = 200)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 3L
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
rgraphtool_set_num_threads(1L)

N_PCS <- 20L
K_NN <- 15L
STARTS <- 3L

# ---------------------------------------------------------------------------
# Simulation and metrics

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))

# memberships: list of cell label vectors, finest level first.
summarise_fit <- function(memberships, type, rare) {
  B <- vapply(memberships, function(b) length(unique(b)), integer(1))
  keep <- seq_len(which(B == 1L)[1L] %|na|% length(B))
  memberships <- memberships[keep]
  B <- B[keep]
  planted <- length(unique(type)) > 1L
  aris <- if (planted) vapply(memberships, ari, numeric(1), b = type) else rep(NA_real_, length(B))
  best <- if (planted) which.max(aris) else NA_integer_
  data.frame(
    B_levels = paste(B, collapse = "-"),
    B_fine = B[1L],
    best_ari = if (planted) aris[best] else NA_real_,
    B_at_best = if (planted) B[best] else NA_integer_,
    rare_f1 = if (planted) max(vapply(memberships, rare_f1, numeric(1),
                                      is_rare = type == rare)) else NA_real_
  )
}
`%|na|%` <- function(a, b) if (is.na(a)) b else a

# ---------------------------------------------------------------------------
# Methods

knn_from_counts <- function(X) {
  lib <- rowSums(X)
  Y <- log1p(as.matrix(X) / lib * 1e4)
  Y <- Y[, apply(Y, 2, stats::var) > 0, drop = FALSE]
  pcs <- stats::prcomp(Y, center = TRUE, scale. = TRUE, rank. = N_PCS)$x
  knn_graph(pcs, k = K_NN)
}

fit_knn_sbm <- function(g) {
  best <- NULL
  best_dl <- Inf
  for (s in seq_len(STARTS)) {
    st <- minimize_nested_blockmodel_dl(g)
    dl <- nested_description_length(st)
    if (dl < best_dl) {
      best <- st
      best_dl <- dl
    }
  }
  depth <- length(nested_levels(best))
  lapply(seq_len(depth) - 1L, function(l) nested_project(best, l))
}

shuffle_graph <- function(g) {
  e <- graph_edges(g)
  stubs <- sample(c(e[, 1L], e[, 2L]))
  half <- length(stubs) / 2
  gs <- graph_create(graph_num_vertices(g), directed = FALSE)
  graph_add_edges(gs, cbind(stubs[seq_len(half)], stubs[half + seq_len(half)]))
  gs
}

fit_leiden <- function(g) {
  ig <- as_igraph(g, include_properties = FALSE)
  cl <- igraph::cluster_leiden(ig, objective_function = "modularity",
                               resolution = 1, n_iterations = -1)
  list(as.integer(igraph::membership(cl)))
}

fit_bipartite <- function(X, edge_prior) {
  st <- minimize_nested_bipartite_blockmodel_dl(
    X, weight_mode = "count", edge_prior = edge_prior, nruns = STARTS,
    dim_labels = c("cell", "gene"))
  lapply(seq_along(st$levels), function(l) bipartite_membership(st, level = l)[[1L]])
}

# ---------------------------------------------------------------------------
# Design

SIZES <- c(Inf, 100, 30, 10, 3)
PLANTED_SIZES <- c(30, 10)
LFCS <- c(0.5, 1, 2)
PROPS_PLANTED <- c(0.30, 0.25, 0.20, 0.13, 0.10, 0.02)

design <- rbind(
  data.frame(scenario = "noise", size = SIZES, lfc = 0),
  merge(data.frame(scenario = "planted", size = PLANTED_SIZES), data.frame(lfc = LFCS))
)
jobs <- merge(design, data.frame(rep = seq_len(reps)))
jobs <- jobs[order(jobs$scenario, -jobs$size, jobs$lfc, jobs$rep), ]
rownames(jobs) <- NULL

run_job <- function(i) {
  j <- jobs[i, ]
  set.seed(1000L * j$rep + i)
  props <- if (j$scenario == "noise") 1 else PROPS_PLANTED
  sim <- simulate_counts(props, j$lfc, j$size)
  rare <- if (j$scenario == "noise") NA_integer_ else length(PROPS_PLANTED)
  timed <- function(method, expr) {
    t0 <- proc.time()[["elapsed"]]
    mem <- expr
    out <- summarise_fit(mem, sim$type, rare)
    cbind(j, method = method, out, sec = proc.time()[["elapsed"]] - t0)
  }
  g <- knn_from_counts(sim$X)
  res <- list(timed("knn_sbm", fit_knn_sbm(g)))
  if (j$scenario == "noise") {
    res[[length(res) + 1L]] <- timed("knn_shuffled", fit_knn_sbm(shuffle_graph(g)))
  }
  if (has_igraph) res[[length(res) + 1L]] <- timed("knn_leiden", fit_leiden(g))
  res[[length(res) + 1L]] <- timed("bip_yl", fit_bipartite(sim$X, "bipartite"))
  res[[length(res) + 1L]] <- timed("bip_gpa", fit_bipartite(sim$X, "unipartite"))
  do.call(rbind, res)
}

t_start <- proc.time()[["elapsed"]]
res_list <- if (cores > 1L) {
  parallel::mclapply(seq_len(nrow(jobs)), run_job, mc.cores = cores,
                     mc.preschedule = FALSE)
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

# ---------------------------------------------------------------------------
# Summary

cat(sprintf("%d cells x %d genes, %d reps, %.0f s\n\n", N_CELLS, N_GENES, reps,
            proc.time()[["elapsed"]] - t_start))

noise <- res[res$scenario == "noise", ]
cat("Noise (one cell type): cell blocks at the finest level\n")
tab_n <- do.call(rbind, lapply(split(noise, list(noise$method, noise$size), drop = TRUE),
  function(d) data.frame(method = d$method[1], size = d$size[1],
                         one_block = sprintf("%d/%d", sum(d$B_fine == 1L), nrow(d)),
                         B_fine = paste(d$B_fine, collapse = ","),
                         hierarchy_rep1 = d$B_levels[1],
                         sec = round(mean(d$sec), 1))))
tab_n <- tab_n[order(tab_n$method, -tab_n$size), ]
rownames(tab_n) <- NULL
print(tab_n)

pl <- res[res$scenario == "planted", ]
cat("\nPlanted (6 types, rare type 2%)\n")
tab_p <- do.call(rbind, lapply(split(pl, list(pl$method, pl$size, pl$lfc), drop = TRUE),
  function(d) data.frame(method = d$method[1], size = d$size[1], lfc = d$lfc[1],
                         best_ari = round(mean(d$best_ari), 3),
                         B_at_best = paste(d$B_at_best, collapse = ","),
                         B_fine = paste(d$B_fine, collapse = ","),
                         rare_f1 = round(mean(d$rare_f1), 3),
                         sec = round(mean(d$sec), 1))))
tab_p <- tab_p[order(tab_p$method, -tab_p$size, tab_p$lfc), ]
rownames(tab_p) <- NULL
print(tab_p)

# Matched-noise null for the bipartite count model: divisive clustering in
# which every split must beat negative binomial noise matched to the cells
# being split.
#
# Usage: Rscript tools/calibration/calib-matched-null.R [reps] [out.csv] [cores] [methods]
# Needs scsbm, rgraphtool >= 0.10.0 and Matrix. Same simulated data as
# calib-noise.R (lib-sim.R): 1000 cells x 500 genes, pure noise at NB size
# Inf, 100, 30, 10, 3, and six planted types at NB size 30 and 10.
#
# Why: the nested bipartite SBM finds one block on Poisson noise but splits a
# single cell type once counts are overdispersed (calib-noise.R), because a
# Poisson-like block model reads extra-Poisson variance as structure.
#
# Procedure (divisive, top down). At a node (a set of cells):
#   1. Statistic: the description-length gain of the best two-block cell
#      partition over one cell block, both fitted by the flat bipartite SBM
#      (edge_prior = "unipartite", gene blocks free).
#   2. Null: counts with no cell structure but the node's own library sizes,
#      gene means and per-gene NB dispersions. The same two fits are run on
#      each null replicate, so the null replays the selection of the split.
#      Dispersions are moment estimates pooled over the node's cells as one
#      type: correct under the null, conservative when there is structure.
#      (Estimating them within the halves of the observed split instead was
#      no better in a first run.)
#   3. Split when the two-block fit is shorter than the one-block fit and
#      the gain is significant
#      against a gamma distribution fitted to NULL_REPS null gains, at level
#      ALPHA * (n - 1) / (N - 1) for a node of n of the N cells (the
#      family-wise correction of sc-SHC). Recurse into both halves; nodes
#      with fewer than min_cells cells are not tested, and halves with fewer
#      than min_size cells are set aside as outliers (label 0).
# The leaves are the clusters. This is the structure of sc-SHC (Grabski,
# Street & Irizarry 2023) with the SBM description length as the statistic.
#
# The procedure is scsbm::cluster_cells(), called on every gene with its
# default settings (cluster_all_genes() in lib-sim.R), so the installed
# scsbm is what is calibrated.
#
# Reported per dataset: clusters found, ARI with the planted types, F1 of the
# best cluster for the rare (2%) type, number of tests, and for comparison
# the nested bipartite SBM without a null (bip_gpa in calib-noise.R).

suppressMessages({
  library(rgraphtool)
  library(scsbm)
  library(Matrix)
})
stopifnot(packageVersion("rgraphtool") >= "0.10.0")
options(width = 200)

args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 3L
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
# methods: nested (no null), null (matched noise), split (count splitting)
methods <- if (length(args) >= 4L) strsplit(args[4L], ",")[[1L]] else c("nested", "null")
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))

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

score <- function(labels, type, rare, method, sec, n_tests = NA_integer_) {
  planted <- length(unique(type)) > 1L
  data.frame(method = method, clusters = length(setdiff(unique(labels), 0L)),
             ari = if (planted) ari(labels, type) else NA_real_,
             rare_f1 = if (planted) rare_f1(labels, type == rare) else NA_real_,
             n_tests = n_tests, sec = sec)
}

run_job <- function(i) {
  j <- jobs[i, ]
  set.seed(1000L * j$rep + i)
  props <- if (j$scenario == "noise") 1 else PROPS_PLANTED
  sim <- simulate_counts(props, j$lfc, j$size)
  rare <- if (j$scenario == "noise") NA_integer_ else length(PROPS_PLANTED)

  timed <- function(expr) {
    t0 <- proc.time()[["elapsed"]]
    v <- expr
    list(v = v, sec = proc.time()[["elapsed"]] - t0)
  }
  out <- list()
  if ("nested" %in% methods) {
    r <- timed(fit_nested_gpa(sim$X))
    out$nested <- cbind(j, score(r$v, sim$type, rare, "bip_gpa", r$sec),
                        root_gain = NA_real_, root_threshold = NA_real_)
  }
  for (m in intersect(c("null", "split"), methods)) {
    r <- timed(cluster_all_genes(sim$X, m))
    fit <- r$v
    out[[m]] <- cbind(j, score(unname(fit$cluster), sim$type, rare, paste0("bip_gpa_", m), r$sec,
                               sum(fit$tree$tested)),
                      root_gain = fit$tree$gain[1L], root_threshold = fit$tree$threshold[1L])
  }
  do.call(rbind, out)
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

cat(sprintf("%d cells x %d genes, %d reps, %d null replicates per test, alpha %.2f, %.0f s\n\n",
            N_CELLS, N_GENES, reps, NULL_REPS, ALPHA, proc.time()[["elapsed"]] - t_start))

noise <- res[res$scenario == "noise", ]
cat("Noise (one cell type): clusters found\n")
tab_n <- do.call(rbind, lapply(split(noise, list(noise$method, noise$size), drop = TRUE),
  function(d) data.frame(method = d$method[1], size = d$size[1],
                         one_cluster = sprintf("%d/%d", sum(d$clusters == 1L), nrow(d)),
                         clusters = paste(d$clusters, collapse = ","),
                         root_gain_over_threshold = if (all(is.na(d$root_gain))) "" else
                           paste(round(d$root_gain - d$root_threshold), collapse = ","),
                         sec = round(mean(d$sec), 1))))
tab_n <- tab_n[order(tab_n$method, -tab_n$size), ]
rownames(tab_n) <- NULL
print(tab_n)

pl <- res[res$scenario == "planted", ]
cat("\nPlanted (6 types, rare type 2%)\n")
tab_p <- do.call(rbind, lapply(split(pl, list(pl$method, pl$size, pl$lfc), drop = TRUE),
  function(d) data.frame(method = d$method[1], size = d$size[1], lfc = d$lfc[1],
                         ari = round(mean(d$ari), 3),
                         clusters = paste(d$clusters, collapse = ","),
                         rare_f1 = round(mean(d$rare_f1), 3),
                         tests = round(mean(d$n_tests), 1),
                         sec = round(mean(d$sec), 1))))
tab_p <- tab_p[order(tab_p$method, -tab_p$size, tab_p$lfc), ]
rownames(tab_p) <- NULL
print(tab_p)

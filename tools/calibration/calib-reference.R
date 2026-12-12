# The two ways cluster_cells() handles many cells, on cell-line mixtures
# with known truth: every cell clustered, with the workers shared by the
# nodes of the tree (`cores`), against a random reference clustered and
# every other cell assigned to its clusters (`reference`).
#
# Usage: Rscript tools/calibration/calib-reference.R <data dir> [out.csv] [cores] [reference] [draws]
# Data and truth as in calib-cell-lines.R, all cells of each set:
#   5cl                five lung cancer lines, 3,822 singlets
#   jurkat_293t_50_50  two lines in equal parts
#   jurkat_293t_99_1   293T is about 1% of the cells: a reference of 1,000
#                      holds about 10 of them, the limit of the method
#
# For each set: one fit of every cell, then `draws` fits with a reference
# of `reference` cells (default 1000, 3 draws). Reported for the cells with
# a label: ARI of all cells, of the reference cells and of the assigned
# cells; the F1 of the rarest line; the share of reference cells whose
# likelihood prefers another cluster (margin < 0); and the time.

suppressMessages({
  library(rgraphtool)
  library(scsbm)
  library(Matrix)
})
options(width = 250)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) stop("usage: calib-reference.R <data dir> [out.csv] [cores] [reference] [draws]")
data_dir <- args[1L]
out_file <- if (length(args) >= 2L) args[2L] else NA_character_
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
n_ref <- if (length(args) >= 4L) as.integer(args[4L]) else 1000L
draws <- if (length(args) >= 5L) as.integer(args[5L]) else 3L
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))        # ari(), rare_f1()
source(file.path(.here, "lib-cell-lines.R")) # read_10x(), read_5cl()

SETS <- c("5cl", "jurkat_293t_50_50", "jurkat_293t_99_1")

res <- list()
for (set in SETS) {
  d <- if (set == "5cl") read_5cl(data_dir) else read_10x(data_dir, set)
  lab <- !is.na(d$truth)
  rare <- names(which.min(table(d$truth[lab])))
  row <- function(method, fit, sec) {
    cl <- unname(fit$cluster)
    ref <- unname(fit$reference)
    part <- function(keep) if (any(keep)) ari(cl[keep], d$truth[keep]) else NA_real_
    data.frame(
      set = set, cells = ncol(d$counts), rare = sprintf("%s (%d)", rare, sum(d$truth[lab] == rare)),
      method = method, clustered = sum(ref), clusters = max(cl),
      sizes = paste(sort(table(cl[cl > 0L]), decreasing = TRUE), collapse = "/"),
      outliers = sum(cl == 0L), ari = part(lab), ari_reference = part(lab & ref),
      ari_assigned = part(lab & !ref), rare_f1 = rare_f1(cl[lab], d$truth[lab] == rare),
      rare_in_reference = sum(d$truth[lab & ref] == rare),
      margin_negative = mean(fit$margin[ref] < 0, na.rm = TRUE), sec = round(sec))
  }
  cat(set, "\n")
  set.seed(1)
  t0 <- proc.time()[["elapsed"]]
  full <- scsbm::cluster_cells(d$counts, cores = cores)
  res[[length(res) + 1L]] <- row("all cells", full, proc.time()[["elapsed"]] - t0)
  print(res[[length(res)]][, -(1:3)], row.names = FALSE, digits = 3)
  for (r in seq_len(draws)) {
    set.seed(10L + r)
    t0 <- proc.time()[["elapsed"]]
    fit <- scsbm::cluster_cells(d$counts, reference = n_ref, cores = cores)
    res[[length(res) + 1L]] <- row(sprintf("reference %d", r), fit, proc.time()[["elapsed"]] - t0)
    print(res[[length(res)]][, -(1:3)], row.names = FALSE, digits = 3)
  }
}
res <- do.call(rbind, res)
if (!is.na(out_file)) utils::write.csv(res, out_file, row.names = FALSE)
cat(sprintf("\nAll cells against a reference of %d, %d cores\n\n", n_ref, cores))
print(res, row.names = FALSE, digits = 3)

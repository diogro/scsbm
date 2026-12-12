# scsbm::cluster_cells() against sc-SHC (Grabski, Street & Irizarry 2023),
# which makes the same promise: clusters that noise does not give.
#
# Usage: Rscript tools/calibration/calib-scshc.R [reps] [out prefix] [cores] [parts] [seeds]
#                                                [cell-line dir] [donor dir]
#   reps       datasets per simulated setting (default 3)
#   out prefix writes <prefix>-sim.csv, <prefix>-cross.csv, <prefix>-real.csv
#   parts      comma list of sim, cross, real (default sim,cross)
#   seeds      runs of each method on each dataset (default 5)
#   cell-line dir, donor dir   as in calib-cell-lines.R and calib-onek1k.R,
#              "" to leave one out. Needed for the part real.
# Needs scsbm, rgraphtool >= 0.10.0, Matrix and scSHC (lib-scshc.R).
#
# Rules, fixed before the first run (ROADMAP.md, phase 1):
#   1. Each method runs at its defaults, alpha 0.05 for both. Nothing is
#      tuned on these data.
#   2. On real data, where the defaults select different genes (scsbm the
#      1000 with the most counts, sc-SHC 2500 by deviance), sc-SHC is also
#      run on scsbm's genes. The simulated sets have 500 genes and both
#      methods use them all.
#   3. Same cells, one process per fit, `seeds` runs per dataset.
#   4. Everything fitted is printed and written, per dataset.
#
# Part sim: the whole methods on simulated counts (lib-sim.R, 1000 cells x
# 500 genes).
#   noise       one type, NB size Inf to 3: noise under scsbm's null model.
#   scshc_null  a draw from sc-SHC's null fitted to NB noise of size 10:
#               noise under sc-SHC's null model.
#   continuum   one type whose genes move along 2 continuous factors
#               (simulate_factors()): no types, but covariation between
#               genes that an independent-gene null does not have.
#   planted     six types (30 to 2%), NB size 30 and 10, lfc 0.5 to 2.
# Reported: clusters, ARI, F1 of the rare type, seconds, and the ARI between
# runs of one method on one dataset (stability).
#
# Part cross: which piece does the work. One test of all the cells with
# each statistic (SBM gain, sc-SHC's Ward linkage) against each null (NB
# with independent genes, sc-SHC's Poisson log-normal), on the same noise
# replicates (root_tests() in lib-scshc.R). Fraction of datasets divided:
# the level on the noise sets, the power on two planted types.
#
# Part real: cell lines and OneK1K sets, and noise made from real cells by
# permuting each gene within strata of library size
# (permute_within_strata()), which follows neither method's null model.
#
# Not measured here: peak memory (R's own count misses rgraphtool's C++
# memory) and times beyond 1000 cells.

suppressMessages({
  library(rgraphtool)
  library(scsbm)
  library(Matrix)
})
stopifnot(packageVersion("rgraphtool") >= "0.10.0")
options(width = 220)

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i && nzchar(args[i])) args[i] else default
reps <- as.integer(arg(1L, 3L))
out_prefix <- arg(2L, NA_character_)
cores <- as.integer(arg(3L, 1L))
parts <- strsplit(arg(4L, "sim,cross"), ",")[[1L]]
seeds <- as.integer(arg(5L, 5L))
line_dir <- arg(6L, NA_character_)
donor_dir <- arg(7L, NA_character_)
rgraphtool_set_num_threads(1L)

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(.here, "lib-sim.R"))
source(file.path(.here, "lib-scshc.R"))
source(file.path(.here, "lib-cell-lines.R"))
need_scshc()

CROSS_REPS <- 10L
PROPS_PLANTED <- c(0.30, 0.25, 0.20, 0.13, 0.10, 0.02)

run_all <- function(n, fun) {
  res <- if (cores > 1L) {
    parallel::mclapply(seq_len(n), fun, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(n), fun)
  }
  failed <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(failed)) {
    stop("tasks failed: ", paste(which(failed), collapse = ", "), "\n",
         paste(unique(unlist(res[failed])), collapse = "\n"))
  }
  res
}

timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  v <- expr
  list(v = v, sec = proc.time()[["elapsed"]] - t0)
}

# Clusters, ARI and rare-type F1 of labels against the truth (NA = unknown,
# one true class = no ARI). Label 0 is scsbm's outliers.
score <- function(labels, truth) {
  known <- !is.na(truth)
  mixed <- length(unique(truth[known])) > 1L
  rare <- if (mixed) names(which.min(table(truth[known]))) else NA
  data.frame(clusters = length(setdiff(unique(labels), 0L)), outliers = sum(labels == 0L),
             ari = if (mixed) ari(labels[known], truth[known]) else NA_real_,
             rare_f1 = if (mixed) rare_f1(labels[known], truth[known] == rare) else NA_real_)
}

# Mean ARI between the runs (seeds) of each method on each dataset.
stability <- function(rows, labels, by) {
  key <- do.call(paste, c(rows[by], sep = "\r"))
  out <- rows[!duplicated(key), by, drop = FALSE]
  out$runs <- NA_integer_
  out$ari_between_runs <- NA_real_
  out$clusters <- ""
  for (k in seq_len(nrow(out))) {
    w <- which(key == key[!duplicated(key)][k])
    out$runs[k] <- length(w)
    out$clusters[k] <- paste(rows$clusters[w], collapse = ",")
    if (length(w) > 1L) {
      pr <- utils::combn(w, 2L)
      out$ari_between_runs[k] <- mean(apply(pr, 2L, function(p) ari(labels[[p[1L]]], labels[[p[2L]]])))
    }
  }
  out
}

write_part <- function(d, part) {
  if (!is.na(out_prefix)) utils::write.csv(d, sprintf("%s-%s.csv", out_prefix, part), row.names = FALSE)
}

# One row per group of `by` (whose columns may hold NA), in order of first
# appearance.
agg <- function(d, by, fun) {
  key <- do.call(paste, c(d[by], sep = "\r"))
  out <- do.call(rbind, lapply(unique(key), function(k) {
    g <- d[key == k, , drop = FALSE]
    cbind(g[1L, by, drop = FALSE], fun(g))
  }))
  rownames(out) <- NULL
  out
}

t_start <- proc.time()[["elapsed"]]
cat(sprintf("scsbm %s, scSHC %s, rgraphtool %s, alpha %.2f\n\n", packageVersion("scsbm"),
            packageVersion("scSHC"), packageVersion("rgraphtool"), ALPHA))

# ---------------------------------------------------------------------------
# Simulated data, shared by the parts sim and cross

make_data <- function(j, seed) {
  set.seed(seed)
  switch(j$scenario,
    noise = simulate_counts(1, 0, j$size),
    scshc_null = {
      sim <- simulate_counts(1, 0, j$size)
      G <- as_gxc(sim$X)
      S <- scshc_null_draw(G, scshc_null_fit(G))
      list(X = S, type = rep(1L, nrow(S)))
    },
    continuum = simulate_factors(2L, j$sd, j$size),
    planted = simulate_counts(PROPS_PLANTED, j$lfc, j$size),
    two = simulate_counts(c(1 - j$minor, j$minor), j$lfc, j$size))
}

settings <- function(...) {
  d <- do.call(rbind, lapply(list(...), function(s) {
    s <- as.data.frame(s)
    for (nm in setdiff(c("size", "lfc", "sd", "minor"), names(s))) s[[nm]] <- NA_real_
    s[c("scenario", "size", "lfc", "sd", "minor")]
  }))
  d$setting <- seq_len(nrow(d))
  d
}
PAR <- c("setting", "scenario", "size", "lfc", "sd", "minor")

# ---------------------------------------------------------------------------
# Part sim

if ("sim" %in% parts) {
  design <- settings(
    list(scenario = "noise", size = c(Inf, 100, 30, 10, 3)),
    list(scenario = "scshc_null", size = 10),
    list(scenario = "continuum", size = 30, sd = c(0.3, 0.6)),
    merge(data.frame(scenario = "planted", size = c(30, 10)), data.frame(lfc = c(0.5, 1, 2))))
  jobs <- merge(merge(design, data.frame(rep = seq_len(reps))),
                merge(data.frame(method = c("scsbm", "scshc")), data.frame(seed = seq_len(seeds))))
  jobs <- jobs[order(jobs$setting, jobs$rep, jobs$method, jobs$seed), ]
  res <- run_all(nrow(jobs), function(i) {
    j <- jobs[i, ]
    sim <- make_data(j, 1000L * j$setting + j$rep)
    set.seed(7919L * i + j$seed)
    r <- timed(if (j$method == "scsbm") unname(cluster_all_genes(sim$X)$cluster) else
      run_scshc(as_gxc(sim$X), alpha = ALPHA))
    list(row = cbind(j, cells = nrow(sim$X), score(r$v, sim$type), sec = r$sec), labels = r$v)
  })
  rows <- do.call(rbind, lapply(res, `[[`, "row"))
  write_part(rows, "sim")
  stab <- stability(rows, lapply(res, `[[`, "labels"), c(PAR, "rep", "method"))

  cat(sprintf("Part sim: %d cells x %d genes, %d datasets per setting, %d runs each\n\n",
              N_CELLS, N_GENES, reps, seeds))
  cat("One cluster expected (noise, scshc_null) or no types (continuum): runs with one cluster,\n",
      "and clusters found in every run\n", sep = "")
  one <- rows[rows$scenario != "planted", ]
  print(agg(one, c(PAR[-1L], "method"), function(g) data.frame(
    one_cluster = sprintf("%d/%d", sum(g$clusters == 1L), nrow(g)),
    clusters = paste(g$clusters, collapse = ","), sec = round(mean(g$sec), 1))), row.names = FALSE)
  cat("\nPlanted types (6, the rare one 2%)\n")
  pl <- rows[rows$scenario == "planted", ]
  print(agg(pl, c("size", "lfc", "method"), function(g) data.frame(
    ari = round(mean(g$ari), 3), ari_min = round(min(g$ari), 3), rare_f1 = round(mean(g$rare_f1), 3),
    clusters = paste(g$clusters, collapse = ","), sec = round(mean(g$sec), 1))), row.names = FALSE)
  cat("\nARI between runs of one method on one dataset (mean and lowest over datasets)\n")
  print(agg(stab, c(PAR[-1L], "method"), function(g) data.frame(
    ari_between_runs = round(mean(g$ari_between_runs), 3),
    lowest = round(min(g$ari_between_runs), 3))), row.names = FALSE)
  cat("\n")
}

# ---------------------------------------------------------------------------
# Part cross

if ("cross" %in% parts) {
  design <- settings(
    list(scenario = "noise", size = c(Inf, 30, 10, 3)),
    list(scenario = "scshc_null", size = 10),
    list(scenario = "continuum", size = 30, sd = c(0.3, 0.6)),
    merge(merge(data.frame(scenario = "two", size = 30), data.frame(minor = c(0.5, 0.05))),
          data.frame(lfc = c(0.25, 0.5, 1))))
  jobs <- merge(design, data.frame(rep = seq_len(reps)))
  jobs <- jobs[order(jobs$setting, jobs$rep), ]
  res <- run_all(nrow(jobs), function(i) {
    j <- jobs[i, ]
    sim <- make_data(j, 500000L + 1000L * j$setting + j$rep)
    set.seed(104729L + i)
    r <- timed(root_tests(sim$X, reps = CROSS_REPS, alpha = ALPHA))
    cbind(j, r$v, sec = r$sec, row.names = NULL)
  })
  rows <- do.call(rbind, res)
  write_part(rows, "cross")
  cat(sprintf(paste0("Part cross: one test of all the cells, %d datasets per setting, %d noise ",
                     "replicates per null.\nDatasets divided, by statistic and null ",
                     "(nb: scsbm's, pln: sc-SHC's). The first three scenarios have no types.\n"),
              reps, CROSS_REPS))
  tab <- agg(rows, c(PAR[-1L], "statistic", "null"), function(g) data.frame(
    divided = sprintf("%d/%d", sum(g$divided), nrow(g))))
  cell <- paste(tab$statistic, tab$null, sep = "_")
  key <- do.call(paste, c(tab[PAR[-1L]], sep = "\r"))
  wide <- tab[!duplicated(key), PAR[-1L]]
  for (cl in unique(cell)) wide[[cl]] <- tab$divided[cell == cl][match(unique(key), key[cell == cl])]
  print(wide, row.names = FALSE)
  cat("\n")
}

# ---------------------------------------------------------------------------
# Part real

if ("real" %in% parts) {
  if (is.na(line_dir) && is.na(donor_dir)) stop("the part real needs a cell-line dir or a donor dir")
  N_TOP <- 1000L
  MAX_CELLS <- 1000L
  TYPES <- c(
    cd4_cm = "central memory CD4-positive, alpha-beta T cell",
    cd4_naive = "naive thymus-derived CD4-positive, alpha-beta T cell",
    nk = "natural killer cell", b_naive = "naive B cell",
    cd8_em = "effector memory CD8-positive, alpha-beta T cell")
  ONEK1K <- list(cd4_cm = "cd4_cm", cd4_naive = "cd4_naive", nk = "nk", b_naive = "b_naive",
                 lineages = c("b_naive", "nk", "cd4_naive", "cd8_em"),
                 cd4_states = c("cd4_naive", "cd4_cm"))
  sets <- data.frame(source = character(), set = character(), file = character())
  if (!is.na(line_dir)) {
    sets <- rbind(sets, data.frame(source = "lines", file = line_dir,
      set = c("293t", "jurkat", "jurkat_293t_50_50", "jurkat_293t_99_1", "5cl", "293t_permuted")))
  }
  if (!is.na(donor_dir)) {
    files <- sort(list.files(donor_dir, pattern = "^donor[0-9]+\\.rds$", full.names = TRUE))
    if (!length(files)) stop("no donor*.rds in ", donor_dir)
    sets <- rbind(sets, merge(data.frame(source = "onek1k", file = files),
                              data.frame(set = c(names(ONEK1K), "cd4_naive_permuted"))))
  }
  sets$id <- seq_len(nrow(sets))

  # Cells x genes (every gene with counts) and the truth of each cell. The
  # sets are those of calib-cell-lines.R and calib-onek1k.R, with their
  # caps on cells. A permuted set is noise made from the cells of a
  # one-type set, on its N_TOP genes with the most counts.
  read_set <- function(s) {
    set.seed(s$id)
    base <- sub("_permuted$", "", s$set)
    if (s$source == "lines") {
      d <- if (base == "5cl") read_5cl(s$file) else read_10x(s$file, base)
      pick <- if (ncol(d$counts) > MAX_CELLS) sort(sample(ncol(d$counts), MAX_CELLS)) else
        seq_len(ncol(d$counts))
      X <- Matrix::t(d$counts[, pick])
      truth <- d$truth[pick]
    } else {
      d <- readRDS(s$file)
      types <- TYPES[ONEK1K[[base]]]
      cap <- if (length(types) == 1L) 600L else if (base == "cd4_states") 300L else 150L
      pick <- unlist(lapply(types, function(t) {
        w <- which(d$cell_type == t)
        if (length(w) > cap) sample(w, cap) else w
      }))
      if (length(pick) < 150L) return(NULL)
      X <- d$counts[pick, , drop = FALSE]
      colnames(X) <- make.unique(as.character(d$symbol))
      rownames(X) <- paste0("c", seq_along(pick))
      truth <- as.character(d$cell_type[pick])
    }
    X <- X[, Matrix::colSums(X) > 0, drop = FALSE]
    if (base != s$set) {
      top <- order(Matrix::colSums(X), decreasing = TRUE)[seq_len(N_TOP)]
      X <- permute_within_strata(X[, top])
      truth <- rep("noise", nrow(X))
    }
    keep <- Matrix::rowSums(X) > 0
    list(X = X[keep, , drop = FALSE], truth = truth[keep])
  }

  # scsbm at its defaults (the N_TOP genes with the most counts), sc-SHC at
  # its defaults (2500 genes by deviance), and sc-SHC on scsbm's genes.
  jobs <- merge(merge(sets, data.frame(method = c("scsbm", "scshc", "scshc_same_genes"))),
                data.frame(seed = seq_len(seeds)))
  jobs <- jobs[order(jobs$id, jobs$method, jobs$seed), ]
  res <- run_all(nrow(jobs), function(i) {
    j <- jobs[i, ]
    d <- read_set(j)
    if (is.null(d)) return(NULL)
    top <- order(Matrix::colSums(d$X), decreasing = TRUE)[seq_len(min(N_TOP, ncol(d$X)))]
    set.seed(15485863L + 31L * i + j$seed)
    r <- timed(switch(j$method,
      scsbm = unname(scsbm::cluster_cells(Matrix::t(d$X), n_genes = N_TOP, alpha = ALPHA,
                                          cores = 1L)$cluster),
      scshc = run_scshc(as_gxc(d$X), alpha = ALPHA),
      scshc_same_genes = run_scshc(as_gxc(d$X[, top]), alpha = ALPHA, num_features = N_TOP)))
    list(row = cbind(j[c("id", "source", "set", "method", "seed")], donor = basename(j$file),
                     cells = nrow(d$X), genes = ncol(d$X), score(r$v, d$truth), sec = r$sec),
         labels = r$v)
  })
  res <- res[!vapply(res, is.null, logical(1))]
  rows <- do.call(rbind, lapply(res, `[[`, "row"))
  write_part(rows, "real")
  labels <- lapply(res, `[[`, "labels")
  stab <- stability(rows, labels, c("id", "source", "donor", "set", "method"))

  cat(sprintf("Part real: %d runs per set. ARI is against the cell line (lines) or the annotation (onek1k)\n",
              seeds))
  tab <- agg(rows, c("id", "source", "donor", "set", "method"), function(g) data.frame(
    cells = g$cells[1L], clusters = paste(g$clusters, collapse = ","),
    ari = if (all(is.na(g$ari))) NA_real_ else round(mean(g$ari), 3),
    rare_f1 = if (all(is.na(g$rare_f1))) NA_real_ else round(mean(g$rare_f1), 3),
    sec = round(mean(g$sec))))
  tab$ari_between_runs <- round(stab$ari_between_runs[match(
    paste(tab$id, tab$method), paste(stab$id, stab$method))], 3)
  print(tab[order(tab$id, tab$method), -1L], row.names = FALSE)

  # Do the two methods cut the same cells? ARI between scsbm and sc-SHC
  # (same genes), first run of each.
  first <- rows$seed == 1L
  cat("\nARI between the methods' clusters (first run of each; sc-SHC on scsbm's genes)\n")
  ids <- unique(rows$id)
  print(do.call(rbind, lapply(ids, function(k) {
    a <- which(first & rows$id == k & rows$method == "scsbm")
    b <- which(first & rows$id == k & rows$method == "scshc_same_genes")
    data.frame(source = rows$source[a], donor = rows$donor[a], set = rows$set[a],
               ari_between_methods = round(ari(labels[[a]], labels[[b]]), 3))
  })), row.names = FALSE)
  cat("\n")
}

cat(sprintf("%.0f s on %d cores\n", proc.time()[["elapsed"]] - t_start, cores))

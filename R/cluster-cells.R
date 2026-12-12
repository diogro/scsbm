#' Cluster cells by splits that beat matched noise
#'
#' Groups cells by fitting stochastic block models to the cell-by-gene count
#' matrix, read as a bipartite multigraph, and accepting only structure that
#' is stronger than the noise of the counts themselves.
#'
#' The cells are divided top down. At each node (a set of cells) the best
#' division into two cell blocks is found with a flat bipartite SBM
#' (`rgraphtool::minimize_bipartite_blockmodel_dl()` with
#' `edge_prior = "unipartite"`, gene blocks free), and its
#' description-length gain over one cell block is tested:
#'
#' - `test = "null"` (default) simulates `null_reps` count matrices with the
#'   node's library sizes, gene means and per-gene negative binomial
#'   dispersions but no cell structure, finds the best division of each in
#'   the same way, and fits a gamma distribution to their gains. The node is
#'   divided when its own gain is positive and significant.
#' - `test = "split"` uses count splitting (Neufeld et al. 2024): the counts
#'   are thinned into two independent halves, the division is found on one
#'   half and tested on the other against permutations of its cell labels.
#'   Nothing is simulated or refitted, so it is several times faster, but it
#'   finds fewer of the weaker cell types.
#'
#' A node of `n` of the `N` cells is tested at level
#' `alpha * (n - 1) / (N - 1)`, which controls the chance of any false
#' division in the tree (Grabski, Street and Irizarry 2023). Divisions go on
#' until none is accepted, and the leaves of the tree are the clusters. A
#' part of an accepted division with fewer than `min_size` cells is not a
#' cluster: its cells are set aside as outliers (cluster `0`).
#'
#' A plain nested SBM of the counts is a Poisson model: it finds one block
#' in Poisson noise but divides a single cell type once counts are
#' overdispersed, as real counts are. The matched noise carries that
#' overdispersion. It treats genes as independent given library size, so a
#' programme shared by many genes counts as structure, whether it marks a
#' cell type, a cell state, or cell quality.
#'
#' @section Large datasets:
#' A test fits the flat SBM about 130 times, and every level of the tree
#' visits every cell, so the time grows with the number of cells times the
#' depth of the tree. There are two ways to handle many cells.
#'
#' - More workers (`cores`). Nothing else changes: every cell takes part in
#'   every test.
#' - A reference (`reference`). Only the reference cells are clustered, and
#'   every other cell is given the cluster under which its counts are most
#'   likely ([assign_cells()]). The time then depends on the size of the
#'   reference, plus one pass over the other cells. A cell type must have
#'   enough cells in the reference to be found (a type of 1% of the cells
#'   has about 50 in a reference of 5,000); the cells of a type that is not
#'   found are assigned to the clusters of other types. Cells drawn at
#'   random know nothing of the structure, so the tests keep their level.
#'
#' @param x Counts with genes in rows and cells in columns: a matrix, a
#'   sparse `Matrix`, a `SingleCellExperiment` or `SummarizedExperiment`
#'   (assay `assay`), or a Seurat object (layer `assay` of the default
#'   assay). Counts must be raw: non-negative integers, not normalised.
#' @param genes Genes to use: `NULL` for the `n_genes` genes with the most
#'   counts, or a vector of row names or indices.
#' @param n_genes Number of genes kept when `genes` is `NULL`.
#' @param test `"null"` for matched noise or `"split"` for count splitting.
#' @param alpha Family-wise level over the tree.
#' @param null_reps Noise replicates per test (`test = "null"`).
#' @param n_perm Label permutations per test (`test = "split"`).
#' @param min_cells Nodes with fewer cells are not tested.
#' @param min_size Parts of a division with fewer cells are outliers.
#' @param max_depth Maximum depth of the tree.
#' @param starts Random starts of each two-block fit. Warm starts (cells
#'   divided on the first principal component, and at the median of each of
#'   the most expressed genes) are always added.
#' @param reference Cells to cluster when not all of them: a number of cells
#'   to draw at random, or cell names, indices or a logical vector. The
#'   other cells are assigned to the clusters found (see Large datasets).
#'   `NULL` clusters every cell.
#' @param cores Worker processes (forked, so one on Windows); `NULL` uses
#'   `getOption("rgraphtool.cores", 1)`. The nodes of a tree level, their
#'   noise replicates and the fits of each share them. Results do not depend
#'   on `cores`.
#' @param assay Name of the assay or layer holding the counts.
#' @param verbose Print one line per test.
#'
#' @return An object of class `scsbm_clusters`, a list with
#' - `cluster`: integer cluster of each cell, named by cell; `0` marks
#'   outliers. Cluster numbers are arbitrary.
#' - `node`: the tree node each cell ended in.
#' - `tree`: one row per node with its parent, depth, number of clustered
#'   cells, and
#'   for tested nodes the gain (nats), threshold, p-value, level and whether
#'   it was divided.
#' - `markers`: one row per gene and accepted division, with the gene's
#'   block in the division's fit and how it differs between the two parts
#'   (`child_1`, `child_2`): counts per 10,000 (`rate_1`, `rate_2`),
#'   fraction of cells with a count (`detected_1`, `detected_2`), `auc` (the
#'   chance that a cell of part 1 has more of the gene than a cell of part
#'   2), `lfc` (log2, part 1 over part 2), `dispersion` (the gene's variance
#'   over its Poisson variance, within the parts) and `score`. Read it with
#'   [division_markers()] and [gene_blocks()].
#' - `cluster_markers`: the same statistics for each cluster (part 1)
#'   against all other clustered cells (part 2), when there is more than one
#'   cluster.
#'   Read it with [cluster_markers()].
#' - `reference`: whether each cell was clustered (`TRUE`) or assigned to a
#'   cluster afterwards.
#' - `margin`: per cell, the log-likelihood (nats) of its cluster minus that
#'   of the best other cluster, as in [assign_cells()]. For a clustered cell
#'   it is negative when the counts of the cell alone would put it elsewhere.
#'   `NA` with one cluster and for outliers.
#' - `profiles`: what [assign_cells()] needs of the clusters: their shares of
#'   counts per gene, the dispersion of each gene and the cluster sizes.
#' - `genes`: the genes used.
#' - `settings`: the arguments.
#'
#' @references
#' Grabski IN, Street K, Irizarry RA (2023). Significance analysis for
#' clustering with single-cell RNA-sequencing data. Nature Methods 20,
#' 1196-1202.
#'
#' Neufeld A, Gao LL, Popp J, Battle A, Witten D (2024). Inference after
#' latent variable estimation for single-cell RNA sequencing data.
#' Biostatistics 25, 270-287.
#'
#' Gerlach M, Peixoto TP, Altmann EG (2018). A network approach to topic
#' models. Science Advances 4, eaaq1360.
#'
#' @examples
#' set.seed(1)
#' # two cell types, 40 genes, 10 of them three times higher in type 2
#' type <- rep(1:2, each = 60)
#' mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 120))
#' mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
#' x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 120,
#'             dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))
#' fit <- cluster_cells(x, null_reps = 5, starts = 2)
#' fit
#' table(fit$cluster, type)
#' @export
cluster_cells <- function(x, genes = NULL, n_genes = 1000L,
                          test = c("null", "split"), alpha = 0.05,
                          null_reps = 10L, n_perm = 50L, min_cells = 10L,
                          min_size = 5L, max_depth = 10L, starts = 4L,
                          reference = NULL, cores = NULL, assay = "counts",
                          verbose = FALSE) {
  test <- match.arg(test)
  .check_count_arg(alpha, "alpha", lower = 0, upper = 1, integer = FALSE)
  .check_count_arg(null_reps, "null_reps", lower = 3)
  .check_count_arg(n_perm, "n_perm", lower = 10)
  .check_count_arg(min_cells, "min_cells", lower = 4)
  .check_count_arg(min_size, "min_size", lower = 1)
  .check_count_arg(max_depth, "max_depth", lower = 1)
  .check_count_arg(starts, "starts", lower = 1)
  .check_count_arg(n_genes, "n_genes", lower = 2)
  cores <- .resolve_cores(cores)

  counts <- .extract_counts(x, assay)
  sel <- .select_genes(counts, genes, n_genes)
  gene_names <- if (is.null(rownames(counts))) sel else rownames(counts)[sel]
  counts <- counts[sel, , drop = FALSE]
  N <- ncol(counts)
  cell_names <- colnames(counts)
  empty <- Matrix::colSums(counts) == 0
  if (any(empty)) {
    warning(sum(empty), " cells have no counts in the genes used and are set aside as outliers",
            call. = FALSE)
  }
  if (sum(!empty) < min_cells) stop("fewer than min_cells cells have counts", call. = FALSE)
  ref <- .reference_cells(reference, cell_names, empty, min_cells)

  # the cells that are clustered, as rows
  X <- .as_dgc(Matrix::t(counts[, ref, drop = FALSE]))
  dimnames(X) <- NULL
  n_ref <- nrow(X)
  opts <- list(test = test, null_reps = as.integer(null_reps), n_perm = as.integer(n_perm),
               starts = as.integer(starts), min_cells = as.integer(min_cells))
  new_row <- function(id, parent, depth, n) {
    data.frame(node = id, parent = parent, depth = depth, n_cells = n, tested = FALSE,
               gain = NA_real_, threshold = NA_real_, p = NA_real_, alpha = NA_real_,
               divided = FALSE, cluster = NA_integer_)
  }
  cluster_ref <- integer(n_ref)
  node_ref <- integer(n_ref)
  nodes <- list(new_row(1L, NA_integer_, 0L, n_ref))
  markers <- list()
  next_cluster <- 0L

  # The tree is grown one level at a time, so that every node of a level
  # (and every noise replicate of every node) can share the workers.
  open <- list(list(id = 1L, idx = seq_len(n_ref)))
  depth <- 0L
  while (length(open)) {
    sizes <- vapply(open, function(o) length(o$idx), integer(1))
    testable <- which(sizes >= min_cells & depth < max_depth)
    mats <- lapply(open[testable], function(o) {
      Xn <- X[o$idx, , drop = FALSE]
      g <- which(Matrix::colSums(Xn) > 0)
      list(X = Xn[, g, drop = FALSE], genes = g)
    })
    level <- alpha * (sizes[testable] - 1) / (n_ref - 1)
    res <- if (length(testable)) .test_nodes(lapply(mats, `[[`, "X"), level, opts, cores)
    nxt <- list()
    for (i in seq_along(open)) {
      o <- open[[i]]
      id <- o$id
      j <- match(i, testable)
      divided <- FALSE
      if (!is.na(j)) {
        t <- res[[j]]
        divided <- t$divided
        nodes[[id]]$tested <- TRUE
        nodes[[id]]$gain <- t$gain
        nodes[[id]]$threshold <- t$threshold
        nodes[[id]]$p <- t$p
        nodes[[id]]$alpha <- level[j]
        nodes[[id]]$divided <- divided
        if (verbose) {
          message(sprintf("node %d: %d cells, gain %.1f, p %.2g (level %.2g)%s", id, sizes[i],
                          t$gain, t$p, level[j], if (divided) ", divided" else ""))
        }
      }
      if (divided) {
        kids <- integer(0)
        for (h in sort(unique(t$cells))) {
          part <- o$idx[t$cells == h]
          kid <- length(nodes) + 1L
          nodes[[kid]] <- new_row(kid, id, depth + 1L, length(part))
          if (length(part) >= min_size) {
            nxt[[length(nxt) + 1L]] <- list(id = kid, idx = part)
          } else {
            nodes[[kid]]$cluster <- 0L
            node_ref[part] <- kid
          }
          kids <- c(kids, kid)
        }
        markers[[length(markers) + 1L]] <- cbind(
          data.frame(node = id, child_1 = kids[1L], child_2 = kids[2L], gene = mats[[j]]$genes),
          t$stats)
      } else {
        next_cluster <- next_cluster + 1L
        nodes[[id]]$cluster <- next_cluster
        cluster_ref[o$idx] <- next_cluster
        node_ref[o$idx] <- id
      }
    }
    open <- nxt
    depth <- depth + 1L
  }
  rm(mats)
  tree <- do.call(rbind, nodes)

  markers <- if (length(markers)) do.call(rbind, markers) else {
    cbind(data.frame(node = integer(0), child_1 = integer(0), child_2 = integer(0),
                     gene = integer(0)),
          .division_stats(X[integer(0), integer(0), drop = FALSE], integer(0), integer(0)))
  }
  markers$gene <- gene_names[markers$gene]
  rownames(markers) <- NULL
  # each cluster against every other clustered cell
  cluster_stats <- if (next_cluster > 1L) {
    do.call(rbind, .run_tasks(next_cluster, function(k) {
      s <- .division_stats(X, ifelse(cluster_ref == k, 1L, 2L), NA)
      s$block <- NULL
      cbind(data.frame(cluster = k, n_cells = sum(cluster_ref == k), gene = gene_names), s)
    }, cores))
  } else {
    s <- .division_stats(X[integer(0), integer(0), drop = FALSE], integer(0), integer(0))
    s$block <- NULL
    cbind(data.frame(cluster = integer(0), n_cells = integer(0), gene = gene_names[0L]), s)
  }

  # every cell against the clusters: the other cells get a cluster, and the
  # clustered ones a margin for the cluster they have
  profiles <- .cluster_profiles(X, cluster_ref)
  own <- rep(NA_integer_, N)
  own[ref] <- cluster_ref
  fitted <- .assign_cells(counts, profiles, cores, own = own)
  cluster <- fitted$cluster
  node_of <- integer(N)
  node_of[ref] <- node_ref
  moved <- !ref & cluster > 0L
  node_of[moved] <- tree$node[match(cluster[moved], tree$cluster)]
  names(cluster) <- names(node_of) <- cell_names

  structure(list(
    cluster = cluster, node = node_of, tree = tree, markers = markers,
    cluster_markers = cluster_stats,
    reference = stats::setNames(ref, cell_names),
    margin = stats::setNames(fitted$margin, cell_names),
    profiles = profiles,
    genes = gene_names,
    settings = list(test = test, alpha = alpha, null_reps = null_reps, n_perm = n_perm,
                    min_cells = min_cells, min_size = min_size, max_depth = max_depth,
                    starts = starts, n_genes = length(sel))
  ), class = "scsbm_clusters")
}

#' @export
print.scsbm_clusters <- function(x, ...) {
  k <- setdiff(sort(unique(x$cluster)), 0L)
  out <- sum(x$cluster == 0L)
  cat(sprintf("scsbm clusters: %d cells, %d genes, %d cluster%s%s\n", length(x$cluster),
              length(x$genes), length(k), if (length(k) == 1L) "" else "s",
              if (out) sprintf(", %d outlier cell%s", out, if (out == 1L) "" else "s") else ""))
  cat(sprintf("  test: %s, alpha %.3g, %d tests, %d divisions\n",
              if (x$settings$test == "null") "matched noise" else "count splitting",
              x$settings$alpha, sum(x$tree$tested), sum(x$tree$divided)))
  if (!is.null(x$reference) && !all(x$reference | x$cluster == 0L)) {
    cat(sprintf("  reference: %d cells clustered, %d assigned to the clusters\n",
                sum(x$reference), sum(!x$reference & x$cluster > 0L)))
  }
  if (length(k)) cat("  sizes:", paste(sort(tabulate(x$cluster[x$cluster > 0L]), decreasing = TRUE),
                                      collapse = " "), "\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Workers

# Worker processes: NULL reads the rgraphtool option. Forks are unavailable
# on Windows; warn once here rather than at every parallel call.
.resolve_cores <- function(cores) {
  if (is.null(cores)) cores <- getOption("rgraphtool.cores", 1L)
  if (!is.numeric(cores) || length(cores) != 1L || is.na(cores) || cores < 1 ||
      cores != floor(cores)) {
    stop("cores must be NULL or a positive integer", call. = FALSE)
  }
  if (cores > 1L && .Platform$OS.type == "windows") {
    warning("cores > 1 needs forked processes, which are unavailable on Windows; ",
            "running on one core", call. = FALSE)
    cores <- 1L
  }
  as.integer(cores)
}

# rgraphtool::parallel_starts(), which gives every task its own seed so that
# results do not depend on `cores`. A single task is run here: sent to
# parallel_starts() with cores > 1 it would run in this process and leave
# rgraphtool's thread count set to 1.
.run_tasks <- function(n, fun, cores) {
  if (n == 1L) return(list(fun(1L)))
  rgraphtool::parallel_starts(n, fun, cores = cores)
}

# Workers each of several tasks running at once may use for its own fits:
# one each, and the spare workers in proportion to the task's size.
.core_budget <- function(weights, cores) {
  n <- length(weights)
  if (n >= cores) return(rep(1L, n))
  1L + as.integer(floor((cores - n) * weights / sum(weights)))
}

# The cells to cluster, as a logical vector over the cells: all with counts,
# `reference` of them drawn at random, or the ones named.
.reference_cells <- function(reference, cell_names, empty, min_cells) {
  N <- length(cell_names)
  if (is.null(reference)) return(!empty)
  if (is.numeric(reference) && length(reference) == 1L) {
    .check_count_arg(reference, "reference", lower = min_cells)
    pool <- which(!empty)
    if (reference >= length(pool)) return(!empty)
    ref <- logical(N)
    ref[sample(pool, reference)] <- TRUE
    return(ref)
  }
  if (is.character(reference)) {
    idx <- match(reference, cell_names)
    if (anyNA(idx)) stop("reference cells not found in x: ",
                         paste(utils::head(reference[is.na(idx)], 5), collapse = ", "), call. = FALSE)
  } else if (is.logical(reference) && length(reference) == N && !anyNA(reference)) {
    idx <- which(reference)
  } else if (is.numeric(reference) && !anyNA(reference) && all(reference >= 1) &&
             all(reference <= N) && all(reference == floor(reference))) {
    idx <- as.integer(reference)
  } else {
    stop("reference must be a number of cells, or cell names, indices or a logical vector",
         call. = FALSE)
  }
  if (anyDuplicated(idx)) stop("reference cells must not repeat", call. = FALSE)
  ref <- logical(N)
  ref[idx] <- TRUE
  ref <- ref & !empty
  if (sum(ref) < min_cells) stop("fewer than min_cells reference cells have counts", call. = FALSE)
  ref
}

# ---------------------------------------------------------------------------
# Input

.check_count_arg <- function(v, name, lower, upper = Inf, integer = TRUE) {
  ok <- is.numeric(v) && length(v) == 1L && !is.na(v) && v >= lower && v <= upper &&
    (!integer || v == floor(v))
  if (integer && !ok) stop(name, " must be an integer of at least ", lower, call. = FALSE)
  if (!integer && (!ok || v == lower || v == upper)) {
    stop(name, " must be between ", lower, " and ", upper, call. = FALSE)
  }
  invisible(TRUE)
}

# Genes x cells counts as a sparse column matrix. Raw counts only: stops on
# negative, missing or non-integer values, and never rounds.
.extract_counts <- function(x, assay = "counts") {
  if (inherits(x, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("SummarizedExperiment is needed to read this object", call. = FALSE)
    }
    if (!assay %in% SummarizedExperiment::assayNames(x)) {
      stop("the object has no assay '", assay, "'", call. = FALSE)
    }
    m <- SummarizedExperiment::assay(x, assay)
    dimnames(m) <- dimnames(x)
  } else if (inherits(x, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("SeuratObject is needed to read this object", call. = FALSE)
    }
    if (!assay %in% SeuratObject::Layers(x)) {
      stop("the object's default assay has no layer '", assay, "'", call. = FALSE)
    }
    m <- SeuratObject::LayerData(x, layer = assay)
  } else {
    m <- x
  }
  if (is.data.frame(m)) stop("x must be a count matrix, not a data frame", call. = FALSE)
  if (!is.matrix(m) && !inherits(m, "Matrix")) {
    stop("x must be a matrix, a sparse Matrix, a SummarizedExperiment or a Seurat object",
         call. = FALSE)
  }
  m <- .as_dgc(m)
  v <- m@x
  if (anyNA(v)) stop("counts contain missing values", call. = FALSE)
  if (any(v < 0) || any(v != floor(v))) {
    stop("counts must be non-negative integers: give raw counts, not normalised ",
         "or log-transformed values", call. = FALSE)
  }
  if (ncol(m) < 2L || nrow(m) < 2L) stop("counts need at least 2 genes and 2 cells", call. = FALSE)
  if (is.null(colnames(m))) colnames(m) <- paste0("cell", seq_len(ncol(m)))
  if (anyDuplicated(colnames(m))) stop("cell names must be unique", call. = FALSE)
  m
}

# Any matrix or Matrix as a numeric dgCMatrix, built from its nonzero
# entries.
.as_dgc <- function(m) {
  if (inherits(m, "dgCMatrix")) return(m)
  dn <- dimnames(m)
  if (!inherits(m, "Matrix")) {
    if (!is.numeric(m) && !is.logical(m)) stop("counts must be numeric", call. = FALSE)
    m <- Matrix::Matrix(m, sparse = TRUE)
  }
  t <- Matrix::mat2triplet(m, uniqT = TRUE)
  x <- if (is.null(t$x)) rep(1, length(t$i)) else as.numeric(t$x)
  keep <- is.na(x) | x != 0
  Matrix::sparseMatrix(i = t$i[keep], j = t$j[keep], x = x[keep], dims = dim(m), dimnames = dn)
}

.select_genes <- function(counts, genes, n_genes) {
  total <- Matrix::rowSums(counts)
  if (is.null(genes)) {
    sel <- order(total, decreasing = TRUE)[seq_len(min(n_genes, nrow(counts)))]
  } else if (is.character(genes)) {
    sel <- match(genes, rownames(counts))
    if (anyNA(sel)) stop("genes not found in x: ", paste(utils::head(genes[is.na(sel)], 5),
                                                         collapse = ", "), call. = FALSE)
  } else {
    sel <- as.integer(genes)
    if (anyNA(sel) || any(sel < 1L) || any(sel > nrow(counts))) {
      stop("genes must be row names or row indices of x", call. = FALSE)
    }
  }
  if (anyDuplicated(sel)) stop("genes must not repeat", call. = FALSE)
  sel <- sel[total[sel] > 0]
  if (length(sel) < 2L) stop("fewer than 2 of the genes have counts", call. = FALSE)
  sel
}

# ---------------------------------------------------------------------------
# Matched noise. X is cells x genes, sparse, throughout.

# Library sizes, gene proportions and per-gene NB sizes of X as if its cells
# were one type. Moment estimates, E[(x - mu)^2] = mu + mu^2 / theta, with
# mu = r_g * (library size without gene g): a gene holding a large share of
# the counts inflates the library sizes of the cells where it is high, which
# hides its overdispersion (NB size 4.6 for a true 3 at 17% of the counts)
# and made the null too quiet for the genes that drive the division. The
# sums are expanded so that only the nonzero counts are visited.
.null_params <- function(X) {
  m <- .moment_sums(X)
  theta <- ifelse(m$ok & m$excess > 0, m$sum_mu2 / m$excess, Inf)
  list(lib = m$lib, p = m$s1 / sum(m$lib), theta = pmax(theta, 0.05))
}

# Per gene, with mu = r_g * (library size without gene g) for the cells of X
# as one type: the count total `s1` (which is also the sum of mu), the sum
# of mu^2, and `excess`, the sum of (x - mu)^2 - mu, the variance beyond
# Poisson. `ok` is FALSE for a gene holding every count.
.moment_sums <- function(X) {
  lib <- Matrix::rowSums(X)
  s1 <- Matrix::colSums(X)
  X2 <- X
  X2@x <- X2@x^2
  s2 <- Matrix::colSums(X2)
  sl <- as.numeric(Matrix::crossprod(X, lib))
  L1 <- sum(lib)
  L2 <- sum(lib^2)
  r <- s1 / (L1 - s1)
  sum_mu2 <- r^2 * (L2 - 2 * sl + s2)
  excess <- s2 - 2 * r * (sl - s2) + sum_mu2 - s1
  list(lib = lib, s1 = s1, sum_mu2 = sum_mu2, excess = excess, ok = is.finite(r))
}

# Counts with the library sizes, gene proportions and NB sizes of `par` and
# no cell structure. Drawn in blocks of cells so that no dense cells x genes
# matrix is held. Genes and cells that come out empty are dropped.
.simulate_null <- function(par, block = 2e6) {
  n <- length(par$lib)
  G <- length(par$p)
  step <- max(1L, as.integer(block %/% G))
  fin <- is.finite(par$theta)
  ii <- jj <- xx <- vector("list", ceiling(n / step))
  k <- 0L
  for (a in seq(1L, n, by = step)) {
    idx <- a:min(a + step - 1L, n)
    mu <- outer(par$lib[idx], par$p)
    x <- matrix(0, length(idx), G)
    if (any(fin)) {
      x[, fin] <- stats::rnbinom(length(idx) * sum(fin), mu = mu[, fin],
                                 size = rep(par$theta[fin], each = length(idx)))
    }
    if (any(!fin)) x[, !fin] <- stats::rpois(length(idx) * sum(!fin), mu[, !fin])
    w <- which(x > 0, arr.ind = TRUE)
    k <- k + 1L
    ii[[k]] <- idx[w[, 1L]]
    jj[[k]] <- w[, 2L]
    xx[[k]] <- x[w]
  }
  S <- Matrix::sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx), dims = c(n, G))
  S[Matrix::rowSums(S) > 0, Matrix::colSums(S) > 0, drop = FALSE]
}

# ---------------------------------------------------------------------------
# The division of a node

.fit_flat <- function(X, B_cells, nruns, init_blocks = NULL) {
  rgraphtool::minimize_bipartite_blockmodel_dl(
    X, weight_mode = "count", edge_prior = "unipartite",
    B_row_range = c(B_cells, B_cells), nruns = nruns, cores = 1L,
    init_blocks = init_blocks, dim_labels = c("cell", "gene"))
}

.state_dl <- function(graph, blocks) {
  rgraphtool::bipartite_description_length(rgraphtool::bipartite_block_state(
    graph, blocks = blocks, eweight = "count", edge_prior = "unipartite"))
}

# Scores of the cells on the first principal component of log-normalised
# counts, by power iteration on the implicitly centred sparse matrix.
.pc1_scores <- function(X, iterations = 30L) {
  Y <- X
  lib <- Matrix::rowSums(X)
  Y@x <- log1p(Y@x / lib[Y@i + 1L] * 1e4)
  m <- Matrix::colMeans(Y)
  v <- stats::rnorm(ncol(Y))
  for (it in seq_len(iterations)) {
    u <- as.numeric(Y %*% v) - sum(m * v)
    v <- as.numeric(Matrix::crossprod(Y, u)) - m * sum(u)
    v <- v / sqrt(sum(v^2))
  }
  as.numeric(Y %*% v) - sum(m * v)
}

# Warm starts for the two-block fit (cell labels, then gene labels): cells
# divided by the sign of the first principal component, and, for each of the
# most expressed genes, cells divided at the gene's median normalised count.
# Under NB noise the best division is often of the second kind and random
# starts rarely find it, which made repeated fits of one matrix disagree by
# hundreds of nats.
#
# Every gene starts in its own block. The search (rgraphtool >= 0.10.0, as
# graph-tool's) only merges blocks, so genes that start together stay
# together: with the genes in one block, a fit of 1,000 cell-line cells kept
# that one block and was 730,000 nats longer.
.warm_starts <- function(X, top_genes = 5L) {
  lib <- Matrix::rowSums(X)
  out <- list()
  pc1 <- .pc1_scores(X)
  if (any(pc1 > 0) && any(pc1 <= 0)) {
    out[[1L]] <- .start_blocks(ifelse(pc1 > 0, 1L, 2L), ncol(X))
  }
  total <- Matrix::colSums(X)
  for (g in order(total, decreasing = TRUE)[seq_len(min(top_genes, ncol(X)))]) {
    r <- as.numeric(X[, g]) / lib
    cells <- ifelse(r > stats::median(r), 1L, 2L)
    if (length(unique(cells)) < 2L) next
    out[[length(out) + 1L]] <- .start_blocks(cells, ncol(X))
  }
  out
}

# Starting blocks of a flat fit: the given cell blocks, and every gene in its
# own block.
.start_blocks <- function(cells, n_genes) {
  c(as.integer(cells), max(cells) + seq_len(n_genes))
}

# One flat fit, reduced to what a division needs (a fit holds a graph, which
# does not survive the trip back from a worker): its description length and
# blocks, and for two cell blocks the length with the cells merged.
.fit_light <- function(X, B_cells, nruns, init_blocks = NULL) {
  f <- .fit_flat(X, B_cells, nruns = nruns, init_blocks = init_blocks)
  is_cell <- f$type == 0L
  out <- list(dl = f$fit$description_length, blocks = f$blocks, is_cell = is_cell)
  if (B_cells == 2L) {
    merged <- f$blocks
    merged[is_cell] <- 1L
    out$dl_merged <- .state_dl(f$graph, merged)
  }
  out
}

# The best two-block division of the cells and its description-length gain
# over one cell block. The one-block length is the better of a one-block fit
# and the two-block fit's gene blocks with the cells merged, so that a failed
# one-block search cannot inflate the gain. The fits (one block, `starts`
# random starts and the warm starts) are independent and share `cores`. The
# one-block fit starts with the cells already in their block, which saves
# merging them one level at a time.
.split_gain <- function(X, starts, cores = 1L) {
  one <- .start_blocks(rep(1L, nrow(X)), ncol(X))
  inits <- c(list(one), rep(list(NULL), starts), .warm_starts(X))
  fits <- .run_tasks(length(inits), function(i) {
    .fit_light(X, if (i == 1L) 1L else 2L, nruns = if (i == 1L) 2L else 1L, inits[[i]])
  }, cores)
  two <- fits[-1L][[which.min(vapply(fits[-1L], function(f) f$dl, numeric(1)))]]
  list(gain = min(fits[[1L]]$dl, two$dl_merged) - two$dl, cells = two$blocks[two$is_cell],
       genes = as.integer(factor(two$blocks[!two$is_cell])), blocks = two$blocks,
       is_cell = two$is_cell)
}

# What the genes do in a division of the cells of X into two parts: for each
# gene its block in the two-block fit, its share of the counts in each part
# (per 10,000), the fraction of cells of each part where it is seen, the
# log2 ratio of the shares (part 1 over part 2, half a count added), the AUC
# (.auc_sparse()), its overdispersion and its score. These describe the division; they are not
# tests, because the division was chosen on the same counts.
#
# The score is the nats saved by giving the gene its own share in each part
# (a Poisson likelihood ratio) divided by the gene's dispersion: its
# variance over its Poisson variance, around each part's own share (a
# Pearson estimate, at least 1). Counts are overdispersed and the more so
# the more abundant the gene, so the Poisson ratio alone ranked a 30% shift
# in a ribosomal gene above a threefold change in a rare one; dividing by
# the dispersion is the quasi-likelihood correction. Dispersion is measured
# within the parts because a gene that differs between them is overdispersed
# over the node for that reason alone.
.division_stats <- function(X, part, gene_blocks) {
  first <- part == suppressWarnings(min(part))
  seen <- X
  seen@x[] <- 1
  m1 <- .moment_sums(X[first, , drop = FALSE])
  m2 <- .moment_sums(X[!first, , drop = FALSE])
  k1 <- m1$s1
  k2 <- m2$s1
  L1 <- sum(k1)
  L2 <- sum(k2)
  excess <- ifelse(m1$ok, m1$excess, 0) + ifelse(m2$ok, m2$excess, 0)
  dispersion <- 1 + pmax(excess, 0) / pmax(k1 + k2, 1)
  xlogy <- function(k, e) ifelse(k > 0, k * log(k / e), 0)
  poisson <- xlogy(k1, (k1 + k2) * L1 / (L1 + L2)) + xlogy(k2, (k1 + k2) * L2 / (L1 + L2))
  data.frame(
    block = as.integer(gene_blocks),
    rate_1 = 1e4 * k1 / L1, rate_2 = 1e4 * k2 / L2,
    detected_1 = Matrix::colSums(seen[first, , drop = FALSE]) / sum(first),
    detected_2 = Matrix::colSums(seen[!first, , drop = FALSE]) / sum(!first),
    auc = .auc_sparse(X, first),
    lfc = log2(((k1 + 0.5) / L1) / ((k2 + 0.5) / L2)),
    dispersion = as.numeric(dispersion), score = as.numeric(poisson / dispersion))
}

# Per gene, the chance that a cell of the first part has a larger share of
# its counts in the gene than a cell of the other part, ties counting half
# (the Wilcoxon statistic scaled to 0-1). Only nonzero counts are ranked:
# the zeros of a gene are one tie at the bottom.
.auc_sparse <- function(X, first) {
  n <- nrow(X)
  n1 <- sum(first)
  n2 <- n - n1
  out <- rep(NA_real_, ncol(X))
  if (n1 == 0L || n2 == 0L) return(out)
  lib <- Matrix::rowSums(X)
  for (j in seq_len(ncol(X))) {
    at <- seq.int(X@p[j] + 1L, length.out = X@p[j + 1L] - X@p[j])
    cells <- X@i[at] + 1L
    n0 <- n - length(at)
    in1 <- first[cells]
    r1 <- sum((rank(X@x[at] / lib[cells]) + n0)[in1]) + (n1 - sum(in1)) * (n0 + 1) / 2
    out[j] <- (r1 - n1 * (n1 + 1) / 2) / (n1 * n2)
  }
  out
}

# Tests of the nodes of one tree level (`mats`: their cells x genes counts)
# at levels `alpha`. Tasks go to the workers largest first. For matched
# noise the divisions of all nodes are found first, then every noise
# replicate of every node with a positive gain is one task.
#
# A division is accepted only if the two-block fit is shorter than the
# one-block fit (when the SBM itself prefers one block there is nothing to
# test; comparing two negative gains accepted one-cell divisions of Poisson
# noise) and its gain is significant against the gains of the noise
# replicates (.null_decision()).
.test_nodes <- function(mats, alpha, opts, cores) {
  n <- length(mats)
  w <- vapply(mats, function(m) length(m@x), numeric(1))
  ord <- order(w, decreasing = TRUE)
  budget <- .core_budget(w[ord], cores)
  out <- vector("list", n)
  if (opts$test == "split") {
    out[ord] <- .run_tasks(n, function(i) {
      .test_count_split(mats[[ord[i]]], alpha[ord[i]], opts, budget[i])
    }, cores)
  } else {
    obs <- vector("list", n)
    obs[ord] <- .run_tasks(n, function(i) .split_gain(mats[[ord[i]]], opts$starts, budget[i]),
                           cores)
    out <- lapply(obs, function(o) {
      list(divided = FALSE, cells = o$cells, gene_blocks = o$genes, gain = o$gain, p = 1,
           threshold = 0)
    })
    go <- which(vapply(obs, function(o) o$gain > 0 && length(unique(o$cells)) == 2L, logical(1)))
    if (length(go)) {
      pars <- lapply(mats[go], .null_params)
      task <- rep(seq_along(go), each = opts$null_reps)
      tord <- order(w[go[task]], decreasing = TRUE)
      tbudget <- .core_budget(w[go[task]][tord], cores)
      gains <- numeric(length(task))
      gains[tord] <- unlist(.run_tasks(length(task), function(i) {
        S <- .simulate_null(pars[[task[tord[i]]]])
        if (nrow(S) < 4L || ncol(S) < 2L) return(0)
        .split_gain(S, opts$starts, tbudget[i])$gain
      }, cores))
      for (k in seq_along(go)) {
        d <- .null_decision(obs[[go[k]]]$gain, gains[task == k], alpha[go[k]])
        out[[go[k]]][names(d)] <- d
      }
    }
  }
  div <- which(vapply(out, function(o) o$divided, logical(1)))
  if (length(div)) {
    st <- .run_tasks(length(div), function(i) {
      .division_stats(mats[[div[i]]], out[[div[i]]]$cells, out[[div[i]]]$gene_blocks)
    }, cores)
    for (i in seq_along(div)) out[[div[i]]]$stats <- st[[i]]
  }
  out
}

# A gain against the gains of noise replicates, which are positive and
# right-skewed under NB noise: gamma fit by moments, or normal if any is not
# positive.
.null_decision <- function(gain, null_gain, alpha) {
  m <- mean(null_gain)
  s <- stats::sd(null_gain)
  if (all(null_gain > 0) && s > 0) {
    p <- stats::pgamma(gain, m^2 / s^2, m / s^2, lower.tail = FALSE)
    threshold <- stats::qgamma(1 - alpha, m^2 / s^2, m / s^2)
  } else if (s > 0) {
    p <- stats::pnorm(gain, m, s, lower.tail = FALSE)
    threshold <- max(0, m + stats::qnorm(1 - alpha) * s)
  } else {
    p <- as.numeric(gain <= m)
    threshold <- max(0, m)
  }
  list(p = p, threshold = threshold, divided = p < alpha)
}

# Thin counts into two independent halves. For NB counts with size theta,
# X1 | X ~ BetaBinomial(X, theta / 2, theta / 2) makes X1 and X - X1
# independent NB counts; Poisson genes are thinned binomially. The halves
# are independent only as far as theta is right.
.thin_counts <- function(X, theta) {
  j <- rep.int(seq_len(ncol(X)), diff(X@p))
  th <- pmin(theta[j], 1e8)
  p <- ifelse(is.finite(theta[j]), stats::rbeta(length(th), th / 2, th / 2), 0.5)
  x1 <- stats::rbinom(length(X@x), X@x, p)
  half <- function(v) {
    H <- X
    H@x <- as.numeric(v)
    Matrix::drop0(H)
  }
  list(half(x1), half(X@x - x1))
}

# Count-splitting test of a node: the division is found on one half of the
# counts and tested on the other, where its cell labels are independent of
# the counts if there is no structure. The statistic is the description
# length of the test half under the division; its null permutes the cell
# labels. (Asking instead that the division shorten the test half's
# description was calibrated but weak: stating a balanced division of 1000
# cells costs about 700 nats.)
.test_count_split <- function(X, alpha, opts, cores = 1L) {
  out <- list(divided = FALSE, cells = rep(1L, nrow(X)), gene_blocks = rep(NA_integer_, ncol(X)),
              gain = NA_real_, p = 1, threshold = NA_real_)
  h <- .thin_counts(X, .null_params(X)$theta)
  genes <- Matrix::colSums(h[[1L]]) > 0 & Matrix::colSums(h[[2L]]) > 0
  cells <- Matrix::rowSums(h[[1L]][, genes, drop = FALSE]) > 0 &
    Matrix::rowSums(h[[2L]][, genes, drop = FALSE]) > 0
  if (sum(cells) < opts$min_cells || sum(genes) < 2L) return(out)
  train <- .split_gain(h[[1L]][cells, genes, drop = FALSE], opts$starts, cores)
  out$gain <- train$gain
  if (train$gain <= 0 || length(unique(train$cells)) < 2L) return(out)
  graph <- rgraphtool::bipartite_graph(h[[2L]][cells, genes, drop = FALSE],
                                       dim_labels = c("cell", "gene"), weight_mode = "count")
  dl_obs <- .state_dl(graph, train$blocks)
  dl_perm <- vapply(seq_len(opts$n_perm), function(k) {
    b <- train$blocks
    b[train$is_cell] <- sample(train$cells)
    .state_dl(graph, b)
  }, numeric(1))
  m <- mean(dl_perm)
  s <- stats::sd(dl_perm)
  out$gain <- m - dl_obs
  out$threshold <- -stats::qnorm(alpha) * s
  out$p <- if (s > 0) stats::pnorm(dl_obs, m, s) else 1
  out$divided <- out$p < alpha
  # cells empty in a half go with the larger part
  lab <- rep(as.integer(names(which.max(table(train$cells)))), nrow(X))
  lab[cells] <- train$cells
  out$cells <- lab
  # genes empty in a half were not in the fit and have no block
  out$gene_blocks <- rep(NA_integer_, ncol(X))
  out$gene_blocks[genes] <- train$genes
  out
}

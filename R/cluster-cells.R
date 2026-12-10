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
#' @param cores Worker processes for the noise replicates; `NULL` uses
#'   `getOption("rgraphtool.cores", 1)`.
#' @param assay Name of the assay or layer holding the counts.
#' @param verbose Print one line per test.
#'
#' @return An object of class `scsbm_clusters`, a list with
#' - `cluster`: integer cluster of each cell, named by cell; `0` marks
#'   outliers. Cluster numbers are arbitrary.
#' - `node`: the tree node each cell ended in.
#' - `tree`: one row per node with its parent, depth, number of cells, and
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
#'   against all other cells (part 2), when there is more than one cluster.
#'   Read it with [cluster_markers()].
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
                          cores = NULL, assay = "counts", verbose = FALSE) {
  test <- match.arg(test)
  .check_count_arg(alpha, "alpha", lower = 0, upper = 1, integer = FALSE)
  .check_count_arg(null_reps, "null_reps", lower = 3)
  .check_count_arg(n_perm, "n_perm", lower = 10)
  .check_count_arg(min_cells, "min_cells", lower = 4)
  .check_count_arg(min_size, "min_size", lower = 1)
  .check_count_arg(max_depth, "max_depth", lower = 1)
  .check_count_arg(starts, "starts", lower = 1)
  .check_count_arg(n_genes, "n_genes", lower = 2)

  counts <- .extract_counts(x, assay)
  sel <- .select_genes(counts, genes, n_genes)
  X <- .as_dgc(Matrix::t(counts[sel, , drop = FALSE]))
  N <- nrow(X)
  cell_names <- rownames(X)
  dimnames(X) <- NULL
  empty <- Matrix::rowSums(X) == 0
  if (any(empty)) {
    warning(sum(empty), " cells have no counts in the genes used and are set aside as outliers",
            call. = FALSE)
  }
  if (sum(!empty) < min_cells) stop("fewer than min_cells cells have counts", call. = FALSE)

  opts <- list(test = test, null_reps = as.integer(null_reps), n_perm = as.integer(n_perm),
               starts = as.integer(starts), cores = cores, min_cells = as.integer(min_cells))
  cluster <- integer(N)
  node_of <- integer(N)
  nodes <- list()
  markers <- list()
  next_cluster <- 0L
  n_tested <- sum(!empty)

  visit <- function(idx, depth, parent) {
    id <- length(nodes) + 1L
    row <- data.frame(node = id, parent = parent, depth = depth, n_cells = length(idx),
                      tested = FALSE, gain = NA_real_, threshold = NA_real_, p = NA_real_,
                      alpha = NA_real_, divided = FALSE, cluster = NA_integer_)
    nodes[[id]] <<- row
    if (length(idx) >= min_cells && depth < max_depth) {
      Xn <- X[idx, , drop = FALSE]
      gcols <- which(Matrix::colSums(Xn) > 0)
      Xn <- Xn[, gcols, drop = FALSE]
      a <- alpha * (length(idx) - 1) / (n_tested - 1)
      t <- if (test == "null") .test_null(Xn, a, opts) else .test_count_split(Xn, a, opts)
      row$tested <- TRUE
      row$gain <- t$gain
      row$threshold <- t$threshold
      row$p <- t$p
      row$alpha <- a
      row$divided <- t$divided
      if (verbose) {
        message(sprintf("node %d: %d cells, gain %.1f, p %.2g (level %.2g)%s", id, length(idx),
                        t$gain, t$p, a, if (t$divided) ", divided" else ""))
      }
      if (t$divided) {
        nodes[[id]] <<- row
        mk <- .division_stats(Xn, t$cells, t$gene_blocks)
        kids <- integer(0)
        for (h in sort(unique(t$cells))) {
          part <- idx[t$cells == h]
          if (length(part) >= min_size) {
            kids <- c(kids, visit(part, depth + 1L, id))
          } else {
            oid <- length(nodes) + 1L
            nodes[[oid]] <<- data.frame(node = oid, parent = id, depth = depth + 1L,
                                        n_cells = length(part), tested = FALSE, gain = NA_real_,
                                        threshold = NA_real_, p = NA_real_, alpha = NA_real_,
                                        divided = FALSE, cluster = 0L)
            node_of[part] <<- oid
            kids <- c(kids, oid)
          }
        }
        markers[[length(markers) + 1L]] <<- cbind(
          data.frame(node = id, child_1 = kids[1L], child_2 = kids[2L], gene = gcols), mk)
        return(id)
      }
    }
    next_cluster <<- next_cluster + 1L
    row$cluster <- next_cluster
    nodes[[id]] <<- row
    cluster[idx] <<- next_cluster
    node_of[idx] <<- id
    id
  }
  visit(which(!empty), 0L, NA_integer_)

  names(cluster) <- names(node_of) <- cell_names
  gene_names <- if (is.null(rownames(counts))) sel else rownames(counts)[sel]
  markers <- if (length(markers)) do.call(rbind, markers) else {
    cbind(data.frame(node = integer(0), child_1 = integer(0), child_2 = integer(0),
                     gene = integer(0)),
          .division_stats(X[integer(0), integer(0), drop = FALSE], integer(0), integer(0)))
  }
  markers$gene <- gene_names[markers$gene]
  rownames(markers) <- NULL
  # each cluster against every other cell with counts
  ids <- seq_len(next_cluster)
  used <- which(!empty)
  cluster_stats <- if (next_cluster > 1L) {
    do.call(rbind, lapply(ids, function(k) {
      s <- .division_stats(X[used, , drop = FALSE], ifelse(cluster[used] == k, 1L, 2L), NA)
      s$block <- NULL
      cbind(data.frame(cluster = k, n_cells = sum(cluster == k), gene = gene_names), s)
    }))
  } else {
    s <- .division_stats(X[integer(0), integer(0), drop = FALSE], integer(0), integer(0))
    s$block <- NULL
    cbind(data.frame(cluster = integer(0), n_cells = integer(0), gene = gene_names[0L]), s)
  }
  structure(list(
    cluster = cluster, node = node_of, tree = do.call(rbind, nodes), markers = markers,
    cluster_markers = cluster_stats,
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
  if (length(k)) cat("  sizes:", paste(sort(tabulate(x$cluster[x$cluster > 0L]), decreasing = TRUE),
                                      collapse = " "), "\n")
  invisible(x)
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
# divided by the sign of the first principal component with the genes in one
# block, and, for each of the most expressed genes, cells divided at the
# gene's median normalised count with that gene alone in a block. Under NB
# noise the best division is often of the second kind and random starts
# rarely find it, which made repeated fits of one matrix disagree by
# hundreds of nats.
.warm_starts <- function(X, top_genes = 5L) {
  lib <- Matrix::rowSums(X)
  out <- list()
  pc1 <- .pc1_scores(X)
  if (any(pc1 > 0) && any(pc1 <= 0)) {
    out[[1L]] <- c(ifelse(pc1 > 0, 1L, 2L), rep(3L, ncol(X)))
  }
  total <- Matrix::colSums(X)
  for (g in order(total, decreasing = TRUE)[seq_len(min(top_genes, ncol(X)))]) {
    r <- as.numeric(X[, g]) / lib
    cells <- ifelse(r > stats::median(r), 1L, 2L)
    if (length(unique(cells)) < 2L) next
    genes <- rep(3L, ncol(X))
    genes[g] <- 4L
    out[[length(out) + 1L]] <- c(cells, genes)
  }
  out
}

# The best two-block division of the cells and its description-length gain
# over one cell block. The one-block length is the better of a one-block fit
# and the two-block fit's gene blocks with the cells merged, so that a failed
# one-block search cannot inflate the gain.
.split_gain <- function(X, starts) {
  one <- .fit_flat(X, 1L, nruns = 2L)
  two <- .fit_flat(X, 2L, nruns = starts)
  for (init in .warm_starts(X)) {
    warm <- .fit_flat(X, 2L, nruns = 1L, init_blocks = init)
    if (warm$fit$description_length < two$fit$description_length) two <- warm
  }
  is_cell <- two$type == 0L
  merged <- two$blocks
  merged[is_cell] <- 1L
  dl_one <- min(one$fit$description_length, .state_dl(two$graph, merged))
  list(gain = dl_one - two$fit$description_length, cells = two$blocks[is_cell],
       genes = as.integer(factor(two$blocks[!is_cell])), blocks = two$blocks,
       is_cell = is_cell)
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

# Matched-noise test of a node. A division is accepted only if the two-block
# fit is shorter than the one-block fit (when the SBM itself prefers one
# block there is nothing to test; comparing two negative gains accepted
# one-cell divisions of Poisson noise) and its gain is significant against
# the gains of the noise replicates, which are positive and right-skewed
# under NB noise: gamma fit by moments, or normal if any is not positive.
.test_null <- function(X, alpha, opts) {
  obs <- .split_gain(X, opts$starts)
  out <- list(divided = FALSE, cells = obs$cells, gene_blocks = obs$genes, gain = obs$gain,
              p = 1, threshold = 0)
  if (obs$gain <= 0 || length(unique(obs$cells)) < 2L) return(out)
  par <- .null_params(X)
  null_gain <- unlist(rgraphtool::parallel_starts(opts$null_reps, function(i) {
    S <- .simulate_null(par)
    if (nrow(S) < 4L || ncol(S) < 2L) return(0)
    .split_gain(S, opts$starts)$gain
  }, cores = opts$cores))
  m <- mean(null_gain)
  s <- stats::sd(null_gain)
  if (all(null_gain > 0) && s > 0) {
    out$p <- stats::pgamma(obs$gain, m^2 / s^2, m / s^2, lower.tail = FALSE)
    out$threshold <- stats::qgamma(1 - alpha, m^2 / s^2, m / s^2)
  } else if (s > 0) {
    out$p <- stats::pnorm(obs$gain, m, s, lower.tail = FALSE)
    out$threshold <- max(0, m + stats::qnorm(1 - alpha) * s)
  } else {
    out$p <- as.numeric(obs$gain <= m)
    out$threshold <- max(0, m)
  }
  out$divided <- out$p < alpha
  out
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
.test_count_split <- function(X, alpha, opts) {
  out <- list(divided = FALSE, cells = rep(1L, nrow(X)), gain = NA_real_, p = 1, threshold = NA_real_)
  h <- .thin_counts(X, .null_params(X)$theta)
  genes <- Matrix::colSums(h[[1L]]) > 0 & Matrix::colSums(h[[2L]]) > 0
  cells <- Matrix::rowSums(h[[1L]][, genes, drop = FALSE]) > 0 &
    Matrix::rowSums(h[[2L]][, genes, drop = FALSE]) > 0
  if (sum(cells) < opts$min_cells || sum(genes) < 2L) return(out)
  train <- .split_gain(h[[1L]][cells, genes, drop = FALSE], opts$starts)
  out$gain <- train$gain
  if (train$gain <= 0 || length(unique(train$cells)) < 2L) return(out)
  graph <- .fit_flat(h[[2L]][cells, genes, drop = FALSE], 1L, nruns = 1L)$graph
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

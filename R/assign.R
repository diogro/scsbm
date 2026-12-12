#' Assign cells to the clusters of a fit
#'
#' Gives each cell the cluster of a [cluster_cells()] fit under which its
#' counts are most likely. Use it to carry the clusters of one dataset to
#' the cells of another, or of a reference to the cells left out of it
#' (`cluster_cells(reference = )` does that itself).
#'
#' Each cluster is described by its share of counts in each gene of the
#' fit, and each gene by one negative binomial dispersion, estimated within
#' the clusters. A cell's counts in those genes are scored under every
#' cluster as negative binomial counts with mean (the cell's total count) x
#' (the cluster's share), plus the log of the cluster's share of the
#' clustered cells, and the cell goes to the best cluster.
#'
#' Every cell with counts is assigned, including a cell of a type that the
#' fit has no cluster for, which goes to the nearest one: nothing here tests
#' whether a cell belongs. Differences between datasets other than depth
#' (protocol, batch) are not modelled either. `margin` says how much better
#' the chosen cluster is than the next, not whether it is a good one.
#'
#' @param fit An `scsbm_clusters` object from [cluster_cells()].
#' @param x Counts of the cells to assign, as for [cluster_cells()]. Every
#'   gene of the fit (`fit$genes`) must be a row of `x`.
#' @param assay Name of the assay or layer holding the counts.
#' @param cores Worker processes; `NULL` uses
#'   `getOption("rgraphtool.cores", 1)`.
#'
#' @return A data frame with one row per cell of `x`: `cell`, `cluster`
#'   (`0` for a cell with no counts in the genes of the fit) and `margin`,
#'   the log-likelihood (nats) of the cluster minus that of the next best
#'   (`NA` when the fit has one cluster).
#'
#' @examples
#' set.seed(1)
#' type <- rep(1:2, each = 100)
#' mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 200))
#' mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
#' x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 200,
#'             dimnames = list(paste0("g", 1:40), paste0("c", 1:200)))
#' old <- c(1:60, 101:160)
#' fit <- cluster_cells(x[, old], null_reps = 5, starts = 2)
#' new <- assign_cells(fit, x[, -old])
#' table(new$cluster, type[-old])
#' @export
assign_cells <- function(fit, x, assay = "counts", cores = NULL) {
  if (!inherits(fit, "scsbm_clusters")) stop("fit must come from cluster_cells()", call. = FALSE)
  if (is.null(fit$profiles)) {
    stop("the fit has no cluster profiles: run cluster_cells() again with this version",
         call. = FALSE)
  }
  counts <- .extract_counts(x, assay)
  if (is.character(fit$genes)) {
    if (is.null(rownames(counts))) stop("x has no gene names to match to the fit", call. = FALSE)
    rows <- match(fit$genes, rownames(counts))
    if (anyNA(rows)) {
      stop("x lacks ", sum(is.na(rows)), " of the ", length(rows), " genes of the fit: ",
           paste(utils::head(fit$genes[is.na(rows)], 5), collapse = ", "), call. = FALSE)
    }
  } else {
    rows <- fit$genes
    if (max(rows) > nrow(counts)) {
      stop("the fit has no gene names, and x has fewer rows than the fit used", call. = FALSE)
    }
  }
  a <- .assign_cells(counts[rows, , drop = FALSE], fit$profiles, .resolve_cores(cores))
  data.frame(cell = colnames(counts), cluster = a$cluster, margin = a$margin)
}

# What the assignment needs of the clusters of the cells x genes counts X
# (`cluster` 0 is no cluster): each cluster's share of its counts in each
# gene, one NB size per gene, and each cluster's share of the cells.
#
# Shares are smoothed by one count spread over the genes as in all clusters
# together (and that by one count spread evenly), so that no share is zero.
# The NB size is the moment estimate of .null_params() with the sums pooled
# over the clusters: dispersion around each cluster's own share.
.cluster_profiles <- function(X, cluster) {
  K <- max(cluster)
  G <- ncol(X)
  kept <- which(cluster > 0L)
  ind <- Matrix::sparseMatrix(i = kept, j = cluster[kept], x = 1, dims = c(nrow(X), K))
  counts <- as.matrix(Matrix::crossprod(ind, X))
  total <- colSums(counts)
  overall <- (total + 1 / G) / (sum(total) + 1)
  share <- (counts + rep(overall, each = K)) / (rowSums(counts) + 1)
  sum_mu2 <- excess <- numeric(G)
  for (k in seq_len(K)) {
    m <- .moment_sums(X[cluster == k, , drop = FALSE])
    sum_mu2 <- sum_mu2 + ifelse(m$ok, m$sum_mu2, 0)
    excess <- excess + ifelse(m$ok, m$excess, 0)
  }
  theta <- ifelse(excess > 0, sum_mu2 / excess, Inf)
  list(share = unname(share), theta = pmax(theta, 0.05),
       prior = tabulate(cluster[kept], K) / length(kept))
}

# Log-likelihood (up to a constant per cell) of each cell (column of the
# genes x cells counts C) under each cluster: NB counts with mean (cell
# total) x (cluster share) and the gene's size, plus the log prior. Only
# the nonzero counts are visited for the count term; the other term is a
# dense cells x genes product, so C must be a block of cells.
.cluster_loglik <- function(C, prof) {
  lib <- Matrix::colSums(C)
  cell <- rep.int(seq_len(ncol(C)), diff(C@p))
  gene <- C@i + 1L
  theta <- pmin(prof$theta, 1e8)
  K <- nrow(prof$share)
  out <- matrix(0, ncol(C), K)
  term <- C
  for (k in seq_len(K)) {
    mu <- lib[cell] * prof$share[k, gene]
    term@x <- C@x * (log(mu) - log(theta[gene] + mu))
    out[, k] <- Matrix::colSums(term) -
      as.numeric(log1p(outer(lib, prof$share[k, ] / theta)) %*% theta) + log(prof$prior[k])
  }
  out
}

# The best cluster of every cell (column of the genes x cells counts) and
# its margin over the next, in blocks of cells shared among the workers.
# Cells with a cluster in `own` keep it, and their margin is against the
# best other cluster (negative when the likelihood prefers another). Cells
# without counts, and those with `own` 0, get cluster 0 and no margin.
.assign_cells <- function(counts, prof, cores, own = NULL, block = 2e6) {
  N <- ncol(counts)
  K <- nrow(prof$share)
  if (is.null(own)) own <- rep(NA_integer_, N)
  step <- max(1L, as.integer(block %/% nrow(counts)))
  from <- seq(1L, N, by = step)
  res <- .run_tasks(length(from), function(b) {
    idx <- from[b]:min(from[b] + step - 1L, N)
    C <- counts[, idx, drop = FALSE]
    has <- Matrix::colSums(C) > 0
    ll <- .cluster_loglik(C, prof)
    o <- own[idx]
    best <- ifelse(is.na(o), max.col(ll, ties.method = "first"), o)
    best[!has] <- 0L
    margin <- rep(NA_real_, length(idx))
    at <- which(best > 0L)
    if (K > 1L && length(at)) {
      pick <- cbind(at, best[at])
      chosen <- ll[pick]
      ll[pick] <- -Inf
      margin[at] <- chosen - apply(ll[at, , drop = FALSE], 1L, max)
    }
    list(cluster = as.integer(best), margin = margin)
  }, cores)
  list(cluster = unlist(lapply(res, `[[`, "cluster")), margin = unlist(lapply(res, `[[`, "margin")))
}

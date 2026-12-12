# Shared simulation and metrics for the calibration scripts.
#
# simulate_counts() draws a cells x genes UMI count matrix (sparse): library
# sizes and gene means vary, cell types raise their own marker genes by
# exp(lfc), and counts are Poisson (size = Inf) or negative binomial with NB
# size `size`.

N_CELLS <- 1000L
N_GENES <- 500L

# ---------------------------------------------------------------------------
# Simulation

simulate_counts <- function(props, lfc, size, n_markers = 25L) {
  K <- length(props)
  type <- sample(rep(seq_len(K), round(props * N_CELLS)))
  n <- length(type)
  base <- exp(rnorm(N_GENES, log(0.5), 1.5))
  P <- matrix(base, K, N_GENES, byrow = TRUE)
  if (K > 1L) {
    for (k in seq_len(K)) {
      m <- sample(N_GENES, n_markers)
      P[k, m] <- P[k, m] * exp(lfc)
    }
  }
  P <- P / rowSums(P)
  libsize <- exp(rnorm(n, log(2000), 0.5))
  mu <- libsize * P[type, , drop = FALSE]
  x <- if (is.infinite(size)) {
    rpois(length(mu), mu)
  } else {
    rnbinom(length(mu), mu = mu, size = size)
  }
  X <- Matrix(matrix(x, n, N_GENES), sparse = TRUE)
  keep_g <- colSums(X) > 0
  keep_c <- rowSums(X) > 0
  list(X = X[keep_c, keep_g, drop = FALSE], type = type[keep_c])
}

# One cell type whose gene proportions move along continuous factors:
# log proportion of gene g in cell c = log base_g + sum_k L_gk f_ck, with
# standard normal cell scores f and loadings L ~ N(0, factor_sd) on a
# `share` of the genes per factor (0 elsewhere). There are no types: the
# cells form one cloud. A null with independent genes has no such
# covariation, so this is the case where it is expected to fail.
simulate_factors <- function(n_factors, factor_sd, size, share = 0.1) {
  n <- N_CELLS
  base <- exp(rnorm(N_GENES, log(0.5), 1.5))
  L <- matrix(0, N_GENES, n_factors)
  for (k in seq_len(n_factors)) {
    m <- sample(N_GENES, round(share * N_GENES))
    L[m, k] <- rnorm(length(m), 0, factor_sd)
  }
  f <- matrix(rnorm(n * n_factors), n, n_factors)
  P <- exp(sweep(tcrossprod(f, L), 2, log(base), "+"))
  P <- P / rowSums(P)
  libsize <- exp(rnorm(n, log(2000), 0.5))
  mu <- libsize * P
  x <- if (is.infinite(size)) rpois(length(mu), mu) else rnbinom(length(mu), mu = mu, size = size)
  X <- Matrix(matrix(x, n, N_GENES), sparse = TRUE)
  X <- X[rowSums(X) > 0, colSums(X) > 0, drop = FALSE]
  list(X = X, type = rep(1L, nrow(X)))
}

# Noise made from real cells (X, cells x genes, sparse) without a model:
# each gene's counts are permuted among the cells of the same stratum of
# library size. Keeps every gene's distribution and its relation to library
# size, and removes the covariation between genes, so one cluster is
# expected. Visits the nonzero counts only.
permute_within_strata <- function(X, n_strata = 10L) {
  X <- methods::as(X, "CsparseMatrix")
  n <- nrow(X)
  s <- as.integer(cut(rank(Matrix::rowSums(X), ties.method = "first"), n_strata, labels = FALSE))
  cells <- split(seq_len(n), s)
  tr <- Matrix::summary(X)
  grp <- split(seq_len(nrow(tr)), list(s[tr$i], tr$j), drop = TRUE)
  new_i <- integer(nrow(tr))
  new_i[unlist(grp)] <- unlist(lapply(grp, function(r) {
    pool <- cells[[as.character(s[tr$i[r[1L]]])]]
    pool[sample.int(length(pool), length(r))]
  }))
  Y <- Matrix::sparseMatrix(i = new_i, j = tr$j, x = tr$x, dims = dim(X), dimnames = dimnames(X))
  Y[Matrix::rowSums(Y) > 0, Matrix::colSums(Y) > 0, drop = FALSE]
}

# ---------------------------------------------------------------------------
# Metrics

ari <- function(a, b) {
  t <- table(a, b)
  n <- sum(t)
  s <- sum(choose(t, 2))
  sa <- sum(choose(rowSums(t), 2))
  sb <- sum(choose(colSums(t), 2))
  e <- sa * sb / choose(n, 2)
  den <- (sa + sb) / 2 - e
  if (den == 0) return(if (s == e) 1 else 0)
  (s - e) / den
}

rare_f1 <- function(b, is_rare) {
  if (!any(is_rare)) return(NA_real_)
  best <- 0
  for (g in unique(b)) {
    in_g <- b == g
    tp <- sum(in_g & is_rare)
    best <- max(best, 2 * tp / (sum(in_g) + sum(is_rare)))
  }
  best
}

# The nested bipartite SBM of the counts without a null: the comparison for
# cluster_cells(). Cell blocks at the finest level. Needs rgraphtool.
fit_nested_gpa <- function(X) {
  st <- rgraphtool::minimize_nested_bipartite_blockmodel_dl(
    X, weight_mode = "count", edge_prior = "unipartite", nruns = 3L,
    dim_labels = c("cell", "gene"))
  rgraphtool::bipartite_membership(st, level = 1L)[[1L]]
}

# cluster_cells() on a cells x genes matrix with every gene, at its default settings.
# Returns the fit; labels are fit$cluster (0 = outlier).
NULL_REPS <- 10L
ALPHA <- 0.05
cluster_all_genes <- function(X, test = "null") {
  scsbm::cluster_cells(Matrix::t(X), genes = seq_len(ncol(X)), test = test, alpha = ALPHA,
                       null_reps = NULL_REPS, cores = 1L)
}

# Genes x cells NB counts: `types` cell types, each raising its own
# `markers` genes by `fold`.
sim_counts <- function(n = 120L, G = 60L, types = 1L, fold = 4, size = 10, markers = 10L) {
  type <- rep(seq_len(types), length.out = n)
  base <- exp(stats::rnorm(G, 1, 0.7))
  mu <- outer(base, exp(stats::rnorm(n, 0, 0.3)))
  if (types > 1L) {
    for (k in seq_len(types)) {
      g <- (k - 1L) * markers + seq_len(markers)
      mu[g, type == k] <- mu[g, type == k] * fold
    }
  }
  x <- matrix(stats::rnbinom(length(mu), mu = mu, size = size), G, n,
              dimnames = list(paste0("g", seq_len(G)), paste0("c", seq_len(n))))
  list(x = x, type = type)
}

same_partition <- function(a, b) {
  t <- table(a, b)
  all(rowSums(t > 0) == 1L) && all(colSums(t > 0) == 1L)
}

test_that("overdispersed noise gives one cluster", {
  set.seed(11)
  s <- sim_counts(types = 1L, size = 5)
  fit <- cluster_cells(s$x, null_reps = 5, starts = 2)
  expect_s3_class(fit, "scsbm_clusters")
  expect_equal(unname(fit$cluster), rep(1L, ncol(s$x)))
  expect_named(fit$cluster, colnames(s$x))
  expect_equal(nrow(fit$tree), 1L)
  expect_false(fit$tree$divided)
})

test_that("clear cell types are recovered", {
  set.seed(12)
  s <- sim_counts(types = 3L, n = 150L)
  fit <- cluster_cells(s$x, null_reps = 5, starts = 2)
  keep <- fit$cluster > 0L
  expect_gt(mean(keep), 0.95)
  expect_true(same_partition(fit$cluster[keep], s$type[keep]))
  # tree: every cell's node is a leaf carrying its cluster
  expect_equal(fit$tree$cluster[fit$node], unname(fit$cluster))
  expect_equal(sum(fit$tree$divided), 2L)
  expect_output(print(fit), "3 clusters")
})

test_that("count splitting finds clear types and no structure in noise", {
  set.seed(13)
  s <- sim_counts(types = 2L, n = 160L, fold = 5)
  fit <- cluster_cells(s$x, test = "split", starts = 2)
  keep <- fit$cluster > 0L
  expect_true(same_partition(fit$cluster[keep], s$type[keep]))
  noise <- sim_counts(types = 1L, size = 5)
  expect_equal(length(unique(cluster_cells(noise$x, test = "split", starts = 2)$cluster)), 1L)
})

test_that("sparse and dense input agree, and gene selection is respected", {
  set.seed(14)
  s <- sim_counts(types = 2L, n = 100L)
  set.seed(1)
  a <- cluster_cells(s$x, null_reps = 4, starts = 2)
  set.seed(1)
  b <- cluster_cells(Matrix::Matrix(s$x, sparse = TRUE), null_reps = 4, starts = 2)
  expect_equal(a$cluster, b$cluster)
  expect_equal(a$tree$gain, b$tree$gain)
  d <- cluster_cells(s$x, genes = paste0("g", 21:60), null_reps = 4, starts = 2)
  expect_equal(d$genes, paste0("g", 21:60))
  # without the marker genes (g1..g20) there is nothing to find
  expect_equal(length(unique(d$cluster)), 1L)
  expect_equal(length(cluster_cells(s$x, n_genes = 30, null_reps = 4, starts = 2)$genes), 30L)
})

test_that("the null parameters match their dense definition", {
  set.seed(15)
  s <- sim_counts(types = 1L, n = 80L, G = 30L, size = 3)
  X <- Matrix::Matrix(t(s$x), sparse = TRUE)
  par <- scsbm:::.null_params(X)
  xm <- t(s$x)
  lib <- rowSums(xm)
  lo <- lib - xm
  mu <- sweep(lo, 2L, colSums(xm) / colSums(lo), "*")
  excess <- colSums((xm - mu)^2 - mu)
  theta <- ifelse(excess > 0, colSums(mu^2) / excess, Inf)
  expect_equal(unname(par$theta), pmax(unname(theta), 0.05))
  expect_equal(unname(par$lib), unname(lib))
  expect_equal(unname(par$p), unname(colSums(xm) / sum(xm)))
  # simulated noise keeps library sizes and gene proportions
  big <- list(lib = rep(2000, 400), p = par$p, theta = rep(5, 30))
  S <- scsbm:::.simulate_null(big, block = 3000)
  expect_equal(dim(S), c(400L, 30L))
  expect_equal(unname(Matrix::colSums(S) / sum(S)), unname(par$p), tolerance = 0.1)
  expect_equal(mean(Matrix::rowSums(S)), 2000, tolerance = 0.05)
})

test_that("thinned halves add up to the counts", {
  set.seed(16)
  s <- sim_counts(types = 1L, n = 50L, G = 20L)
  X <- scsbm:::.as_dgc(t(s$x))
  h <- scsbm:::.thin_counts(X, c(rep(4, 10), rep(Inf, 10)))
  expect_equal(as.matrix(h[[1L]] + h[[2L]]), as.matrix(X))
  expect_true(all(h[[1L]]@x > 0), all(h[[2L]]@x > 0))
})

test_that("input that is not raw counts is refused", {
  set.seed(17)
  s <- sim_counts(n = 40L, G = 20L)
  expect_error(cluster_cells(log1p(s$x)), "non-negative integers")
  expect_error(cluster_cells(-s$x), "non-negative integers")
  bad <- s$x
  bad[1, 1] <- NA
  expect_error(cluster_cells(bad), "missing")
  expect_error(cluster_cells(as.data.frame(s$x)), "data frame")
  expect_error(cluster_cells(s$x, genes = "nope"), "not found")
  expect_error(cluster_cells(s$x, alpha = 1.5), "alpha")
  expect_error(cluster_cells(s$x, null_reps = 1), "null_reps")
  dup <- s$x
  colnames(dup)[2] <- colnames(dup)[1]
  expect_error(cluster_cells(dup), "unique")
})

test_that("cells without counts are set aside with a warning", {
  set.seed(18)
  s <- sim_counts(types = 1L, n = 60L, G = 30L)
  s$x[, 5] <- 0
  expect_warning(fit <- cluster_cells(s$x, null_reps = 4, starts = 2), "no counts")
  expect_equal(unname(fit$cluster[5]), 0L)
  expect_true(all(fit$cluster[-5] == 1L))
})

test_that("a SingleCellExperiment is read from its counts assay", {
  skip_if_not_installed("SingleCellExperiment")
  set.seed(19)
  s <- sim_counts(types = 2L, n = 100L)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = s$x))
  set.seed(2)
  a <- cluster_cells(sce, null_reps = 4, starts = 2)
  set.seed(2)
  b <- cluster_cells(s$x, null_reps = 4, starts = 2)
  expect_equal(a$cluster, b$cluster)
  expect_error(cluster_cells(sce, assay = "logcounts"), "no assay")
})

test_that("a Seurat object is read from its counts layer", {
  skip_if_not_installed("SeuratObject")
  set.seed(20)
  s <- sim_counts(types = 2L, n = 100L)
  so <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(s$x, sparse = TRUE))
  set.seed(2)
  a <- cluster_cells(so, null_reps = 4, starts = 2)
  set.seed(2)
  b <- cluster_cells(s$x, null_reps = 4, starts = 2)
  expect_equal(a$cluster, b$cluster)
  expect_equal(a$genes, b$genes)
  expect_error(cluster_cells(so, assay = "data"), "no layer")
})

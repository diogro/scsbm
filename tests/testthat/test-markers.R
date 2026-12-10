# Genes x cells NB counts with `types` cell types; type k raises genes
# (k - 1) * 10 + 1:10 by `fold`.
sim_types <- function(n = 150L, G = 60L, types = 3L, fold = 4, size = 10) {
  type <- rep(seq_len(types), each = n %/% types)
  mu <- outer(exp(stats::rnorm(G, 1, 0.5)), rep(1, length(type)))
  for (k in seq_len(types)) {
    g <- (k - 1L) * 10L + 1:10
    mu[g, type == k] <- mu[g, type == k] * fold
  }
  x <- matrix(stats::rnbinom(length(mu), mu = mu, size = size), G, length(type),
              dimnames = list(paste0("g", seq_len(G)), paste0("c", seq_along(type))))
  list(x = x, type = type)
}

test_that("division statistics match their definition", {
  set.seed(21)
  x <- Matrix::Matrix(matrix(stats::rpois(200, 2), 20, 10), sparse = TRUE)
  part <- rep(c(2L, 5L), each = 10)
  s <- .division_stats(x, part, rep(1:2, 5))
  d <- as.matrix(x)
  k1 <- colSums(d[1:10, ])
  k2 <- colSums(d[11:20, ])
  expect_equal(s$rate_1, unname(1e4 * k1 / sum(k1)))
  expect_equal(s$detected_2, unname(colMeans(d[11:20, ] > 0)))
  expect_equal(s$lfc, unname(log2(((k1 + 0.5) / sum(k1)) / ((k2 + 0.5) / sum(k2)))))
  # Poisson log likelihood ratio of two shares against one
  ll <- function(k, mu) sum(stats::dpois(k, mu, log = TRUE))
  lr <- vapply(1:10, function(g) {
    p <- (k1[g] + k2[g]) / (sum(k1) + sum(k2))
    ll(c(k1[g], k2[g]), c(k1[g], k2[g])) - ll(c(k1[g], k2[g]), p * c(sum(k1), sum(k2)))
  }, numeric(1))
  expect_equal(s$score * s$dispersion, unname(lr), tolerance = 1e-8)
  # dispersion: Pearson estimate around each part's rate, with library sizes
  # that leave the gene out; never below 1
  disp <- vapply(1:10, function(g) {
    e <- 0
    for (rows in list(1:10, 11:20)) {
      lo <- rowSums(d[rows, ]) - d[rows, g]
      mu <- lo * sum(d[rows, g]) / sum(lo)
      e <- e + sum((d[rows, g] - mu)^2 - mu)
    }
    1 + max(e, 0) / (k1[g] + k2[g])
  }, numeric(1))
  expect_equal(s$dispersion, unname(disp), tolerance = 1e-8)
})

test_that("the score discounts overdispersed genes, and lfc ranking works", {
  set.seed(25)
  n <- 200L
  part <- rep(1:2, each = n / 2L)
  lib <- exp(stats::rnorm(n, 0, 0.2))
  # gene 1: abundant, overdispersed, 1.3-fold; gene 2: rare, 4-fold; the rest
  # do not differ (many of them, so that gene 1 does not move their shares)
  mu <- rbind(300 * lib * ifelse(part == 1L, 1.3, 1), 3 * lib * ifelse(part == 1L, 4, 1),
              matrix(20 * rep(lib, each = 300), 300))
  x <- matrix(stats::rnbinom(length(mu), mu = mu, size = c(2, 50, rep(20, 300))), nrow(mu))
  s <- .division_stats(Matrix::Matrix(t(x), sparse = TRUE), part, rep(1L, nrow(x)))
  expect_gt(s$dispersion[1], 20)
  expect_lt(s$dispersion[2], 2)
  expect_gt(s$score[2], s$score[1])
  expect_gt(s$score[1] * s$dispersion[1], s$score[2] * s$dispersion[2])   # Poisson order
  noise <- s$score[-(1:2)]
  expect_lt(stats::median(noise), 1)

  fit <- structure(list(
    tree = data.frame(node = 1:3, parent = c(NA, 1L, 1L), n_cells = c(n, 100L, 100L),
                      divided = c(TRUE, FALSE, FALSE), cluster = c(NA, 1L, 2L)),
    markers = cbind(data.frame(node = 1L, child_1 = 2L, child_2 = 3L,
                               gene = paste0("g", seq_len(nrow(x)))), s)),
    class = "scsbm_clusters")
  top <- division_markers(fit, n = 1, by = "lfc")
  expect_equal(top$gene[top$child == 2L], "g2")
  expect_true(all(division_markers(fit, n = 50, by = "lfc", min_score = 10)$score >= 10))
  expect_error(division_markers(fit, min_score = -1), "min_score")
})

test_that("markers and gene blocks follow the planted genes", {
  set.seed(22)
  s <- sim_types()
  fit <- cluster_cells(s$x, null_reps = 5, starts = 2)
  div <- fit$tree$node[fit$tree$divided]
  expect_equal(nrow(fit$markers), length(div) * nrow(s$x))
  expect_setequal(fit$markers$node, div)
  expect_true(all(fit$tree$parent[fit$markers$child_1] == fit$markers$node))

  m <- division_markers(fit, n = 5)
  expect_true(all(m$auc > 0.5))
  expect_true(all(m$rate_in > m$rate_out))
  expect_true(all(division_markers(fit, n = 5, by = "lfc")$lfc > 0))
  # markers of a part that is one cluster are that type's planted genes
  leaf <- m[!is.na(m$cluster) & m$cluster > 0L, ]
  for (cl in unique(leaf$cluster)) {
    type <- unique(s$type[fit$cluster == cl])
    expect_length(type, 1L)
    expect_true(all(leaf$gene[leaf$cluster == cl] %in% paste0("g", (type - 1L) * 10L + 1:10)))
  }
  expect_equal(nrow(division_markers(fit, n = 2, node = div[1L])), 4L)

  b <- gene_blocks(fit)
  expect_setequal(b$node, div)
  expect_equal(as.numeric(tapply(b$n_genes, b$node, sum)), rep(nrow(s$x), length(div)))
  expect_equal(as.numeric(tapply(b$share_1, b$node, sum)), rep(1, length(div)))
  # the first division has a block made of one type's planted genes
  root <- fit$markers[fit$markers$node == div[1L], ]
  planted <- (as.integer(sub("g", "", root$gene)) - 1L) %/% 10L
  purity <- tapply(planted, root$block, function(p) max(table(p)) / length(p))
  expect_true(any(purity == 1 & table(root$block) >= 8L))
})

test_that("a fit with no division has empty tables", {
  set.seed(23)
  x <- matrix(stats::rnbinom(60 * 80, mu = 3, size = 5), 60, 80)
  fit <- cluster_cells(x, null_reps = 5, starts = 2)
  expect_equal(nrow(fit$markers), 0L)
  expect_equal(nrow(division_markers(fit)), 0L)
  expect_equal(nrow(fit$cluster_markers), 0L)
  expect_equal(nrow(cluster_markers(fit)), 0L)
  expect_equal(nrow(gene_blocks(fit)), 0L)
  expect_error(division_markers(fit, node = 1L), "not a divided node")
  expect_error(division_markers(list()), "cluster_cells")
})

test_that("count splitting reports blocks for the genes it fitted", {
  set.seed(24)
  s <- sim_types(n = 160L, types = 2L, fold = 5)
  fit <- cluster_cells(s$x, test = "split", starts = 2)
  expect_true(any(fit$tree$divided))
  expect_gt(nrow(gene_blocks(fit)), 1L)
  expect_true(all(division_markers(fit, n = 3)$auc > 0.5))
  expect_gt(nrow(cluster_markers(fit, n = 3)), 0L)
})

test_that("the AUC is the Wilcoxon statistic of the cells' shares", {
  set.seed(26)
  x <- matrix(stats::rnbinom(40 * 12, mu = 1.5, size = 2), 40, 12)
  x[1, 1] <- 1   # no empty cell
  part <- rep(c(1L, 2L), c(15, 25))
  s <- .division_stats(Matrix::Matrix(x, sparse = TRUE), part, rep(1L, 12))
  share <- x / rowSums(x)
  w <- vapply(1:12, function(g) {
    suppressWarnings(stats::wilcox.test(share[part == 1L, g], share[part == 2L, g])$statistic)
  }, numeric(1)) / (15 * 25)
  expect_equal(s$auc, unname(w))
  x[, 3] <- 0
  expect_equal(.division_stats(Matrix::Matrix(x, sparse = TRUE), part, rep(1L, 12))$auc[3], 0.5)
})

test_that("cluster markers are each cluster's planted genes", {
  set.seed(27)
  s <- sim_types()
  fit <- cluster_cells(s$x, null_reps = 5, starts = 2)
  k <- setdiff(unique(fit$cluster), 0L)
  expect_equal(nrow(fit$cluster_markers), length(k) * nrow(s$x))
  for (by in c("auc", "lfc", "score")) {
    m <- cluster_markers(fit, n = 5, by = by)
    expect_equal(nrow(m), 5L * length(k))
    for (cl in k) {
      type <- unique(s$type[fit$cluster == cl])
      expect_true(all(m$gene[m$cluster == cl] %in% paste0("g", (type - 1L) * 10L + 1:10)))
    }
  }
  expect_true(all(cluster_markers(fit)$auc > 0.5))
  expect_equal(unique(cluster_markers(fit, n = 2, cluster = k[1L])$cluster), k[1L])
  expect_equal(cluster_markers(fit, n = 3)$n_cells, rep(as.integer(table(fit$cluster)[as.character(sort(k))]), each = 3))
  expect_error(cluster_markers(fit, cluster = 99L), "not a cluster")
  expect_error(cluster_markers(list()), "cluster_cells")
})

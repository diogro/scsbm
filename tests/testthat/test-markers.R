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
  expect_equal(s$score, unname(lr), tolerance = 1e-8)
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
  expect_true(all(m$lfc > 0))
  expect_true(all(m$rate_in > m$rate_out))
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
  expect_true(all(division_markers(fit, n = 3)$lfc > 0))
})

test_that("results do not depend on the number of workers", {
  skip_on_os("windows")
  set.seed(31)
  s <- sim_counts(types = 3L, n = 150L)
  set.seed(1)
  one <- cluster_cells(s$x, null_reps = 4, starts = 2, cores = 1)
  set.seed(1)
  two <- cluster_cells(s$x, null_reps = 4, starts = 2, cores = 3)
  expect_equal(one$cluster, two$cluster)
  expect_equal(one$tree, two$tree)
  expect_equal(one$markers, two$markers)
  expect_gt(max(one$cluster), 1L)
})

test_that("spare workers go to the largest tasks, within the total", {
  expect_equal(scsbm:::.core_budget(c(5, 3, 1), 2L), c(1L, 1L, 1L))
  b <- scsbm:::.core_budget(c(80, 15, 5), 16L)
  expect_equal(b, c(11L, 2L, 1L))
  expect_lte(sum(b), 16L)
  expect_equal(scsbm:::.core_budget(10, 8L), 8L)
})

test_that("the cluster log-likelihood is the NB log-likelihood up to a constant per cell", {
  set.seed(32)
  s <- sim_counts(types = 2L, n = 40L, G = 15L, markers = 5L)
  C <- scsbm:::.as_dgc(s$x)
  prof <- scsbm:::.cluster_profiles(Matrix::t(C), s$type)
  expect_equal(rowSums(prof$share), c(1, 1))
  expect_equal(prof$prior, c(0.5, 0.5))
  prof$theta[1:3] <- Inf
  ll <- scsbm:::.cluster_loglik(C, prof)
  lib <- colSums(s$x)
  direct <- sapply(1:2, function(k) {
    mu <- outer(prof$share[k, ], lib)
    d <- suppressWarnings(stats::dnbinom(s$x, mu = mu, size = prof$theta, log = TRUE))
    d[1:3, ] <- stats::dpois(s$x[1:3, ], mu[1:3, ], log = TRUE)
    colSums(d) + log(prof$prior[k])
  })
  expect_equal(ll[, 1] - ll[, 2], unname(direct[, 1] - direct[, 2]), tolerance = 1e-6)
})

test_that("a reference is clustered and the other cells are assigned", {
  set.seed(33)
  s <- sim_counts(types = 3L, n = 400L)
  fit <- cluster_cells(s$x, reference = 150, null_reps = 5, starts = 2)
  expect_equal(sum(fit$reference), 150L)
  expect_equal(fit$tree$n_cells[1L], 150L)
  expect_named(fit$reference, colnames(s$x))
  keep <- fit$cluster > 0L
  expect_gt(mean(keep), 0.95)
  expect_true(same_partition(fit$cluster[keep & fit$reference], s$type[keep & fit$reference]))
  # assigned cells: nearly all to the cluster of their type
  tab <- table(fit$cluster[keep], s$type[keep])
  expect_gt(sum(apply(tab, 2L, max)) / sum(tab), 0.97)
  expect_true(all(fit$margin[!fit$reference] >= 0))
  expect_gt(mean(fit$margin[fit$reference & keep] > 0), 0.95)
  expect_equal(fit$tree$cluster[fit$node[keep]], unname(fit$cluster[keep]))
  expect_equal(unique(fit$cluster_markers$n_cells[fit$cluster_markers$cluster == 1L]),
               sum(fit$cluster == 1L & fit$reference))
  expect_output(print(fit), "150 cells clustered, 250 assigned")
  # chosen reference cells, by name
  byname <- cluster_cells(s$x, reference = colnames(s$x)[1:150], null_reps = 5, starts = 2)
  expect_equal(which(byname$reference), 1:150, ignore_attr = TRUE)
  expect_error(cluster_cells(s$x, reference = c("c1", "nope")), "not found")
  expect_error(cluster_cells(s$x, reference = 2), "reference must be an integer")
})

test_that("assign_cells() carries clusters to new cells", {
  set.seed(34)
  s <- sim_counts(types = 2L, n = 300L)
  old <- 1:120
  fit <- cluster_cells(s$x[, old], null_reps = 5, starts = 2)
  expect_equal(max(fit$cluster), 2L)
  # genes in another order, extra genes, and a cell without counts
  new <- rbind(s$x[rev(rownames(s$x)), -old], extra = 5L)
  new[, 1L] <- 0L
  a <- assign_cells(fit, new)
  expect_equal(a$cell, colnames(new))
  expect_equal(a$cluster[1L], 0L)
  expect_true(is.na(a$margin[1L]))
  type_of <- tapply(s$type[old], fit$cluster, function(v) as.integer(names(which.max(table(v)))))
  expect_gt(mean(type_of[as.character(a$cluster[-1L])] == s$type[-old][-1L]), 0.97)
  # the cells of the fit get their own clusters back
  again <- assign_cells(fit, s$x[, old])
  expect_gt(mean(again$cluster == fit$cluster), 0.97)
  expect_equal(again$margin[again$cluster == fit$cluster],
               unname(fit$margin[again$cluster == fit$cluster]))
  expect_error(assign_cells(fit, s$x[1:20, ]), "lacks 40 of the 60 genes")
  expect_error(assign_cells(list(), s$x), "cluster_cells")
})

test_that("one cluster: every cell is assigned to it, without a margin", {
  set.seed(35)
  s <- sim_counts(types = 1L, size = 5, n = 150L)
  fit <- cluster_cells(s$x, reference = 80, null_reps = 5, starts = 2)
  expect_equal(unname(fit$cluster), rep(1L, 150L))
  expect_true(all(is.na(fit$margin)))
})

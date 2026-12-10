# The divisive clustering with a matched-noise null used by
# calib-matched-null.R (simulated data) and calib-onek1k.R (real data); see
# calib-matched-null.R for the procedure. Needs rgraphtool >= 0.9.0 and
# Matrix attached.

NULL_REPS <- 10L
ALPHA <- 0.05
STARTS <- 2L
STARTS_TWO <- 4L
TOP_GENES <- 5L
MIN_CELLS <- 10L
MIN_HALF <- 5L
N_PERM <- 50L
MAX_DEPTH <- 8L

# ---------------------------------------------------------------------------
# Matched noise

# Library sizes, gene proportions and per-gene NB sizes (moment estimates:
# E[(x - mu)^2] = mu + mu^2 / theta) of a cells x genes count matrix, as if
# its cells were one type. Each gene's mean is scaled by the cell's library
# size without that gene: a gene holding a large share of the counts inflates
# the library sizes of the cells where it is high, which shrinks its
# residuals and overestimates its NB size (4.6 for a true 3 for a gene with
# 17% of the counts). Too quiet a null for the most expressed genes, which
# drive the split, made the test call noise structured.
# With `groups`, the dispersions are estimated around each group's own gene
# proportions; the null still has one set of proportions.
nb_null_params <- function(X, groups = NULL) {
  xm <- as.matrix(X)
  lib <- rowSums(xm)
  p <- colSums(xm) / sum(xm)
  lo <- lib - xm
  mu_d <- if (is.null(groups)) {
    sweep(lo, 2L, colSums(xm) / colSums(lo), "*")
  } else {
    rate <- rowsum(xm, groups) / rowsum(lo, groups)
    lo * rate[match(groups, rownames(rate)), , drop = FALSE]
  }
  mu_d[!is.finite(mu_d)] <- 0
  excess <- colSums((xm - mu_d)^2 - mu_d)
  theta <- ifelse(excess > 0, colSums(mu_d^2) / excess, Inf)
  list(lib = lib, p = p, theta = pmax(theta, 0.05))
}

simulate_null <- function(par) {
  mu <- outer(par$lib, par$p)
  th <- matrix(par$theta, nrow(mu), ncol(mu), byrow = TRUE)
  x <- ifelse(is.infinite(th), rpois(length(mu), mu),
              rnbinom(length(mu), mu = mu, size = pmin(th, 1e12)))
  X <- Matrix(matrix(x, nrow(mu), ncol(mu)), sparse = TRUE)
  X[, colSums(X) > 0, drop = FALSE]
}

# ---------------------------------------------------------------------------
# Split statistic

fit_flat <- function(X, B_cells, nruns = STARTS, init_blocks = NULL) {
  minimize_bipartite_blockmodel_dl(
    X, weight_mode = "count", edge_prior = "unipartite",
    B_row_range = c(B_cells, B_cells), nruns = nruns, init_blocks = init_blocks,
    dim_labels = c("cell", "gene"))
}

# Description length of a fitted state with its cell partition replaced.
dl_with_cells <- function(st, cells) {
  b <- st$blocks
  b[st$type == 0L] <- cells
  bipartite_description_length(bipartite_block_state(
    st$graph, blocks = b, eweight = "count", edge_prior = "unipartite"))
}

# Warm starts for the two-block fit (cells, then genes):
#   - cells split by the sign of the first principal component of
#     log-normalised counts, genes in one block;
#   - for each of the TOP_GENES most expressed genes, cells split at that
#     gene's median normalised count, with the gene alone in its block.
#     Under NB noise a highly expressed gene varies more than Poisson across
#     cells, and the best two-block fit is often exactly this split; random
#     starts rarely find it, which made the test compare a found split in the
#     data with unfound ones in the noise.
warm_starts <- function(X) {
  xm <- as.matrix(X)
  lib <- rowSums(xm)
  Y <- log1p(xm / lib * 1e4)
  pc1 <- stats::prcomp(Y, center = TRUE, rank. = 1L)$x[, 1L]
  out <- list(c(ifelse(pc1 > 0, 1L, 2L), rep(3L, ncol(X))))
  for (g in order(colSums(xm), decreasing = TRUE)[seq_len(min(TOP_GENES, ncol(X)))]) {
    r <- xm[, g] / lib
    cells <- ifelse(r > stats::median(r), 1L, 2L)
    if (length(unique(cells)) < 2L) next
    genes <- rep(3L, ncol(X))
    genes[g] <- 4L
    out[[length(out) + 1L]] <- c(cells, genes)
  }
  out
}

# The gain of the best two-block cell partition over one cell block. The
# two-block fit takes the best of STARTS_TWO random starts and the warm
# starts; random starts alone often stall at a one-cell split. The one-block
# description length is the better of the one-block fit and the two-block
# fit's gene partition with the cells merged, so a failed one-block search
# cannot inflate the gain.
split_gain <- function(X) {
  one <- fit_flat(X, 1L)
  two <- fit_flat(X, 2L, nruns = STARTS_TWO)
  for (init in warm_starts(X)) {
    warm <- fit_flat(X, 2L, nruns = 1L, init_blocks = init)
    if (warm$fit$description_length < two$fit$description_length) two <- warm
  }
  dl_one <- min(one$fit$description_length,
                dl_with_cells(two, rep(1L, sum(two$type == 0L))))
  list(gain = dl_one - two$fit$description_length,
       cells = bipartite_membership(two)[[1L]], one = one, two = two)
}

# One test. A split is accepted only if
#   - the two-block fit is shorter than the one-block fit (gain > 0): when the
#     SBM itself prefers one block there is nothing to test. On Poisson noise
#     the best "split" moves one cell and costs about 45 nats, in data and
#     null alike; comparing two such negative gains accepted splits by a few
#     nats;
#   - the gain is significant against the null gains. Under NB noise these
#     are positive and right-skewed, so they are fitted by a gamma
#     distribution (by moments), or by a normal if any of them is not
#     positive.
# The null is simulated only when the gain is positive.
# A half with fewer than MIN_HALF cells is not a cluster: divisive() sets
# its cells aside as outliers (label 0) and goes on with the other half.
# Refusing such splits instead let two odd cells hide a real split of the
# other 598 (OneK1K NK cells).
test_split <- function(X, dispersion, alpha) {
  obs <- split_gain(X)
  out <- list(split = FALSE, cells = obs$cells, gain = obs$gain, p = 1, alpha = alpha,
              threshold = 0, null_reps = 0L)
  if (obs$gain <= 0 || length(unique(obs$cells)) < 2L) {
    return(out)
  }
  par <- nb_null_params(X, if (dispersion == "within") obs$cells else NULL)
  null_gain <- vapply(seq_len(NULL_REPS), function(k) split_gain(simulate_null(par))$gain,
                      numeric(1))
  m <- mean(null_gain)
  s <- stats::sd(null_gain)
  if (all(null_gain > 0) && s > 0) {
    shape <- m^2 / s^2
    rate <- m / s^2
    out$p <- stats::pgamma(obs$gain, shape, rate, lower.tail = FALSE)
    out$threshold <- stats::qgamma(1 - alpha, shape, rate)
  } else {
    out$p <- if (s > 0) stats::pnorm(obs$gain, m, s, lower.tail = FALSE) else as.numeric(obs$gain <= m)
    out$threshold <- max(0, m + stats::qnorm(1 - alpha) * s)
  }
  out$split <- out$p < alpha
  out$null_reps <- NULL_REPS
  out
}

# ---------------------------------------------------------------------------
# Count splitting (Neufeld et al. 2024): the alternative to simulating a null

# Thin a count matrix into two independent halves. For NB counts with size
# theta, X1 | X ~ BetaBinomial(X, eps * theta, (1 - eps) * theta) makes X1
# and X - X1 independent NB counts; Poisson genes (theta = Inf) are thinned
# binomially. The halves are independent only as far as theta is right.
thin_counts <- function(X, theta, eps = 0.5) {
  t <- Matrix::mat2triplet(X, uniqT = TRUE)
  th <- theta[t$j]
  p <- ifelse(is.finite(th), stats::rbeta(length(th), eps * pmin(th, 1e8), (1 - eps) * pmin(th, 1e8)), eps)
  x1 <- stats::rbinom(length(t$x), t$x, p)
  mk <- function(x) Matrix::sparseMatrix(i = t$i[x > 0], j = t$j[x > 0], x = as.numeric(x[x > 0]), dims = dim(X))
  list(mk(x1), mk(t$x - x1))
}

# One test by count splitting: find the best two-block split on one half of
# the counts, and test it on the other half, where the cell labels are
# independent of the counts if there is no structure. The statistic is the
# description length of the test half under the split (gene blocks from the
# training half); its null is the same with the cell labels permuted
# (N_PERM times, normal fit). No count matrix is simulated and nothing is
# refitted. Requiring instead that the split shorten the test half's
# description (gain > 0) was calibrated but weak: a balanced split of 1000
# cells costs about 700 nats to state, which the matched null cancels and a
# plain MDL comparison on half the counts does not (ARI 0.59 against 0.99
# at lfc 1, NB size 30).
test_split_cs <- function(X, alpha) {
  out <- list(split = FALSE, cells = rep(1L, nrow(X)), gain = NA_real_, p = NA_real_,
              alpha = alpha, threshold = 0, null_reps = 0L)
  h <- thin_counts(X, nb_null_params(X)$theta)
  genes <- Matrix::colSums(h[[1L]]) > 0 & Matrix::colSums(h[[2L]]) > 0
  cells <- Matrix::rowSums(h[[1L]][, genes]) > 0 & Matrix::rowSums(h[[2L]][, genes]) > 0
  if (sum(cells) < MIN_CELLS || sum(genes) < 2L) return(out)
  X1 <- h[[1L]][cells, genes, drop = FALSE]
  X2 <- h[[2L]][cells, genes, drop = FALSE]
  train <- split_gain(X1)
  out$train_gain <- train$gain
  if (train$gain <= 0 || length(unique(train$cells)) < 2L) {
    out$gain <- train$gain
    return(out)
  }
  one2 <- fit_flat(X2, 1L)
  dl <- function(blocks) bipartite_description_length(bipartite_block_state(
    one2$graph, blocks = blocks, eweight = "count", edge_prior = "unipartite"))
  merged <- train$two$blocks
  merged[train$two$type == 0L] <- 1L
  blocks <- train$two$blocks
  is_cell <- train$two$type == 0L
  dl_obs <- dl(blocks)
  dl_perm <- vapply(seq_len(N_PERM), function(k) {
    b <- blocks
    b[is_cell] <- sample(blocks[is_cell])
    dl(b)
  }, numeric(1))
  out$gain <- min(one2$fit$description_length, dl(merged)) - dl_obs
  out$p <- stats::pnorm(dl_obs, mean(dl_perm), stats::sd(dl_perm))
  out$threshold <- out$gain - (mean(dl_perm) + stats::qnorm(alpha) * stats::sd(dl_perm) - dl_obs)
  out$split <- out$p < alpha
  # cells empty in a half join the larger block
  lab <- rep(as.integer(names(which.max(table(train$cells)))), nrow(X))
  lab[cells] <- train$cells
  out$cells <- lab
  out
}

divisive <- function(X, dispersion = c("pooled", "within"), test = c("null", "split")) {
  dispersion <- match.arg(dispersion)
  test <- match.arg(test)
  labels <- integer(nrow(X))
  tests <- list()
  next_label <- 0L
  visit <- function(idx, depth) {
    Xn <- X[idx, , drop = FALSE]
    Xn <- Xn[, colSums(Xn) > 0, drop = FALSE]
    if (length(idx) >= MIN_CELLS && depth < MAX_DEPTH) {
      alpha <- ALPHA * (length(idx) - 1) / (nrow(X) - 1)
      t <- if (test == "null") test_split(Xn, dispersion, alpha) else test_split_cs(Xn, alpha)
      tests[[length(tests) + 1L]] <<- data.frame(depth = depth, n = length(idx),
                                                 gain = t$gain, threshold = t$threshold,
                                                 p = t$p, alpha = t$alpha, split = t$split)
      if (t$split) {
        for (h in sort(unique(t$cells))) {
          half <- idx[t$cells == h]
          if (length(half) >= MIN_HALF) visit(half, depth + 1L)
        }
        return(invisible())
      }
    }
    next_label <<- next_label + 1L
    labels[idx] <<- next_label
  }
  visit(seq_len(nrow(X)), 0L)
  list(labels = labels, tests = do.call(rbind, tests))
}

fit_nested_gpa <- function(X) {
  st <- minimize_nested_bipartite_blockmodel_dl(
    X, weight_mode = "count", edge_prior = "unipartite", nruns = 3L,
    dim_labels = c("cell", "gene"))
  bipartite_membership(st, level = 1L)[[1L]]
}

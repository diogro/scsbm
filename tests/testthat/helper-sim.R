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


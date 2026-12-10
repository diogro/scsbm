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

# sc-SHC (Grabski, Street & Irizarry 2023) for calib-scshc.R: the method as
# its authors ship it, and its statistic and null taken apart so that each
# can be crossed with scsbm's.
#
# Needs the package scSHC (0.1.0, https://github.com/igrabski/sc-SHC, not on
# CRAN) and scsbm. The pieces use scSHC's internal functions
# (reduce_dimension, ward_linkage, poisson_dispersion_stats, fit_model,
# generate_null) so that they are sc-SHC's own code, not a reimplementation.
# They may break with another version of scSHC.
#
# sc-SHC works on dense genes x cells matrices (it takes the covariance of
# the genes). That is its design and is kept here. scsbm's own matrices
# (cells x genes) stay sparse.

need_scshc <- function() {
  if (!requireNamespace("scSHC", quietly = TRUE)) {
    stop("the package scSHC is needed: remotes::install_github(\"igrabski/sc-SHC\")")
  }
  if (utils::packageVersion("scSHC") != "0.1.0") {
    warning("written against scSHC 0.1.0, found ", utils::packageVersion("scSHC"))
  }
}

# Genes x cells with names, as scSHC wants, from cells x genes.
as_gxc <- function(X) {
  G <- Matrix::t(X)
  if (is.null(rownames(G))) rownames(G) <- paste0("g", seq_len(nrow(G)))
  if (is.null(colnames(G))) colnames(G) <- paste0("c", seq_len(ncol(G)))
  G
}

# ---------------------------------------------------------------------------
# The method as shipped

# scSHC() at its defaults on G (genes x cells). The one departure: with
# fewer than `num_features` genes all of them are used, because scSHC
# indexes the first `num_features` of the ranked genes. One process.
# Returns integer labels in the order of the cells.
run_scshc <- function(G, alpha = 0.05, num_features = 2500L, num_PCs = 30L, batch = NULL) {
  need_scshc()
  G <- G[Matrix::rowSums(G) > 0, , drop = FALSE]
  r <- scSHC::scSHC(G, batch = batch, alpha = alpha, num_features = min(num_features, nrow(G)),
                    num_PCs = num_PCs, parallel = FALSE, cores = 1)
  as.integer(r[[1L]][colnames(G)])
}

# ---------------------------------------------------------------------------
# The pieces, for one test of all the cells (the root of the tree)

# sc-SHC's statistic: cells on the PCs of the Poisson deviance residuals,
# Ward tree cut in two, Ward linkage between the two parts.
scshc_stat <- function(G, num_PCs = 30L) {
  k <- min(num_PCs, nrow(G) - 1L)
  gm <- scSHC:::reduce_dimension(G, rep("1", ncol(G)), k)[[2L]]
  part <- stats::cutree(stats::hclust(stats::dist(gm), method = "ward.D"), 2L)
  if (min(table(part)) < 2L) return(0)
  scSHC:::ward_linkage(gm, part)
}

# sc-SHC's null fitted to G: Poisson log-normal counts with the covariance
# of the overdispersed ("on") genes kept at rank `num_PCs`, Poisson for the
# others. Every cell has the same expected counts: library size enters only
# through the covariance.
scshc_null_fit <- function(G, num_PCs = 30L) {
  batch <- rep("1", ncol(G))
  phi <- scSHC:::poisson_dispersion_stats(G)
  on <- which(stats::pnorm(phi, lower.tail = FALSE) < 0.05 & Matrix::rowSums(G) != 0)
  # generate_null() indexes with -on_genes, which selects nothing when no
  # gene is on. The model is then Poisson with the gene means.
  if (length(on) < 3L) return(list(poisson = Matrix::rowMeans(G), n = ncol(G)))
  list(params = scSHC:::fit_model(G, on, batch, num_PCs), on = on, batch = batch)
}

# One draw from that null, cells x genes and sparse, empty cells and genes
# dropped. generate_null() draws at most 1000 cells.
scshc_null_draw <- function(G, fit) {
  S <- if (!is.null(fit$poisson)) {
    matrix(stats::rpois(length(fit$poisson) * fit$n, fit$poisson), length(fit$poisson), fit$n)
  } else {
    scSHC:::generate_null(G, fit$params, fit$on, fit$batch)[[1L]]
  }
  S <- Matrix::Matrix(t(unname(S)), sparse = TRUE)
  S[Matrix::rowSums(S) > 0, Matrix::colSums(S) > 0, drop = FALSE]
}

# The four tests of "more than one cluster in X" (cells x genes, sparse):
# each statistic against each null, on the same `reps` noise replicates per
# null. Each statistic keeps its own decision rule.
#   sbm    description-length gain of the best two-block division
#          (scsbm:::.split_gain). Divided if the gain is positive and
#          significant against a gamma fitted to the null gains
#          (scsbm:::.null_decision).
#   scshc  scshc_stat(). Divided if significant against a normal fitted to
#          the null statistics (maximum likelihood, as scSHC's fitdistr).
#   nb     scsbm's null (scsbm:::.null_params, .simulate_null).
#   pln    sc-SHC's null (scshc_null_fit, scshc_null_draw).
# sc-SHC goes on from 10 to 50 replicates when p is within a factor of 10
# of alpha. Here both statistics get the same fixed number.
root_tests <- function(X, reps = 10L, alpha = 0.05, starts = 4L, num_PCs = 30L) {
  need_scshc()
  G <- as_gxc(X)
  stat <- function(S) {
    c(sbm = scsbm:::.split_gain(S, starts)$gain, scshc = scshc_stat(Matrix::t(S), num_PCs))
  }
  obs <- stat(X)
  nb <- scsbm:::.null_params(X)
  pln <- scshc_null_fit(G, num_PCs)
  null <- list(
    nb = vapply(seq_len(reps), function(i) stat(scsbm:::.simulate_null(nb)), numeric(2)),
    pln = vapply(seq_len(reps), function(i) stat(scshc_null_draw(G, pln)), numeric(2)))
  out <- list()
  for (nm in names(null)) {
    g <- null[[nm]]["sbm", ]
    d <- scsbm:::.null_decision(obs[["sbm"]], g, alpha)
    out[[paste0("sbm_", nm)]] <- data.frame(
      statistic = "sbm", null = nm, value = obs[["sbm"]], null_mean = mean(g), null_sd = stats::sd(g),
      p = d$p, divided = obs[["sbm"]] > 0 && d$divided)
    w <- null[[nm]]["scshc", ]
    p <- stats::pnorm(obs[["scshc"]], mean(w), sqrt(mean((w - mean(w))^2)), lower.tail = FALSE)
    out[[paste0("scshc_", nm)]] <- data.frame(
      statistic = "scshc", null = nm, value = obs[["scshc"]], null_mean = mean(w),
      null_sd = stats::sd(w), p = p, divided = p < alpha)
  }
  do.call(rbind, out)
}

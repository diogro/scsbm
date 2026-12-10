# The neighbour-graph pipeline of schist (Morelli et al. 2021), fitted by
# rgraphtool: log-normalised counts -> principal components -> k-nearest-
# neighbour graph -> nested SBM; Leiden on the same graph; and the paper's
# control, the SBM on the graph with its edges shuffled and degrees kept.
# Used by calib-noise.R and calib-onek1k-knn.R. Needs rgraphtool >= 0.9.0;
# fit_leiden() needs igraph.

knn_from_counts <- function(X, n_pcs = 20L, k = 15L) {
  lib <- rowSums(X)
  Y <- log1p(as.matrix(X) / lib * 1e4)
  Y <- Y[, apply(Y, 2, stats::var) > 0, drop = FALSE]
  pcs <- stats::prcomp(Y, center = TRUE, scale. = TRUE, rank. = n_pcs)$x
  knn_graph(pcs, k = k)
}

fit_knn_sbm <- function(g, starts = 3L) {
  best <- NULL
  best_dl <- Inf
  for (s in seq_len(starts)) {
    st <- minimize_nested_blockmodel_dl(g)
    dl <- nested_description_length(st)
    if (dl < best_dl) {
      best <- st
      best_dl <- dl
    }
  }
  depth <- length(nested_levels(best))
  lapply(seq_len(depth) - 1L, function(l) nested_project(best, l))
}

shuffle_graph <- function(g) {
  e <- graph_edges(g)
  stubs <- sample(c(e[, 1L], e[, 2L]))
  half <- length(stubs) / 2
  gs <- graph_create(graph_num_vertices(g), directed = FALSE)
  graph_add_edges(gs, cbind(stubs[seq_len(half)], stubs[half + seq_len(half)]))
  gs
}

fit_leiden <- function(g) {
  ig <- as_igraph(g, include_properties = FALSE)
  cl <- igraph::cluster_leiden(ig, objective_function = "modularity",
                               resolution = 1, n_iterations = -1)
  list(as.integer(igraph::membership(cl)))
}

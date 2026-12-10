#' Genes that mark each division or cluster
#'
#' `division_markers()` lists, for every accepted division of
#' [cluster_cells()], the genes that differ most between its two parts, under
#' the part where they are higher. `cluster_markers()` lists the genes that
#' are higher in each cluster than in all other cells, the comparison that
#' Seurat's `FindAllMarkers()` and scran's `scoreMarkers()` make.
#'
#' Three statistics can rank the genes (`by`):
#'
#' - `"auc"` (default): the chance that a cell of this part or cluster has a
#'   larger share of its counts in the gene than a cell of the other, with
#'   ties counting half. It is the Wilcoxon rank-sum statistic on a 0 to 1
#'   scale: 0.5 is no difference and 1 is complete separation. It does not
#'   depend on how abundant the gene is. A gene seen in few cells stays near
#'   0.5 however specific it is, because most cells tie at zero.
#' - `"lfc"`: the log2 ratio of the gene's share of the counts, among genes
#'   with a `score` of at least `min_score`. It favours genes nearly absent
#'   from one side, including the sparse ones that the AUC ranks low.
#' - `"score"`: the nats saved by giving the gene its own share of the
#'   counts on each side (a Poisson likelihood ratio), divided by the gene's
#'   `dispersion`, its variance over its Poisson variance within the sides.
#'   It grows with the number of counts behind a difference.
#'
#' These numbers describe a division or a cluster; they do not test genes,
#' and there are no p-values. The clusters were chosen on the same counts, so
#' a test of their genes on those counts would call genes different in pure
#' noise. `fit$markers` and `fit$cluster_markers` hold the statistics of
#' every gene.
#'
#' @param fit An `scsbm_clusters` object from [cluster_cells()].
#' @param n Genes listed per part or cluster.
#' @param node Nodes of `fit$tree` to report; `NULL` for every division.
#' @param cluster Clusters to report; `NULL` for all.
#' @param by Rank genes by `"auc"`, `"lfc"` or `"score"`.
#' @param min_score Lowest score of a listed gene when `by = "lfc"`.
#'
#' @return A data frame with one row per listed gene. `division_markers()`
#' starts with `node` (the divided node), `child` (the part where the gene
#' is higher), that part's `cluster` (`NA` if it was divided again, `0` for
#' outliers), `n_cells`, `gene` and its `block` in the division's fit (see
#' [gene_blocks()]); `cluster_markers()` starts with `cluster`, `n_cells`
#' and `gene`. Both then give
#' - `auc` and `lfc`, this part or cluster over the other cells;
#' - `rate_in`, `rate_out`: counts per 10,000 inside and outside;
#' - `detected_in`, `detected_out`: fraction of cells with a count;
#' - `dispersion` and `score`, as above.
#'
#' @examples
#' set.seed(1)
#' type <- rep(1:2, each = 60)
#' mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 120))
#' mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
#' x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 120,
#'             dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))
#' fit <- cluster_cells(x, null_reps = 5, starts = 2)
#' cluster_markers(fit, n = 5)
#' division_markers(fit, n = 5, by = "lfc")
#' gene_blocks(fit)
#' @export
division_markers <- function(fit, n = 10L, node = NULL, by = c("auc", "lfc", "score"),
                             min_score = 5) {
  by <- match.arg(by)
  m <- .markers_of(fit, node)
  .check_marker_args(n, min_score)
  tree <- fit$tree
  out <- lapply(split(m, m$node), function(d) {
    do.call(rbind, lapply(1:2, function(s) {
      e <- .top_genes(d, s, n, by, min_score)
      child <- if (s == 1L) e$child_1 else e$child_2
      cbind(data.frame(node = e$node, child = child, cluster = tree$cluster[child],
                       n_cells = tree$n_cells[child], gene = e$gene, block = e$block),
            .side_stats(e, s))
    }))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) {
    out <- cbind(data.frame(node = integer(0), child = integer(0), cluster = integer(0),
                            n_cells = integer(0), gene = character(0), block = integer(0)),
                 .side_stats(m, 1L))
  }
  rownames(out) <- NULL
  out
}

#' @rdname division_markers
#' @export
cluster_markers <- function(fit, n = 10L, cluster = NULL, by = c("auc", "lfc", "score"),
                            min_score = 5) {
  by <- match.arg(by)
  if (!inherits(fit, "scsbm_clusters")) stop("fit must come from cluster_cells()", call. = FALSE)
  m <- fit$cluster_markers
  if (is.null(m)) {
    stop("fit has no cluster statistics: refit with this version of scsbm", call. = FALSE)
  }
  .check_marker_args(n, min_score)
  if (!is.null(cluster)) {
    bad <- setdiff(cluster, setdiff(unique(fit$cluster), 0L))
    if (length(bad)) stop("not a cluster: ", paste(bad, collapse = ", "), call. = FALSE)
    m <- m[m$cluster %in% cluster, , drop = FALSE]
  }
  out <- lapply(split(m, m$cluster), function(d) {
    e <- .top_genes(d, 1L, n, by, min_score)
    cbind(e[, c("cluster", "n_cells", "gene")], .side_stats(e, 1L))
  })
  out <- do.call(rbind, out)
  if (is.null(out)) out <- cbind(m[, c("cluster", "n_cells", "gene")], .side_stats(m, 1L))
  rownames(out) <- NULL
  out
}

.check_marker_args <- function(n, min_score) {
  .check_count_arg(n, "n", lower = 1)
  if (!is.numeric(min_score) || length(min_score) != 1L || is.na(min_score) || min_score < 0) {
    stop("min_score must be a non-negative number", call. = FALSE)
  }
  invisible(TRUE)
}

# The `n` top genes of side `s` (1 or 2) of the statistics `d`. A gene is on
# the side where the ranking statistic puts it: the AUC for by = "auc", the
# log ratio otherwise.
.top_genes <- function(d, s, n, by, min_score) {
  if (by == "lfc") d <- d[d$score >= min_score, , drop = FALSE]
  high <- if (by == "auc") d$auc > 0.5 else d$lfc > 0
  low <- if (by == "auc") d$auc < 0.5 else d$lfc < 0
  d <- d[if (s == 1L) high else low, , drop = FALSE]
  rank <- switch(by, auc = abs(d$auc - 0.5), lfc = abs(d$lfc), score = d$score)
  d[order(rank, decreasing = TRUE)[seq_len(min(n, nrow(d)))], , drop = FALSE]
}

# Statistics of `e` as seen from side `s`.
.side_stats <- function(e, s) {
  o <- 3L - s
  data.frame(
    auc = if (s == 1L) e$auc else 1 - e$auc, lfc = if (s == 1L) e$lfc else -e$lfc,
    rate_in = e[[paste0("rate_", s)]], rate_out = e[[paste0("rate_", o)]],
    detected_in = e[[paste0("detected_", s)]], detected_out = e[[paste0("detected_", o)]],
    dispersion = e$dispersion, score = e$score)
}

#' Gene blocks of each division
#'
#' The fit that divides a node groups the genes as well as the cells: genes
#' in one block are used alike by the two parts. `gene_blocks()` lists the
#' blocks of every accepted division with what each does across the parts.
#' A block whose share differs between the parts is a set of genes that
#' moves together; a block with equal shares is unchanged by the division.
#'
#' With `test = "split"` the division is fitted on half of the counts, and
#' genes with no counts in one of the halves have no block.
#'
#' @inheritParams division_markers
#' @param n Genes named per block, by decreasing score.
#'
#' @return A data frame with one row per division and gene block: `node`,
#'   `block`, `n_genes`, the block's share of the counts in each part
#'   (`share_1`, `share_2`, as fractions; the parts are `child_1` and
#'   `child_2`), `lfc` (log2 of `share_1 / share_2`), `score` (the sum of
#'   its genes' scores; see [division_markers()]) and `genes` (the
#'   `n` highest-scoring genes). Rows are ordered by score within a node.
#' @export
gene_blocks <- function(fit, n = 5L, node = NULL) {
  m <- .markers_of(fit, node)
  .check_count_arg(n, "n", lower = 1)
  m <- m[!is.na(m$block), , drop = FALSE]
  out <- lapply(split(m, m$node), function(d) {
    rows <- lapply(split(d, d$block), function(b) {
      top <- b$gene[order(b$score, decreasing = TRUE)[seq_len(min(n, nrow(b)))]]
      data.frame(node = b$node[1L], child_1 = b$child_1[1L], child_2 = b$child_2[1L],
                 block = b$block[1L], n_genes = nrow(b),
                 share_1 = sum(b$rate_1) / 1e4, share_2 = sum(b$rate_2) / 1e4,
                 lfc = log2(sum(b$rate_1) / sum(b$rate_2)), score = sum(b$score),
                 genes = paste(top, collapse = " "))
    })
    r <- do.call(rbind, rows)
    r[order(r$score, decreasing = TRUE), , drop = FALSE]
  })
  out <- do.call(rbind, out)
  if (is.null(out)) {
    out <- data.frame(node = integer(0), child_1 = integer(0), child_2 = integer(0),
                      block = integer(0), n_genes = integer(0), share_1 = numeric(0),
                      share_2 = numeric(0), lfc = numeric(0), score = numeric(0),
                      genes = character(0))
  }
  rownames(out) <- NULL
  out
}

.markers_of <- function(fit, node) {
  if (!inherits(fit, "scsbm_clusters")) {
    stop("fit must come from cluster_cells()", call. = FALSE)
  }
  m <- fit$markers
  if (is.null(m)) stop("fit has no gene statistics: refit with this version of scsbm", call. = FALSE)
  if (!is.null(node)) {
    bad <- setdiff(node, fit$tree$node[fit$tree$divided])
    if (length(bad)) {
      stop("not a divided node: ", paste(bad, collapse = ", "), call. = FALSE)
    }
    m <- m[m$node %in% node, , drop = FALSE]
  }
  m
}

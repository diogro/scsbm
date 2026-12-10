#' Genes that mark each division
#'
#' For every accepted division of [cluster_cells()], the genes that differ
#' most between its two parts, listed under the part where they are higher.
#'
#' The genes are ranked by `score`: the nats saved by giving the gene its own
#' share of the counts in each part instead of one share for both (a Poisson
#' likelihood ratio), so a gene scores high when it is both abundant and
#' different. The scores of all genes add up to roughly what the division
#' explains, and can be set against the `gain` in `fit$tree`.
#'
#' These numbers describe a division; they do not test genes. The division
#' was chosen on the same counts, so a test of its two parts on those counts
#' would call genes different in pure noise. `fit$markers` holds the same
#' statistics for every gene of every division.
#'
#' @param fit An `scsbm_clusters` object from [cluster_cells()].
#' @param n Genes listed per part.
#' @param node Nodes of `fit$tree` to report; `NULL` for every division.
#'
#' @return A data frame with one row per gene and part:
#' - `node`: the divided node, and `child`: the part where the gene is
#'   higher, with its `cluster` (`NA` if the part was divided again, `0` for
#'   outliers) and `n_cells`.
#' - `gene` and its `block`: the gene block it had in the division's fit
#'   (see [gene_blocks()]).
#' - `lfc`: log2 ratio of the gene's share of the counts, this part over the
#'   other.
#' - `rate_in`, `rate_out`: counts per 10,000 in this part and the other.
#' - `detected_in`, `detected_out`: fraction of cells with a count.
#' - `score`: nats, as above.
#'
#' @examples
#' set.seed(1)
#' type <- rep(1:2, each = 60)
#' mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 120))
#' mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
#' x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 120,
#'             dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))
#' fit <- cluster_cells(x, null_reps = 5, starts = 2)
#' division_markers(fit, n = 5)
#' gene_blocks(fit)
#' @export
division_markers <- function(fit, n = 10L, node = NULL) {
  m <- .markers_of(fit, node)
  .check_count_arg(n, "n", lower = 1)
  tree <- fit$tree
  out <- lapply(split(m, m$node), function(d) {
    sides <- lapply(1:2, function(s) {
      up <- if (s == 1L) d$lfc > 0 else d$lfc < 0
      e <- d[up, , drop = FALSE]
      e <- e[order(e$score, decreasing = TRUE)[seq_len(min(n, nrow(e)))], , drop = FALSE]
      child <- if (s == 1L) e$child_1 else e$child_2
      o <- 3L - s
      data.frame(
        node = e$node, child = child, cluster = tree$cluster[child],
        n_cells = tree$n_cells[child], gene = e$gene, block = e$block,
        lfc = if (s == 1L) e$lfc else -e$lfc,
        rate_in = e[[paste0("rate_", s)]], rate_out = e[[paste0("rate_", o)]],
        detected_in = e[[paste0("detected_", s)]], detected_out = e[[paste0("detected_", o)]],
        score = e$score)
    })
    do.call(rbind, sides)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) out <- .division_markers_empty()
  rownames(out) <- NULL
  out
}

.division_markers_empty <- function() {
  data.frame(node = integer(0), child = integer(0), cluster = integer(0), n_cells = integer(0),
             gene = character(0), block = integer(0), lfc = numeric(0), rate_in = numeric(0),
             rate_out = numeric(0), detected_in = numeric(0), detected_out = numeric(0),
             score = numeric(0))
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
#'   its genes' scores, in nats; see [division_markers()]) and `genes` (the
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

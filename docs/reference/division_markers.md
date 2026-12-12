# Genes that mark each division or cluster

`division_markers()` lists, for every accepted division of
[`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md),
the genes that differ most between its two parts, under the part where
they are higher. `cluster_markers()` lists the genes that are higher in
each cluster than in all other cells, the comparison that Seurat's
`FindAllMarkers()` and scran's `scoreMarkers()` make.

## Usage

``` r
division_markers(
  fit,
  n = 10L,
  node = NULL,
  by = c("auc", "lfc", "score"),
  min_score = 5
)

cluster_markers(
  fit,
  n = 10L,
  cluster = NULL,
  by = c("auc", "lfc", "score"),
  min_score = 5
)
```

## Arguments

- fit:

  An `scsbm_clusters` object from
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md).

- n:

  Genes listed per part or cluster.

- node:

  Nodes of `fit$tree` to report; `NULL` for every division.

- by:

  Rank genes by `"auc"`, `"lfc"` or `"score"`.

- min_score:

  Lowest score of a listed gene when `by = "lfc"`.

- cluster:

  Clusters to report; `NULL` for all.

## Value

A data frame with one row per listed gene. `division_markers()` starts
with `node` (the divided node), `child` (the part where the gene is
higher), that part's `cluster` (`NA` if it was divided again, `0` for
outliers), `n_cells`, `gene` and its `block` in the division's fit (see
[`gene_blocks()`](https://diogro.github.io/scsbm/reference/gene_blocks.md));
`cluster_markers()` starts with `cluster`, `n_cells` and `gene`. Both
then give

- `auc` and `lfc`, this part or cluster over the other cells;

- `rate_in`, `rate_out`: counts per 10,000 inside and outside;

- `detected_in`, `detected_out`: fraction of cells with a count;

- `dispersion` and `score`, as above.

## Details

Three statistics can rank the genes (`by`):

- `"auc"` (default): the chance that a cell of this part or cluster has
  a larger share of its counts in the gene than a cell of the other,
  with ties counting half. It is the Wilcoxon rank-sum statistic on a 0
  to 1 scale: 0.5 is no difference and 1 is complete separation. It does
  not depend on how abundant the gene is. A gene seen in few cells stays
  near 0.5 however specific it is, because most cells tie at zero.

- `"lfc"`: the log2 ratio of the gene's share of the counts, among genes
  with a `score` of at least `min_score`. It favours genes nearly absent
  from one side, including the sparse ones that the AUC ranks low.

- `"score"`: the nats saved by giving the gene its own share of the
  counts on each side (a Poisson likelihood ratio), divided by the
  gene's `dispersion`, its variance over its Poisson variance within the
  sides. It grows with the number of counts behind a difference.

These numbers describe a division or a cluster; they do not test genes,
and there are no p-values. The clusters were chosen on the same counts,
so a test of their genes on those counts would call genes different in
pure noise. `fit$markers` and `fit$cluster_markers` hold the statistics
of every gene.

## Examples

``` r
set.seed(1)
type <- rep(1:2, each = 60)
mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 120))
mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 120,
            dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))
fit <- cluster_cells(x, null_reps = 5, starts = 2)
cluster_markers(fit, n = 5)
#>    cluster n_cells gene       auc       lfc  rate_in rate_out detected_in
#> 1        1      59  g11 0.7374271 0.6844808 462.3496 287.6602   0.9830508
#> 2        1      59  g39 0.7300639 0.7044215 400.1622 245.5417   0.9661017
#> 3        1      59  g19 0.7264518 0.7270899 350.1419 211.4885   0.9661017
#> 4        1      59  g40 0.7182551 0.6933411 342.0306 211.4885   0.9661017
#> 5        1      59  g16 0.7076966 0.8228130 247.3976 139.7975   0.9152542
#> 6        2      61   g8 0.8784385 1.0193792 661.3496 325.8078   1.0000000
#> 7        2      61   g9 0.8630175 1.1824619 614.7504 270.3799   1.0000000
#> 8        2      61   g7 0.8550986 1.0518879 592.3470 285.2508   1.0000000
#> 9        2      61   g3 0.8271742 0.9663443 301.9984 154.1165   1.0000000
#> 10       2      61   g4 0.8077244 0.8629052 920.3334 505.6104   1.0000000
#>    detected_out dispersion     score
#> 1     0.9836066   1.521736 12.198815
#> 2     0.9508197   1.379880 12.254211
#> 3     0.9344262   1.707964  9.163468
#> 4     0.9836066   1.346977 10.432594
#> 5     0.8360656   1.552381  8.851754
#> 6     1.0000000   1.423899 35.530539
#> 7     0.8813559   2.356590 25.299764
#> 8     0.9491525   2.060213 23.150552
#> 9     0.8644068   1.000000 21.251014
#> 10    0.9830508   3.177327 16.802452
division_markers(fit, n = 5, by = "lfc")
#>    node child cluster n_cells gene block       auc       lfc  rate_in rate_out
#> 1     1     2       1      59  g16     2 0.7076966 0.8228130 247.3976 139.7975
#> 2     1     2       1      59  g26     2 0.7008891 0.8044928 247.3976 141.5897
#> 3     1     2       1      59  g19     2 0.7264518 0.7270899 350.1419 211.4885
#> 4     1     2       1      59  g39     2 0.7300639 0.7044215 400.1622 245.5417
#> 5     1     2       1      59  g40     2 0.7182551 0.6933411 342.0306 211.4885
#> 6     1     3       2      61   g9     1 0.8630175 1.1824619 614.7504 270.3799
#> 7     1     3       2      61   g7     1 0.8550986 1.0518879 592.3470 285.2508
#> 8     1     3       2      61   g8     1 0.8784385 1.0193792 661.3496 325.8078
#> 9     1     3       2      61  g10     1 0.7739650 0.9853621 402.3658 202.7849
#> 10    1     3       2      61   g1     1 0.7843846 0.9690110 281.3872 143.3013
#>    detected_in detected_out dispersion     score
#> 1    0.9152542    0.8360656   1.552381  8.851754
#> 2    0.8644068    0.9508197   1.136857 11.622372
#> 3    0.9661017    0.9344262   1.707964  9.163468
#> 4    0.9661017    0.9508197   1.379880 12.254211
#> 5    0.9661017    0.9836066   1.346977 10.432594
#> 6    1.0000000    0.8813559   2.356590 25.299764
#> 7    1.0000000    0.9491525   2.060213 23.150552
#> 8    1.0000000    1.0000000   1.423899 35.530539
#> 9    1.0000000    0.8644068   1.937788 15.059549
#> 10   1.0000000    0.8474576   1.395079 14.265032
gene_blocks(fit)
#>   node child_1 child_2 block n_genes  share_1   share_2        lfc    score
#> 1    1       2       3     1      10 0.261187 0.4991487 -0.9343867 189.0869
#> 2    1       2       3     2      30 0.738813 0.5008513  0.5608269 163.4365
#>                 genes
#> 1      g8 g9 g7 g3 g4
#> 2 g39 g11 g26 g40 g19
```

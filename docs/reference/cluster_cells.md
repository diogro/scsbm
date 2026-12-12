# Cluster cells by splits that beat matched noise

Groups cells by fitting stochastic block models to the cell-by-gene
count matrix, read as a bipartite multigraph, and accepting only
structure that is stronger than the noise of the counts themselves.

## Usage

``` r
cluster_cells(
  x,
  genes = NULL,
  n_genes = 1000L,
  test = c("null", "split"),
  alpha = 0.05,
  null_reps = 10L,
  n_perm = 50L,
  min_cells = 10L,
  min_size = 5L,
  max_depth = 10L,
  starts = 4L,
  reference = NULL,
  cores = NULL,
  assay = "counts",
  verbose = FALSE
)
```

## Arguments

- x:

  Counts with genes in rows and cells in columns: a matrix, a sparse
  `Matrix`, a `SingleCellExperiment` or `SummarizedExperiment` (assay
  `assay`), or a Seurat object (layer `assay` of the default assay).
  Counts must be raw: non-negative integers, not normalised.

- genes:

  Genes to use: `NULL` for the `n_genes` genes with the most counts, or
  a vector of row names or indices.

- n_genes:

  Number of genes kept when `genes` is `NULL`.

- test:

  `"null"` for matched noise or `"split"` for count splitting.

- alpha:

  Family-wise level over the tree.

- null_reps:

  Noise replicates per test (`test = "null"`).

- n_perm:

  Label permutations per test (`test = "split"`).

- min_cells:

  Nodes with fewer cells are not tested.

- min_size:

  Parts of a division with fewer cells are outliers.

- max_depth:

  Maximum depth of the tree.

- starts:

  Random starts of each two-block fit. Warm starts (cells divided on the
  first principal component, and at the median of each of the most
  expressed genes) are always added.

- reference:

  Cells to cluster when not all of them: a number of cells to draw at
  random, or cell names, indices or a logical vector. The other cells
  are assigned to the clusters found (see Large datasets). `NULL`
  clusters every cell.

- cores:

  Worker processes (forked, so one on Windows); `NULL` uses
  `getOption("rgraphtool.cores", 1)`. The nodes of a tree level, their
  noise replicates and the fits of each share them. Results do not
  depend on `cores`.

- assay:

  Name of the assay or layer holding the counts.

- verbose:

  Print one line per test.

## Value

An object of class `scsbm_clusters`, a list with

- `cluster`: integer cluster of each cell, named by cell; `0` marks
  outliers. Cluster numbers are arbitrary.

- `node`: the tree node each cell ended in.

- `tree`: one row per node with its parent, depth, number of clustered
  cells, and for tested nodes the gain (nats), threshold, p-value, level
  and whether it was divided.

- `markers`: one row per gene and accepted division, with the gene's
  block in the division's fit and how it differs between the two parts
  (`child_1`, `child_2`): counts per 10,000 (`rate_1`, `rate_2`),
  fraction of cells with a count (`detected_1`, `detected_2`), `auc`
  (the chance that a cell of part 1 has more of the gene than a cell of
  part 2), `lfc` (log2, part 1 over part 2), `dispersion` (the gene's
  variance over its Poisson variance, within the parts) and `score`.
  Read it with
  [`division_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md)
  and
  [`gene_blocks()`](https://diogro.github.io/scsbm/reference/gene_blocks.md).

- `cluster_markers`: the same statistics for each cluster (part 1)
  against all other clustered cells (part 2), when there is more than
  one cluster. Read it with
  [`cluster_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md).

- `reference`: whether each cell was clustered (`TRUE`) or assigned to a
  cluster afterwards.

- `margin`: per cell, the log-likelihood (nats) of its cluster minus
  that of the best other cluster, as in
  [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md).
  For a clustered cell it is negative when the counts of the cell alone
  would put it elsewhere. `NA` with one cluster and for outliers.

- `profiles`: what
  [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
  needs of the clusters: their shares of counts per gene, the dispersion
  of each gene and the cluster sizes.

- `genes`: the genes used.

- `settings`: the arguments.

## Details

The cells are divided top down. At each node (a set of cells) the best
division into two cell blocks is found with a flat bipartite SBM
([`rgraphtool::minimize_bipartite_blockmodel_dl()`](https://diogro.github.io/rgraphtool/reference/bipartite_block_state.html)
with `edge_prior = "unipartite"`, gene blocks free), and its
description-length gain over one cell block is tested:

- `test = "null"` (default) simulates `null_reps` count matrices with
  the node's library sizes, gene means and per-gene negative binomial
  dispersions but no cell structure, finds the best division of each in
  the same way, and fits a gamma distribution to their gains. The node
  is divided when its own gain is positive and significant.

- `test = "split"` uses count splitting (Neufeld et al. 2024): the
  counts are thinned into two independent halves, the division is found
  on one half and tested on the other against permutations of its cell
  labels. Nothing is simulated or refitted, so it is several times
  faster, but it finds fewer of the weaker cell types.

A node of `n` of the `N` cells is tested at level
`alpha * (n - 1) / (N - 1)`, which controls the chance of any false
division in the tree (Grabski, Street and Irizarry 2023). Divisions go
on until none is accepted, and the leaves of the tree are the clusters.
A part of an accepted division with fewer than `min_size` cells is not a
cluster: its cells are set aside as outliers (cluster `0`).

A plain nested SBM of the counts is a Poisson model: it finds one block
in Poisson noise but divides a single cell type once counts are
overdispersed, as real counts are. The matched noise carries that
overdispersion. It treats genes as independent given library size, so a
programme shared by many genes counts as structure, whether it marks a
cell type, a cell state, or cell quality.

## Large datasets

A test fits the flat SBM about 130 times, and every level of the tree
visits every cell, so the time grows with the number of cells times the
depth of the tree. There are two ways to handle many cells.

- More workers (`cores`). Nothing else changes: every cell takes part in
  every test.

- A reference (`reference`). Only the reference cells are clustered, and
  every other cell is given the cluster under which its counts are most
  likely
  ([`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)).
  The time then depends on the size of the reference, plus one pass over
  the other cells. A cell type must have enough cells in the reference
  to be found (a type of 1% of the cells has about 50 in a reference of
  5,000); the cells of a type that is not found are assigned to the
  clusters of other types. Cells drawn at random know nothing of the
  structure, so the tests keep their level.

## References

Grabski IN, Street K, Irizarry RA (2023). Significance analysis for
clustering with single-cell RNA-sequencing data. Nature Methods 20,
1196-1202.

Neufeld A, Gao LL, Popp J, Battle A, Witten D (2024). Inference after
latent variable estimation for single-cell RNA sequencing data.
Biostatistics 25, 270-287.

Gerlach M, Peixoto TP, Altmann EG (2018). A network approach to topic
models. Science Advances 4, eaaq1360.

## Examples

``` r
set.seed(1)
# two cell types, 40 genes, 10 of them three times higher in type 2
type <- rep(1:2, each = 60)
mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 120))
mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 120,
            dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))
fit <- cluster_cells(x, null_reps = 5, starts = 2)
fit
#> scsbm clusters: 120 cells, 40 genes, 2 clusters
#>   test: matched noise, alpha 0.05, 3 tests, 1 divisions
#>   sizes: 61 59 
table(fit$cluster, type)
#>    type
#>      1  2
#>   1 59  0
#>   2  1 60
```

# Gene blocks of each division

The fit that divides a node groups the genes as well as the cells: genes
in one block are used alike by the two parts. `gene_blocks()` lists the
blocks of every accepted division with what each does across the parts.
A block whose share differs between the parts is a set of genes that
moves together; a block with equal shares is unchanged by the division.

## Usage

``` r
gene_blocks(fit, n = 5L, node = NULL)
```

## Arguments

- fit:

  An `scsbm_clusters` object from
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md).

- n:

  Genes named per block, by decreasing score.

- node:

  Nodes of `fit$tree` to report; `NULL` for every division.

## Value

A data frame with one row per division and gene block: `node`, `block`,
`n_genes`, the block's share of the counts in each part (`share_1`,
`share_2`, as fractions; the parts are `child_1` and `child_2`), `lfc`
(log2 of `share_1 / share_2`), `score` (the sum of its genes' scores;
see
[`division_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md))
and `genes` (the `n` highest-scoring genes). Rows are ordered by score
within a node.

## Details

With `test = "split"` the division is fitted on half of the counts, and
genes with no counts in one of the halves have no block.

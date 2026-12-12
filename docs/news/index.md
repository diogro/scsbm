# Changelog

## scsbm 0.0.0.9000

- [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md):
  divisive clustering of cells with the bipartite count SBM, in which
  each division must beat negative binomial noise matched to the cells
  (`test = "null"`) or hold on an independent half of the counts
  (`test = "split"`, count splitting). Reads matrices, sparse matrices,
  SingleCellExperiment and Seurat objects. Needs rgraphtool \>= 0.10.0.
- [`cluster_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md),
  [`division_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md)
  and
  [`gene_blocks()`](https://diogro.github.io/scsbm/reference/gene_blocks.md):
  the genes that mark each cluster against all other cells, and the
  genes and gene blocks that differ between the two parts of each
  division, from per-gene statistics that
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
  now returns (`fit$cluster_markers`, `fit$markers`). Descriptive, with
  no p-values. Genes are ranked by AUC (the Wilcoxon statistic on a 0 to
  1 scale), by log ratio, or by a Poisson likelihood ratio divided by
  the gene’s overdispersion.
- [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
  grows the tree one level at a time, and the nodes of a level, their
  noise replicates and the fits of each share the `cores` workers.
  Results do not depend on `cores`. Nodes are now numbered level by
  level.
- `cluster_cells(reference = )` clusters a random or chosen subset of
  the cells and assigns every other cell to the cluster under which its
  counts are most likely (negative binomial, one dispersion per gene).
  New
  [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
  does the same for the cells of another dataset. Fits now hold
  `reference`, `margin` (per cell, the log-likelihood of its cluster
  over the next best) and `profiles`.
- New vignette
  [`vignette("onek1k")`](https://diogro.github.io/scsbm/articles/onek1k.md):
  the blood cells of one OneK1K donor clustered, compared with the
  published cell types, and carried to a second donor, starting from the
  downloaded `.h5ad` file. Its results are precomputed by
  `tools/vignettes/onek1k-precompute.R`, which runs the code the
  vignette shows.
- Calibration scripts and results in `tools/calibration/`. The scripts
  call
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
  itself.
- Package scaffold: rules (`AGENTS.md`), developer notes, roadmap and
  the calibration plan.

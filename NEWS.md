# scsbm 0.0.0.9000

* `cluster_cells()`: divisive clustering of cells with the bipartite count
  SBM, in which each division must beat negative binomial noise matched to
  the cells (`test = "null"`) or hold on an independent half of the counts
  (`test = "split"`, count splitting). Reads matrices, sparse matrices,
  SingleCellExperiment and Seurat objects. Needs rgraphtool >= 0.9.0.
* `cluster_markers()`, `division_markers()` and `gene_blocks()`: the genes
  that mark each cluster against all other cells, and the genes and gene
  blocks that differ between the two parts of each division, from per-gene
  statistics that `cluster_cells()` now returns (`fit$cluster_markers`,
  `fit$markers`). Descriptive, with no p-values. Genes are ranked by AUC
  (the Wilcoxon statistic on a 0 to 1 scale), by log ratio, or by a Poisson
  likelihood ratio divided by the gene's overdispersion.
* Calibration scripts and results in `tools/calibration/`. The scripts call
  `cluster_cells()` itself.
* Package scaffold: rules (`AGENTS.md`), developer notes, roadmap and the
  calibration plan.

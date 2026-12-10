# scsbm 0.0.0.9000

* `cluster_cells()`: divisive clustering of cells with the bipartite count
  SBM, in which each division must beat negative binomial noise matched to
  the cells (`test = "null"`) or hold on an independent half of the counts
  (`test = "split"`, count splitting). Reads matrices, sparse matrices,
  SingleCellExperiment and Seurat objects. Needs rgraphtool >= 0.9.0.
* Calibration scripts and results in `tools/calibration/`.
* Package scaffold: rules (`AGENTS.md`), developer notes, roadmap and the
  calibration plan.

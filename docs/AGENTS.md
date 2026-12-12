# Agent & Contributor Rules (scsbm)

Rules and invariants for changing `scsbm` without introducing silent
statistical bugs. This file says *what must stay true*. How to build and
test is in
[`DEVELOPMENT.md`](https://diogro.github.io/scsbm/DEVELOPMENT.md).
Advice for people *using* the package belongs in the README, the
vignettes and the roxygen docs.

## 1. Scope and dependencies

- **Package boundary.** `scsbm` groups cells. It sits beside
  [`gensbm`](https://github.com/diogro/gensbm) (gene networks) on top of
  [`rgraphtool`](https://github.com/diogro/rgraphtool) (graphs and
  SBMs).
  - Anything that does not depend on cells or genes belongs in
    `rgraphtool`: nearest-neighbour graphs, edge multiplicities,
    sparse-matrix graph constructors, SBM inference, partition modes.
  - Gene co-expression networks and pseudobulk analysis belong in
    `gensbm`.
  - The handoff to `gensbm` is a vector of cell labels. Neither package
    depends on the other. Add `gensbm` to Suggests only when a vignette
    uses it.
- **Imports.** Only `graphics`, `grDevices`, `Matrix`, `rgraphtool`,
  `stats` and `utils`. Container and plotting packages
  (`SingleCellExperiment`, `SummarizedExperiment`, `SeuratObject`,
  `ggplot2`) stay in Suggests, used behind
  [`requireNamespace(..., quietly = TRUE)`](https://rdrr.io/r/base/ns-load.html).
  For parallel starts use
  [`rgraphtool::parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.html).
- **Silent fallbacks.** When a Suggests package is missing, either stop
  or warn. Never change method silently.
- **Version.** Bump the `rgraphtool (>= x.y.z)` requirement whenever
  scsbm starts using a newer rgraphtool API.
- **Git.** Do not commit or push unless the user asks.

## 2. Methods

[`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
divides cells top down with the bipartite count model and tests every
division (invariant 4). Two ways to build what an SBM fits:

- **Neighbour graph.** Not offered: it failed calibration (it finds as
  many blocks in matched noise as in the data, see
  `tools/calibration/README.md`). Kept in `tools/calibration/lib-knn.R`
  as a comparison. Cells are nodes. The graph is a k-nearest-neighbour
  graph on a reduced-dimension matrix (PCs or an integrated embedding).
  Fast, and the option for large datasets. Its blocks depend on the
  embedding, `k` and the number of PCs, which the model cannot see:
  report them with every fit.
- **Bipartite counts.** Cells and genes are nodes. Each nonzero count is
  one cell-gene edge with the count as its multiplicity, so a
  degree-corrected SBM is a Poisson model of the counts. Cell degree is
  library size and gene degree is mean expression. Gene blocks are genes
  whose means vary alike across cell groups. They are not `gensbm`
  co-expression modules, and documentation must not call them “modules”
  without saying so.

## 3. Statistical invariants

1.  **Counts stay sparse.** Never densify a cells x genes matrix. Read
    counts as `Matrix::dgCMatrix` and build graphs from its nonzero
    entries. Noise is simulated in blocks of cells (`.simulate_null()`),
    and moment sums are expanded so that only nonzero counts are visited
    (`.null_params()`).
2.  **Multiplicities, not parallel edges.** A count of `n` is one edge
    with multiplicity `n`, never `n` parallel edges. Expanding counts
    would multiply the edge list by the mean nonzero count.
3.  **Counts must be counts.** The bipartite model needs non-negative
    integers. Stop on normalised or log-transformed input. Never round.
4.  **Noise gives one block.** A description-length gain is not evidence
    of cell types: the plain nested SBM, on counts or on a neighbour
    graph, divides overdispersed noise. Every division must beat noise
    matched to the cells in count space (their library sizes, gene means
    and NB dispersions), with the search replayed on the noise, or hold
    on an independent half of the counts. A shuffled neighbour graph is
    not a valid control: it gives one block for noise and data alike.
    Check any change to the statistic, the search, the null or the
    decision rule with `tools/calibration/calib-matched-null.R` (Poisson
    to NB size 3, and planted types) and `calib-onek1k.R`.
    - Data and noise must get the same search (starts and warm starts):
      a division found in the data and missed in the noise is a false
      positive.
    - Estimate each gene’s dispersion against library sizes without that
      gene.
    - Never accept a division whose gain is not positive.
5.  **Search stability.** Fits that enter a test take the best of
    several random starts and the warm starts. Consensus partitions with
    per-cell marginals are not implemented yet.
6.  **Cell alignment.** Every per-cell table (metadata, embeddings,
    labels) is aligned to the cell names of the counts. Never overwrite
    names to make them match.
7.  **Label IDs are arbitrary.** SBM block IDs permute between runs and
    platforms. Tests and vignettes compare partitions with ARI or
    overlap, never by ID.
8.  **Never test genes on the counts that chose the clusters.** A
    division is picked for separating the cells, so its genes differ
    between the parts even in noise. The marker functions
    (`R/markers.R`) report descriptive statistics only
    (`.division_stats()`). A p-value for a gene must come from counts
    the division did not see (the held-out half of a count split) and be
    checked with a script in `tools/calibration/`.
9.  **Workers change the time, never the result.** Every task sent to
    workers gets its own seed (`.run_tasks()`, on
    [`rgraphtool::parallel_starts()`](https://diogro.github.io/rgraphtool/reference/parallel_starts.html)),
    and how tasks are split must not depend on `cores`. A single task is
    run in the calling process.
10. **A reference is chosen blind.** Cells clustered as a reference
    (`reference`) must be chosen without looking at the counts’
    structure (at random, or by a rule set beforehand), or the tests
    lose their level. Assignment (`R/assign.R`) tests nothing: a cell of
    a type without a cluster is assigned to another, and documentation
    must say so. Check changes with
    `tools/calibration/calib-reference.R`.

## 4. Plot conventions

Same as `gensbm`: every figure has a `ggplot2` and a base R version
chosen by `engine`, both drawn from the same prepared data. Base
versions restore [`par()`](https://rdrr.io/r/graphics/par.html) on exit
and return the plotted data invisibly.

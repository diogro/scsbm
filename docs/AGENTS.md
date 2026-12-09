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

Two ways to build what the SBM fits. Both must stay available.

- **Neighbour graph** (`method = "knn"`). Cells are nodes. The graph is
  a k-nearest-neighbour graph on a reduced-dimension matrix (PCs or an
  integrated embedding). Fast, and the option for large datasets. Its
  blocks depend on the embedding, `k` and the number of PCs, which the
  model cannot see: report them with every fit.
- **Bipartite counts** (`method = "bipartite"`). Cells and genes are
  nodes. Each nonzero count is one cell-gene edge with the count as its
  multiplicity, so a degree-corrected SBM is a Poisson model of the
  counts. Cell degree is library size and gene degree is mean
  expression. Gene blocks are genes whose means vary alike across cell
  groups. They are not `gensbm` co-expression modules, and documentation
  must not call them “modules” without saying so.

## 3. Statistical invariants

1.  **Counts stay sparse.** Never densify a cells x genes matrix. Read
    counts as `Matrix::dgCMatrix` and build graphs from its nonzero
    entries.
2.  **Multiplicities, not parallel edges.** A count of `n` is one edge
    with multiplicity `n`, never `n` parallel edges. Expanding counts
    would multiply the edge list by the mean nonzero count.
3.  **Counts must be counts.** The bipartite model needs non-negative
    integers. Stop on normalised or log-transformed input. Never round.
4.  **Noise gives one block.** Before relying on any method or graph
    construction, check in `tools/calibration/` that it finds a single
    cell block on noise: a neighbour graph with edges shuffled and
    degrees kept, or a count matrix with each gene permuted across
    cells.
5.  **Consensus over runs.** Report the partition mode over several
    starts with per-cell marginals, never a single run.
6.  **Cell alignment.** Every per-cell table (metadata, embeddings,
    labels) is aligned to the cell names of the counts. Never overwrite
    names to make them match.
7.  **Label IDs are arbitrary.** SBM block IDs permute between runs and
    platforms. Tests and vignettes compare partitions with ARI or
    overlap, never by ID.

## 4. Plot conventions

Same as `gensbm`: every figure has a `ggplot2` and a base R version
chosen by `engine`, both drawn from the same prepared data. Base
versions restore [`par()`](https://rdrr.io/r/graphics/par.html) on exit
and return the plotted data invisibly.

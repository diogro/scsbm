# Roadmap

## 1. rgraphtool prerequisites

On the rgraphtool branch `scsbm-prereqs` (not yet merged or released):

- Done: `knn_graph()` and `knn_neighbors()`, exact multithreaded search
  (about 1 s for 20k points in 30 dimensions on 8 threads).
  Shared-neighbour weights are not implemented.
- Done: `bipartite_graph()` reads sparse `Matrix` input from its nonzero
  entries instead of calling
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).
- Done: edge multiplicities (`eweight`) in the flat and nested bipartite
  states, their minimizers, MCMC and `compare_bipartite_models()`, plus
  `bipartite_graph(weight_mode = "count")`. Description lengths, fits
  and MCMC equal those of the expanded multigraph (tested). On 1500
  cells x 1000 genes (2.4M UMIs) the graph has 3.2 times fewer edges and
  the nested fit takes about 2 s. A simulated four-type dataset was
  recovered exactly (ARI 1 for cells and for genes).
- Use `edge_prior = "unipartite"` for the hSBM topic model of Gerlach et
  al. (2018): it matches graph-tool’s `BlockState(..., pclabel = type)`.
  The default `"bipartite"` is the Yen & Larremore (2020) prior.
- Later, only if needed: multiplicities in the unipartite SBM
  (`blockmodel.cpp` level 0 stores one neighbour entry per parallel
  edge), which is a larger change.

## 2. Calibration before API

See `tools/calibration/README.md`:

- noise checks for both methods (one cell block expected)
- the sc-mixology five-cell-line mixture, to see whether the bipartite
  model splits cell lines (UMI overdispersion within a type may add
  blocks)
- runtimes against schist on PBMC 3k and Baron pancreas

## 3. API

Written around the methods that pass calibration:

- `cluster_cells(x, method = c("knn", "bipartite"), ...)`: input a
  sparse count matrix, a SingleCellExperiment or a Seurat object.
  Returns labels per hierarchy level, the consensus partition, per-cell
  marginals and cell stability.
- Label transfer by description-length affinity.
- Plots (hierarchy, marginals, embeddings coloured by level), with
  ggplot2 and base engines.
- A vignette running cells -\> `cluster_cells()` -\>
  [`gensbm::aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.html)
  -\> gene modules.

## 4. Open questions

- Scale of the bipartite model: edges are the nonzero counts, tens of
  millions at 10k cells.
- Whether to subsample genes (highly variable genes) for the bipartite
  model, and how that changes cell degrees.

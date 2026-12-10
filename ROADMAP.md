# Roadmap

## 1. rgraphtool prerequisites

On the rgraphtool branch `scsbm-prereqs` (not yet merged or released):

- Done: `knn_graph()` and `knn_neighbors()`, exact multithreaded search
  (about 1 s for 20k points in 30 dimensions on 8 threads). Shared-neighbour
  weights are not implemented.
- Done: `bipartite_graph()` reads sparse `Matrix` input from its nonzero
  entries instead of calling `as.matrix()`.
- Done: edge multiplicities (`eweight`) in the flat and nested bipartite
  states, their minimizers, MCMC and `compare_bipartite_models()`, plus
  `bipartite_graph(weight_mode = "count")`. Description lengths, fits and
  MCMC equal those of the expanded multigraph (tested). On 1500 cells x 1000
  genes (2.4M UMIs) the graph has 3.2 times fewer edges and the nested fit
  takes about 2 s. A simulated four-type dataset was recovered exactly
  (ARI 1 for cells and for genes).
- Use `edge_prior = "unipartite"` for the hSBM topic model of Gerlach et al.
  (2018): it matches graph-tool's `BlockState(..., pclabel = type)`. The
  default `"bipartite"` is the Yen & Larremore (2020) prior.
- Later, only if needed: multiplicities in the unipartite SBM
  (`blockmodel.cpp` level 0 stores one neighbour entry per parallel edge),
  which is a larger change.

## 2. Calibration before API

See `tools/calibration/README.md`:

- noise checks for both methods (one cell block expected)
- the sc-mixology five-cell-line mixture, to see whether the bipartite model
  splits cell lines (UMI overdispersion within a type may add blocks)
- runtimes against schist on PBMC 3k and Baron pancreas

## 3. API

- Done: `cluster_cells()`, divisive clustering with the bipartite count
  model and a matched-noise or count-splitting test per division. Input a
  count matrix (dense or sparse), a SingleCellExperiment or a Seurat object
  (the last two are not yet tested against real objects). The calibration
  scripts call it directly.
- Done: `division_markers()` and `gene_blocks()`, descriptive statistics of
  the genes in each division.
- Next: cutting the tree at a depth; per-cell stability over repeated runs;
  markers of a cluster against all other cells; valid gene tests (on the
  held-out half of a count split).
- Label transfer by description-length affinity.
- Plots (tree, embeddings coloured by cluster), with ggplot2 and base
  engines.
- A vignette running cells -> `cluster_cells()` ->
  `gensbm::aggregate_pseudobulk()` -> gene modules.
- Scale: every test fits the flat SBM about 100 times; 1000 cells take 1-3
  minutes. Large datasets need a cheaper first division (subsampled cells,
  then assignment), not yet designed.

## 4. Open questions

- Overdispersion (see `tools/calibration/README.md`): the bipartite count
  model is calibrated on Poisson noise but splits cell types once counts are
  overdispersed (NB size 30 or less), and the neighbour-graph SBM splits
  pure noise at every dispersion. Remedies:
  - Tested (`calib-matched-null.R`): divisive splitting in which each split
    must beat matched NB noise (sc-SHC's tree with the SBM description
    length as the statistic). Calibrated at every dispersion (25 of 25
    noise datasets give one cluster) and almost exact on clear planted
    types (ARI 0.99-1.00). On OneK1K (`calib-onek1k.R`) it gives one
    cluster for naive CD4 T in every donor (nested fit: 6-12), and its
    splits of other types mostly follow known biology (light chain,
    adaptive NK). Open: weak types are lost; continua such as central
    memory CD4 T are cut into up to 9 pieces; naive vs memory CD4 T is not
    resolved; whether programmes shared by many genes (cell quality) should
    be in the null; cost (up to 50 nested fits). Count splitting
    (`test = "split"`) is calibrated too and about 8 times cheaper, but
    weaker (ARI 0.81 against 0.99 at lfc 1, NB size 30).
  - Untested: fit the bipartite model to presence/absence or to a
    variance-stabilised integer transform of the counts.
  - Neighbour graph: on OneK1K naive CD4 T cells (`calib-onek1k-knn.R`) it
    finds as many fine blocks in matched NB noise as in the data, and the
    shuffled-graph control gives one block for both. A null from neighbour
    graphs of matched noise is the only valid comparison for it.
- Use `edge_prior = "unipartite"` by default for the bipartite model: it
  split less on noise and recovered planted types better than the Yen &
  Larremore prior.
- Scale of the bipartite model: edges are the nonzero counts, tens of
  millions at 10k cells.
- Whether to subsample genes (highly variable genes) for the bipartite model,
  and how that changes cell degrees.

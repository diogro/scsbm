# scsbm: Single-Cell Clustering with Stochastic Block Models

<!-- badges: start -->
[![R-CMD-check](https://github.com/diogro/scsbm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/diogro/scsbm/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`scsbm` groups cells in single-cell and spatial expression data with Bayesian
stochastic block models (SBMs) from
[`rgraphtool`](https://github.com/diogro/rgraphtool). It is a companion to
[`gensbm`](https://github.com/diogro/gensbm): cell groups found here can be
passed to `gensbm::aggregate_pseudobulk()`.

**Status: early development.**

## What it does

`cluster_cells()` reads the cell-by-gene count matrix as a bipartite
multigraph (Gerlach, Peixoto & Altmann 2018,
<https://doi.org/10.1126/sciadv.aaq1360>) and divides the cells top down
with a degree-corrected SBM. It needs no PCA, normalisation or neighbour
graph. Each division is accepted only if it describes the counts better than
it describes negative binomial noise matched to the same cells (library
sizes, gene means and dispersions), in the manner of sc-SHC (Grabski, Street
& Irizarry 2023, <https://doi.org/10.1038/s41592-023-01933-9>).

```r
library(scsbm)
fit <- cluster_cells(counts)   # genes x cells raw counts, sparse or dense
fit
table(fit$cluster)
fit$tree                       # every test: cells, gain, p-value, divided
cluster_markers(fit)           # genes higher in each cluster than elsewhere
division_markers(fit)          # genes higher in each part of every division
gene_blocks(fit)               # groups of genes that change together
```

The marker tables rank genes by AUC (the chance that a cell of the cluster
has more of the gene than a cell outside it), or by log ratio, and also give
the fraction of cells where each gene is seen. They carry no p-values: the
clusters were chosen on the same counts, so testing their genes on them
would find differences in noise.

Why the test: on simulated counts of one cell type and on real cells of one
annotated type, a neighbour-graph SBM (the strategy of
[schist](https://github.com/dawe/schist)), Leiden, and the plain nested
bipartite SBM all return many clusters. With the test, noise gives one
cluster at every level of overdispersion tried, and clear cell types are
recovered. Weak differences between cell types are missed, and continuous
variation within a type can still be cut into several clusters. The numbers
are in
[`tools/calibration/README.md`](https://github.com/diogro/scsbm/blob/main/tools/calibration/README.md).

`test = "split"` uses count splitting instead of simulated noise. It is
several times faster and finds fewer of the weaker types.

## Installation

```r
# install.packages("remotes")
remotes::install_github("diogro/rgraphtool")
remotes::install_github("diogro/scsbm")
```

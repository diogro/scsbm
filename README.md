# scsbm: Single-Cell Clustering with Stochastic Block Models

<!-- badges: start -->
[![R-CMD-check](https://github.com/diogro/scsbm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/diogro/scsbm/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`scsbm` groups cells in single-cell and spatial expression data with Bayesian
stochastic block models (SBMs) from
[`rgraphtool`](https://github.com/diogro/rgraphtool). It is a companion to
[`gensbm`](https://github.com/diogro/gensbm): cell groups found here can be
passed to `gensbm::aggregate_pseudobulk()`.

**Status: early development. There is no user-facing API yet.**

Two approaches are planned:

- **Neighbour graph.** A nested SBM on a k-nearest-neighbour graph of cells,
  the strategy of [schist](https://github.com/dawe/schist) (Morelli et al.
  2021, <https://doi.org/10.1186/s12859-021-04489-7>).
- **Bipartite counts.** A nested degree-corrected SBM on the cell-by-gene
  count matrix read as a bipartite multigraph (Gerlach, Peixoto & Altmann
  2018, <https://doi.org/10.1126/sciadv.aaq1360>). It needs no PCA,
  normalisation or choice of `k`, and groups genes as well as cells.

## Installation

```r
# install.packages("remotes")
remotes::install_github("diogro/rgraphtool")
remotes::install_github("diogro/scsbm")
```

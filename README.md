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
bipartite SBM all return many clusters. With the test, simulated noise
gives one cluster at every level of overdispersion tried, and clear cell
types are recovered. Weak differences between cell types are missed.

The test does not hold real cells of one kind to one cluster. The noise
treats genes as independent given library size, so variation shared by many
genes within a cell type counts as structure. Deeply sequenced cells of one
cell line were divided into 24 clusters (293T) and 41 (Jurkat), and the
blood cells of one donor into 35, most of them inside the annotated types.
In that donor the first three levels of the tree follow the main lineages.
Read the top of the tree before the leaves. The numbers are in
[`tools/calibration/README.md`](https://github.com/diogro/scsbm/blob/main/tools/calibration/README.md),
and the donor is in the OneK1K vignette.

`test = "split"` uses count splitting instead of simulated noise. It is
several times faster and finds fewer of the weaker types.

### Many cells

A test fits the SBM about 130 times, so 1,000 cells take minutes on one
core. There are two ways to go further.

```r
# every cell clustered, the work spread over 16 processes
fit <- cluster_cells(counts, cores = 16)

# 5,000 cells drawn at random are clustered, and every other cell is
# given the cluster under which its counts are most likely
fit <- cluster_cells(counts, reference = 5000, cores = 16)

# the clusters of a fit carried to other cells
new <- assign_cells(fit, other_counts)
```

`cores` changes the time and nothing else: results are the same for any
number of workers. With a `reference` the time depends on the size of the
reference, but a cell type needs enough cells in it to be found, and the
cells of a type that was not found are assigned to other clusters.
`fit$margin` says how clearly each cell belongs to its cluster and not to
the next one.

## Installation

```r
# install.packages("remotes")
remotes::install_github("diogro/rgraphtool")
remotes::install_github("diogro/scsbm")
```

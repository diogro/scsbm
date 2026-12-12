# Assign cells to the clusters of a fit

Gives each cell the cluster of a
[`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
fit under which its counts are most likely. Use it to carry the clusters
of one dataset to the cells of another, or of a reference to the cells
left out of it (`cluster_cells(reference = )` does that itself).

## Usage

``` r
assign_cells(fit, x, assay = "counts", cores = NULL)
```

## Arguments

- fit:

  An `scsbm_clusters` object from
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md).

- x:

  Counts of the cells to assign, as for
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md).
  Every gene of the fit (`fit$genes`) must be a row of `x`.

- assay:

  Name of the assay or layer holding the counts.

- cores:

  Worker processes; `NULL` uses `getOption("rgraphtool.cores", 1)`.

## Value

A data frame with one row per cell of `x`: `cell`, `cluster` (`0` for a
cell with no counts in the genes of the fit) and `margin`, the
log-likelihood (nats) of the cluster minus that of the next best (`NA`
when the fit has one cluster).

## Details

Each cluster is described by its share of counts in each gene of the
fit, and each gene by one negative binomial dispersion, estimated within
the clusters. A cell's counts in those genes are scored under every
cluster as negative binomial counts with mean (the cell's total count) x
(the cluster's share), plus the log of the cluster's share of the
clustered cells, and the cell goes to the best cluster.

Every cell with counts is assigned, including a cell of a type that the
fit has no cluster for, which goes to the nearest one: nothing here
tests whether a cell belongs. Differences between datasets other than
depth (protocol, batch) are not modelled either. `margin` says how much
better the chosen cluster is than the next, not whether it is a good
one.

## Examples

``` r
set.seed(1)
type <- rep(1:2, each = 100)
mu <- outer(exp(rnorm(40, 1, 0.5)), rep(1, 200))
mu[1:10, type == 2] <- 3 * mu[1:10, type == 2]
x <- matrix(rnbinom(length(mu), mu = mu, size = 10), 40, 200,
            dimnames = list(paste0("g", 1:40), paste0("c", 1:200)))
old <- c(1:60, 101:160)
fit <- cluster_cells(x[, old], null_reps = 5, starts = 2)
new <- assign_cells(fit, x[, -old])
table(new$cluster, type[-old])
#>    
#>      1  2
#>   1 40  1
#>   2  0 39
```

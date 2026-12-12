# Blood cells of one donor: OneK1K

This article clusters the blood cells of one donor of the OneK1K study
(Yazar et al. 2022) and reads the result: the clusters against the
published cell types, the tree of tests, the genes of each cluster, and
two ways to handle more cells.

To run this vignette, download the OneK1K dataset as an `.h5ad` file
from its [CELLxGENE
collection](https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1)
and place it in the working directory as `onek1k.h5ad`.

``` r

library(scsbm)
```

## 1. The data

OneK1K has 1.25 million peripheral blood cells of about 980 donors, with
raw UMI counts and a cell type for every cell. The cell types come from
the [CELLxGENE](https://cellxgene.cziscience.com/) release of the study.
They were assigned by a reference-based classifier, so they are
annotations and not ground truth.

The file stores the counts as a sparse matrix with one row per cell. The
code below reads the cell annotations and the gene names, and defines
`read_cells()`, which reads the counts of chosen cells without loading
the rest. It needs the Bioconductor package `rhdf5`.

``` r

library(rhdf5)
library(Matrix)
h5 <- "onek1k.h5ad"

# a categorical column of the file
category <- function(path) {
  x <- h5read(h5, path)
  as.character(x$categories)[x$codes + 1L]
}
donor <- category("obs/donor_id")
cell_type <- category("obs/cell_type")
barcode <- as.character(h5read(h5, "obs/barcode"))

# gene symbols, and the Ensembl ID where a symbol repeats
gene <- category("var/feature_name")
repeated <- gene %in% gene[duplicated(gene)]
gene[repeated] <- as.character(h5read(h5, "var/_index"))[repeated]

# raw counts of the cells in `rows`, genes x cells
indptr <- as.numeric(h5read(h5, "X/indptr", bit64conversion = "double"))
read_cells <- function(rows) {
  runs <- split(rows, cumsum(c(1L, diff(rows) != 1L)))   # runs of consecutive cells
  parts <- lapply(runs, function(r) {
    first <- indptr[r[1]] + 1
    n <- indptr[r[length(r)] + 1] - indptr[r[1]]
    x <- as.numeric(h5read(h5, "X/data", start = first, count = n))
    i <- as.integer(h5read(h5, "X/indices", start = first, count = n)) + 1L
    j <- rep.int(seq_along(r), diff(indptr[r[1]:(r[length(r)] + 1)]))
    sparseMatrix(i = i, j = j, x = x, dims = c(length(gene), length(r)))
  })
  x <- do.call(cbind, parts)
  dimnames(x) <- list(gene, barcode[rows])
  x
}
```

This article uses the two donors with the most cells. The first is
clustered, and the second is kept for section 7.

``` r

largest <- names(sort(table(donor), decreasing = TRUE))[1:2]
cells <- which(donor == largest[1])
counts <- read_cells(cells)
dim(counts)
```

    #> [1] 35528  3511

The donor has 3,511 cells. 18,847 of the 35,528 genes have at least one
count in them, and the median cell has 2,557 UMIs.

The published names of the cell types are long, and some types have few
cells. For the tables below the names are shortened, and types with
fewer than 20 cells are put together as “other”:

``` r

tidy_types <- function(x) {
  short <- c(", alpha-beta" = "", "thymus-derived " = "", "-positive" = "+", "-negative" = "-",
             "central memory" = "CM", "effector memory" = "EM", "natural killer cell" = "NK",
             ", human" = "", " cell$" = "")
  for (pattern in names(short)) x <- gsub(pattern, short[[pattern]], x)
  n <- sort(table(x), decreasing = TRUE)
  x[x %in% names(n)[n < 20]] <- "other"
  factor(x, levels = c(names(n)[n >= 20], if (any(n < 20)) "other"))
}
type <- tidy_types(cell_type[cells])
```

[`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
takes the raw counts. There is no normalisation, no selection of
variable genes, no PCA and no neighbour graph.

## 2. Clustering every cell

``` r

set.seed(1)
fit <- cluster_cells(counts, cores = 8)
```

``` r

fit
#> scsbm clusters: 3511 cells, 1000 genes, 35 clusters, 15 outlier cells
#>   test: matched noise, alpha 0.05, 72 tests, 40 divisions
#>   sizes: 289 245 239 237 234 200 165 151 147 144 136 135 125 117 110 103 98 89 64 61 56 49 47 46 36 28 28 27 22 21 16 10 8 7 6
```

By default the 1000 genes with the most counts are used. The fit took 46
min on 8 cores. `cores` changes the time and not the result.

The cells are divided top down. Each division must describe the counts
better than it describes negative binomial noise with the same library
sizes, gene means and dispersions. `fit$tree` has one row per node, with
the test of each node that was large enough to test. Its first three
levels:

``` r

tree <- fit$tree[fit$tree$tested, c("node", "parent", "depth", "n_cells", "gain", "threshold", "p", "divided")]
tree$gain <- round(tree$gain)
tree$threshold <- round(tree$threshold)
tree$p <- signif(tree$p, 2)
print(tree[tree$depth <= 2, ], row.names = FALSE)
#>  node parent depth n_cells   gain threshold        p divided
#>     1     NA     0    3511 430636    144753 9.4e-120    TRUE
#>     2      1     1    2599 112545     16873  0.0e+00    TRUE
#>     3      1     1     912 238452    171620  5.5e-06    TRUE
#>     4      2     2    1757  30647     14187 1.1e-101    TRUE
#>     5      2     2     842   9259      4179  4.5e-48    TRUE
#>     6      3     2     884  66859     18119 3.1e-129    TRUE
#>     7      3     2      28  44241     44853  4.9e-04   FALSE
```

`gain` is the description length saved by two cell blocks over one, in
nats, and `threshold` is what the gain must exceed at the node’s level.
40 of the 72 tests divided their node. Most of the divisions are deep in
the tree:

``` r

table(depth = tree$depth, divided = tree$divided)
#>      divided
#> depth FALSE TRUE
#>     0     0    1
#>     1     0    2
#>     2     1    3
#>     3     0    6
#>     4     2   10
#>     5     6   13
#>     6    16    5
#>     7     7    0
```

## 3. Clusters and annotated cell types

The clusters are the leaves of the tree, and there are many more of them
than annotated types. The tree can also be read higher up. `ancestor()`
gives the node that each cluster descends from at a chosen depth:

``` r

ancestor <- function(fit, depth) {
  tree <- fit$tree
  leaf <- which(tree$cluster > 0)
  node <- tree$node[leaf]
  repeat {
    deep <- tree$depth[match(node, tree$node)] > depth
    if (!any(deep)) break
    node[deep] <- tree$parent[match(node[deep], tree$node)]
  }
  setNames(node, tree$cluster[leaf])
}
group <- ancestor(fit, 3)[as.character(fit$cluster)]
table(type, group, useNA = "ifany")
#>                           group
#> type                         7   8   9  10  11  12  13 <NA>
#>   CM CD4+ T                  0 855 267   2   0  10  10    0
#>   NK                         2   0  10   0   1   0 632    0
#>   naive B                    0   0   0 579  12   0   0    0
#>   naive CD4+ T               0 271   8   0   0   0   0    0
#>   EM CD8+ T                  0   1 126   0   1   0 118    0
#>   memory B                   0   1   0 103  32   0   0    4
#>   transitional stage B       0   0   0  82  16   0   3    0
#>   regulatory T               0  53  22   1   0   0   3    0
#>   EM CD4+ T                  0  12  52   0   0   0   0    0
#>   CD14+ monocyte             0   0   0   0   0  47   0    1
#>   naive CD8+ T               0  29   2   1   0   0   0    0
#>   CD14-low, CD16+ monocyte   0   0   1   0   0  28   0    1
#>   plasmablast               24   0   0   0   0   0   0    0
#>   other                      2  11  36   0  10   9  11    9
```

Rows are annotated types, the largest first, and columns are nodes of
the tree. The `NA` column holds the outlier cells. Three levels of
division give 7 groups that follow the main lineages: B cells in two
groups, monocytes, plasmablasts, T cells in two groups (one mostly naive
and central memory cells, one with the effector memory cells), and
cytotoxic cells, where NK cells sit with half of the effector memory CD8
T cells.

``` r

ari <- function(a, b) {
  t <- table(a, b)
  s <- sum(choose(t, 2))
  sa <- sum(choose(rowSums(t), 2))
  sb <- sum(choose(colSums(t), 2))
  e <- sa * sb / choose(sum(t), 2)
  (s - e) / ((sa + sb) / 2 - e)
}
by_depth <- sapply(1:max(fit$tree$depth), function(depth) {
  group <- ancestor(fit, depth)[as.character(fit$cluster)]
  c(depth = depth, groups = length(unique(na.omit(group))),
    ari = round(ari(group[fit$cluster > 0], type[fit$cluster > 0]), 2))
})
t(by_depth)
#>      depth groups  ari
#> [1,]     1      2 0.22
#> [2,]     2      4 0.51
#> [3,]     3      7 0.54
#> [4,]     4     13 0.44
#> [5,]     5     22 0.32
#> [6,]     6     33 0.24
#> [7,]     7     35 0.23
```

The adjusted Rand index with the annotation is highest at depth 3 and
falls below it, because the deeper divisions cut inside the annotated
types. The figure shows where every annotated type goes among the 35
clusters.

![](onek1k_files/figure-html/versus-annotation-plot-1.png)

Each row is an annotated type, with its number of cells, and the colour
is the share of the type in each cluster (cluster 0 is the outliers).
The small types with distinct expression (plasmablasts, the two kinds of
monocyte) each keep to one or two clusters. The large types are spread
over many: central memory CD4 T cells, NK cells and naive B cells are
each cut into several clusters. 78% of the cells are in a cluster where
their own type is the most common one.

A division inside a type means that its two parts differ by more than
the matched noise does. It does not mean that they are cell types. The
noise treats genes as independent given library size, so any programme
shared by many genes passes the test, including continuous variation in
cell state or cell quality. The genes of each cluster help to tell these
apart.

## 4. Genes of each cluster

[`cluster_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md)
compares each cluster with all other cells. Here are the five genes with
the highest AUC in each cluster, next to the annotated type most common
in it:

``` r

cm <- cluster_markers(fit, n = 5)
top <- tapply(cm$gene, cm$cluster, paste, collapse = ", ")
main_type <- tapply(type, fit$cluster, function(x) names(which.max(table(x))))
data.frame(cluster = names(top), cells = as.integer(table(fit$cluster)[names(top)]),
           annotation = main_type[names(top)], genes = top, row.names = NULL)
#>    cluster cells               annotation                                       genes
#> 1        1    28              plasmablast           HSP90B1, PPIB, MZB1, SUB1, JCHAIN
#> 2        2    56                 memory B    HLA-DRA, MS4A1, HLA-DPB1, CD74, HLA-DPA1
#> 3        3    16                 memory B HLA-DRA, HLA-DPB1, HLA-DPA1, HLA-DQA1, CD74
#> 4        4   110                CM CD4+ T            MALAT1, CD3D, IL7R, IL32, BCL11B
#> 5        5   200                CM CD4+ T                  IL32, LTB, VIM, CD3D, TRAC
#> 6        6    64                CM CD4+ T             CD52, TMSB4X, CRIP1, TRAC, IL32
#> 7        7   245                  naive B         IGKC, CD74, HLA-DRA, IGHM, HLA-DPA1
#> 8        8   151                  naive B        CD74, HLA-DRA, IGHM, IGLC3, HLA-DQB1
#> 9        9   234                       NK                NKG7, CCL5, B2M, CST7, HLA-C
#> 10      10   117             naive CD4+ T            RPS6, RPL32, RPS12, RPL21, RPS3A
#> 11      11    98                CM CD4+ T         MALAT1, RPL21, RPS28, RPS15A, RPL34
#> 12      12   147                CM CD4+ T                LTB, TPT1, LDHB, IL7R, RPS12
#> 13      13   237                CM CD4+ T               TPT1, RPS29, VIM, RPS12, IL7R
#> 14      14   239                CM CD4+ T           RPS12, EEF1A1, TPT1, RPS18, RPL13
#> 15      15     6                    other           SNHG29, RPS24, RPS4X, RPS2, RACK1
#> 16      16   103                EM CD8+ T                CCL5, CMC1, DUSP2, CST7, B2M
#> 17      17    47                EM CD8+ T                CCL5, LYAR, CMC1, NKG7, GNLY
#> 18      18   165                  naive B             IGKC, CD74, IGHM, HLA-DRA, CD37
#> 19      19   125                  naive B            IGHM, CD74, IGLC3, IGLC2, RPL18A
#> 20      20    46                 memory B     IGKC, HLA-DRA, HLA-DPA1, HLA-DPB1, CD74
#> 21      21     8                    other           TUBA1B, GAPDH, HMGB2, HMGB1, ACTB
#> 22      22    21           CD14+ monocyte         S100A8, S100A9, LYZ, S100A6, TYROBP
#> 23      23    27           CD14+ monocyte              LYZ, S100A9, S100A8, CST3, FTL
#> 24      24    89                       NK                CCL3, CCL4, NKG7, CST7, GZMB
#> 25      25   289                       NK              NKG7, GNLY, GZMB, CST7, FGFBP2
#> 26      26   136                       NK                 PFN1, ACTB, NKG7, B2M, GZMA
#> 27      27     7                       NK           GAPDH, HNRNPA2B1, UBB, TUBB, ACTB
#> 28      28    22                CM CD4+ T         TMSB4X, TMSB10, ACTG1, ACTB, S100A4
#> 29      29   135                CM CD4+ T            RPS3A, RPS14, RPS15A, RPL9, RPS6
#> 30      30    49             naive CD4+ T            RPL34, RPL21, RPS14, RPS13, RPS6
#> 31      31   144                CM CD4+ T          RPS14, RPS25, RPL34, RPL21, RPS15A
#> 32      32    61                CM CD4+ T    RPS14, PRKCQ-AS1, RPL34, MT-ND3, PIK3IP1
#> 33      33    36                 memory B       HLA-DRA, HLA-DPB1, RPS18, CD74, MS4A1
#> 34      34    10                CM CD4+ T              ACTB, IL32, ACTG1, COTL1, CD52
#> 35      35    28 CD14-low, CD16+ monocyte               LST1, FTH1, SAT1, COTL1, AIF1
```

The clusters of B cells, NK cells, monocytes and plasmablasts carry the
genes expected of them (immunoglobulins and MHC class II, `NKG7` and
granzymes, `LYZ` and `S100A8`, `JCHAIN` and `MZB1`). In 8 of the 35
clusters, most of them among the CD4 T cells, at least three of the five
genes are ribosomal protein genes, mitochondrial genes or `MALAT1`.
Those clusters differ from the other cells in the balance of ribosomal
and nuclear transcripts, which varies with cell state and with cell
quality, and not in genes that name a cell type.

The full table has the statistics behind the ranking:

``` r

head(cm, 5)
#>   cluster n_cells    gene       auc      lfc   rate_in  rate_out detected_in detected_out
#> 1       1      28 HSP90B1 0.9437472 3.996272  22.39700 1.4037614   0.9642857   0.27332759
#> 2       1      28    PPIB 0.9415631 3.578787  27.10910 2.2694143   1.0000000   0.37438989
#> 3       1      28    MZB1 0.9218449 6.486863  22.28065 0.2479979   0.8571429   0.05512489
#> 4       1      28    SUB1 0.9116269 2.825645  32.49020 4.5844509   1.0000000   0.59890899
#> 5       1      28  JCHAIN 0.9008347 7.734864 164.07986 0.7697292   0.8214286   0.10422050
#>   dispersion     score
#> 1   4.344032 284.03292
#> 2   3.305259 392.76223
#> 3  11.252039 176.74881
#> 4   4.820880 232.95480
#> 5 247.634238  65.68854
```

`auc` is the chance that a cell of the cluster has a larger share of its
counts in the gene than a cell outside it. `rate_in` and `rate_out` are
counts per 10,000, and `detected_in` and `detected_out` the fractions of
cells with a count.

These tables have no p-values. The clusters were chosen on these counts,
so their genes differ between clusters in pure noise as well, and a test
on the same counts would call them significant.

## 5. One division

[`division_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md)
gives the genes that differ between the two parts of a division. The
first division, of all cells:

``` r

dm <- division_markers(fit, n = 8, node = 1)
aggregate(gene ~ child + n_cells, dm, paste, collapse = ", ")
#>   child n_cells                                                   gene
#> 1     3     912      B2M, NKG7, HLA-C, PFN1, TYROBP, CST7, HLA-B, GZMB
#> 2     2    2599 RPL13, RPL32, RPS27, RPL13A, RPS8, RPS12, RPL34, RPL39
```

The fit that divides the cells also groups the genes.
[`gene_blocks()`](https://diogro.github.io/scsbm/reference/gene_blocks.md)
lists those blocks with their share of the counts in each part:

``` r

gb <- gene_blocks(fit, n = 5, node = 1)
gb$share_1 <- round(gb$share_1, 3); gb$share_2 <- round(gb$share_2, 3)
gb$lfc <- round(gb$lfc, 2); gb$score <- round(gb$score)
head(gb, 6)
#>   node child_1 child_2 block n_genes share_1 share_2   lfc score                             genes
#> 1    1       2       3     2      40   0.256   0.135  0.92 27676    RPL13 RPL32 RPL13A RPL34 RPS27
#> 2    1       2       3    12      83   0.020   0.062 -1.67 14910         CYBA HLA-C SRGN PFN1 MYL6
#> 3    1       2       3     7      46   0.175   0.109  0.69 14108 RPS15A RPS28 RPS27A RPL35A RPL23A
#> 4    1       2       3     3     142   0.039   0.077 -0.98 10407      SERF2 B2M ARPC3 MYL12A CALM1
#> 5    1       2       3    13      80   0.019   0.044 -1.24  9145    HLA-B H3-3A SH3BGRL3 LSP1 ELOB
#> 6    1       2       3     4      27   0.163   0.112  0.54  7405    RPL41 RPL10 RPL27A RPL17 RPL28
```

A gene block is a set of genes whose share of the counts changes alike
between the two parts. It is not a co-expression module of `gensbm`,
which is a set of genes that vary together across donors.

## 6. More cells: a reference

Every test fits the model about 130 times, and every level of the tree
visits every cell. For many cells, `reference` clusters a random subset
and gives every other cell the cluster under which its counts are most
likely:

``` r

set.seed(2)
fit_ref <- cluster_cells(counts, reference = 1000, cores = 8)
```

``` r

fit_ref
#> scsbm clusters: 3511 cells, 1000 genes, 11 clusters
#>   test: matched noise, alpha 0.05, 20 tests, 10 divisions
#>   reference: 1000 cells clustered, 2511 assigned to the clusters
#>   sizes: 786 627 623 572 456 156 120 80 49 36 6
```

This took 9 min, against 46 min for every cell. It found 11 clusters
where the fit of every cell found 35. The adjusted Rand index between
the two is 0.32, and between the reference fit and the annotation 0.52.
With 1,000 cells the weaker divisions inside the types no longer pass
the test. The clusters agree best with the full tree cut at depth 3
(adjusted Rand index 0.69).

``` r

table(type, cluster = fit_ref$cluster)
#>                           cluster
#> type                         1   2   3   4   5   6   7   8   9  10  11
#>   CM CD4+ T                  3 247   2   0 590 283   0   0  17   2   0
#>   NK                         0   5   0 559   0   0   1   0  10   5  65
#>   naive B                    0   0 584   0   0   0   5   2   0   0   0
#>   naive CD4+ T               0   7   0   0  11 261   0   0   0   0   0
#>   EM CD8+ T                  0  84   0  11   1   0   1   0   1 145   3
#>   memory B                   2   0 110   0   1   0  24   3   0   0   0
#>   transitional stage B       0   0  84   0   0   0  12   0   0   0   5
#>   regulatory T               0  22   1   0  10  42   0   0   4   0   0
#>   EM CD4+ T                  0  53   0   0   7   4   0   0   0   0   0
#>   CD14+ monocyte            48   0   0   0   0   0   0   0   0   0   0
#>   naive CD8+ T               0   1   1   0   1  29   0   0   0   0   0
#>   CD14-low, CD16+ monocyte  28   1   0   0   0   0   0   0   1   0   0
#>   plasmablast               22   0   0   0   0   0   2   0   0   0   0
#>   other                     17  36   4   2   6   4   4   1   3   4   7
```

A type needs enough cells in the reference to be found. The cells of a
type that was not found are assigned to the clusters of other types, and
nothing tests whether a cell belongs to the cluster it is given.
`fit$margin` is the log-likelihood of a cell’s cluster over the next
best one, which says how clearly the cell was placed and not whether the
cluster suits it.

## 7. Another donor

[`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
carries the clusters of a fit to other cells. Here the cells of a second
donor (3,146 cells) are assigned to the clusters of the first:

``` r

cells2 <- which(donor == largest[2])
counts2 <- read_cells(cells2)
type2 <- tidy_types(cell_type[cells2])
```

``` r

new <- assign_cells(fit, counts2, cores = 8)
```

``` r

group2 <- ancestor(fit, 3)[as.character(new$cluster)]
table(type = type2, group = group2)
#>                       group
#> type                     7   8   9  10  11  12  13
#>   naive CD4+ T           0 924   3   0   0   0   0
#>   CM CD4+ T              0 509 146   0   0   3   4
#>   naive B                0   0   0 402  15   0   0
#>   NK                     0   0   2   0   0   0 277
#>   EM CD8+ T              0   0 135   0   1   0 130
#>   naive CD8+ T           0 157   3   0   0   0   0
#>   regulatory T           0  77  19   0   0   0   0
#>   transitional stage B   0   0   0  71  16   0   0
#>   memory B               0   0   0  45  24   0   0
#>   CM CD8+ T              0  44  18   0   0   0   0
#>   EM CD4+ T              0  13  32   0   0   0   0
#>   other                  4   5  29   0   1  18  19
```

The table shows the second donor’s cells by the group of their cluster
at depth 3, as in section 3. The assignment took 3 s. At that depth its
adjusted Rand index with the second donor’s annotation is 0.42, against
0.54 for the first donor’s own cells. Differences between donors other
than depth are not modelled, and a cell type that the first donor lacks
has no cluster to go to.

## 8. From clusters to gene networks

The cluster of every cell is what `scsbm` hands on. With the cells of
many donors clustered together, the labels go to
[`gensbm::aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.html),
which sums each donor’s cells within each cluster for the analysis of
gene co-expression across donors. A sketch, for counts and clusters of
all the donors (not run in this article):

``` r

cell_data <- data.frame(donor = donor, cluster = fit_all$cluster)
pb <- gensbm::aggregate_pseudobulk(counts_all, sample_id = "donor", cell_type = "cluster",
                                   col_data = cell_data, normalize = "deviance")
```

## How this was run

    #> Fits of 2026-12-12: scsbm 0.0.0.9000, rgraphtool 0.10.0, R 4.5.2, 8 cores.

The code shown above was run from top to bottom, in a directory holding
`onek1k.h5ad`, by
[`tools/vignettes/onek1k-precompute.R`](https://github.com/diogro/scsbm/blob/main/tools/vignettes/onek1k-precompute.R),
and the tables and figures are its results.

## References

Yazar S, Alquicira-Hernandez J, Wing K, et al. (2022). Single-cell eQTL
mapping identifies cell type-specific genetic control of autoimmune
disease. Science 376, eabf3041.

Grabski IN, Street K, Irizarry RA (2023). Significance analysis for
clustering with single-cell RNA-sequencing data. Nature Methods 20,
1196-1202.

# Calibration

Scripts that check a method before anything relies on it. Each script runs
on its own (`Rscript tools/calibration/<script>.R`), seeds itself, and prints
a summary.

## `calib-noise.R`

Simulated UMI counts, 1000 cells x 500 genes, library sizes and gene means
varying, negative binomial (NB) noise with one size for every gene and cell.
Run on 2026-12-09 with rgraphtool 0.9.0, 5 replicates per setting:

```bash
Rscript tools/calibration/calib-noise.R 5 calib-noise.csv 8
```

**Pure noise (one cell type): runs out of 5 with one cell block, and the
range of cell blocks found.**

| NB size | knn_shuffled | knn_leiden | knn_sbm (finest / next level) | bip_gpa | bip_yl |
|---|---|---|---|---|---|
| Poisson | 5/5 | 0/5 (6-7) | 0/5 (43-72 / 5) | 5/5 | 5/5 |
| 100 | 5/5 | 0/5 (6) | 0/5 (36-55 / 6) | 4/5 (1-3) | 4/5 (1-2) |
| 30 | 5/5 | 0/5 (5-6) | 0/5 (38-60 / 5) | 2/5 (1-4) | 1/5 (1-11) |
| 10 | 5/5 | 0/5 (5-6) | 0/5 (44-72 / 7) | 0/5 (8-14) | 0/5 (30-47) |
| 3 | 5/5 | 0/5 (5-8) | 0/5 (37-59 / 4) | 0/5 (24-31) | 0/5 (364-548) |

- The nested SBM on a neighbour graph does not return one block on noise.
  It finds about 40-70 fine blocks and 4-7 at the next level. These are real
  compressions (the fits beat one block by about 6000 nats): the neighbour
  graph of noisy points is a geometric graph, with local structure the SBM
  describes. Shuffling its edges (the control of Morelli et al. 2021) removes
  that structure and gives one block every time, so that control tests the
  graph, not the data.
- The bipartite count model gives one block on Poisson noise, and mostly at
  NB size 100. Overdispersion within a type is read as structure: blocks
  appear from size 30 and grow quickly below it. The Yen & Larremore edge
  prior (`bip_yl`) splits far more than graph-tool's unipartite prior
  (`bip_gpa`).
- Leiden at resolution 1 returns 5-8 clusters whatever the data.

**Six planted types (30, 25, 20, 13, 10, 2%), 25 marker genes each: mean best
ARI over hierarchy levels, and mean F1 of the best block for the rare type.**

| NB size | lfc | knn_leiden | knn_sbm | bip_gpa | bip_yl |
|---|---|---|---|---|---|
| 30 | 0.5 | 0.43 / 0.07 | 0.24 / 0.16 | 0.50 / 0.10 | 0.50 / 0.17 |
| 30 | 1 | 0.99 / 0.79 | 0.73 / 0.90 | 0.97 / 0.91 | 0.81 / 0.97 |
| 30 | 2 | 1.00 / 1.00 | 0.92 / 1.00 | 0.80 / 1.00 | 0.54 / 1.00 |
| 10 | 0.5 | 0.24 / 0.07 | 0.13 / 0.13 | 0.15 / 0.10 | 0.07 / 0.12 |
| 10 | 1 | 0.93 / 0.30 | 0.75 / 0.66 | 0.56 / 0.49 | 0.35 / 0.62 |
| 10 | 2 | 1.00 / 1.00 | 0.94 / 1.00 | 0.52 / 1.00 | 0.29 / 0.83 |

- Leiden's high ARI is partly luck: it returns about 6 clusters on any of
  these data, and 6 types were planted.
- The bipartite hierarchies are shallow (for example 14 cell blocks, then 1),
  so the extra blocks from overdispersion are not merged back at a higher
  level. `bip_gpa` is the best method at NB size 30 and lfc 1, and degrades
  with overdispersion.
- The rare type (20 cells) is found by every method once its markers are
  strong (lfc 2).

Limits: one dispersion for all genes and independent noise per entry; only
up-regulated markers; 3 starts per fit and no consensus over runs; one
Leiden resolution.

## `calib-matched-null.R`

Divisive clustering with the bipartite model, in which every two-way split of
a set of cells must beat negative binomial noise matched to those cells. Same
data and design as `calib-noise.R`.

- Statistic: the description-length gain of the best two-cell-block fit over
  one cell block (flat bipartite SBM, `edge_prior = "unipartite"`). The
  two-block fit takes the best of 4 random starts and 6 warm starts (cells
  split on PC1, and at the median of each of the 5 most expressed genes).
- Null: 10 replicates with no cell structure but the node's library sizes,
  gene means and per-gene NB sizes (moment estimates against the library
  size without that gene). Each replicate is refitted the same way.
- Decision: p from a normal fitted to the null gains, split when
  p < 0.05 (n - 1) / (N - 1) for a node of n of the N cells (sc-SHC's
  correction for the tree). Nodes under 10 cells are not split.

Run on 2026-12-09 with rgraphtool 0.9.0, 5 replicates per setting (19 min
on 8 cores):

```bash
Rscript tools/calibration/calib-matched-null.R 5 calib-matched-null.csv 8
```

**Pure noise: runs out of 5 with one cluster** (`null` gain minus threshold
at the root, in nats).

| NB size | bip_gpa (nested, no null) | null | gain - threshold |
|---|---|---|---|
| Poisson | 5/5 | 3/5 | -4 to +3 |
| 100 | 4/5 | 5/5 | -192 to -3 |
| 30 | 2/5 (3-4 clusters) | 5/5 | -243 to -57 |
| 10 | 0/5 (7-13) | 5/5 | -1043 to -212 |
| 3 | 0/5 (25-30) | 5/5 | -2055 to -38 |

**Six planted types: mean ARI (mean rare-type F1), clusters found.**

| NB size | lfc | bip_gpa | null |
|---|---|---|---|
| 30 | 0.5 | 0.51 (0.14), 4-10 | 0.37 (0.07), 1-5 |
| 30 | 1 | 0.89 (0.93), 6-10 | 0.99 (0.84), 6-8 |
| 30 | 2 | 0.85 (1.00), 6-10 | 1.00 (0.93), 6-8 |
| 10 | 0.5 | 0.07 (0.08), 7-14 | 0.04 (0.04), 1-2 |
| 10 | 1 | 0.63 (0.51), 9-15 | 0.76 (0.61), 1-6 |
| 10 | 2 | 0.51 (1.00), 12-17 | 1.00 (0.92), 6-7 |

- With overdispersion the null is calibrated: all 20 noise datasets at NB
  size 100 or less give one cluster, with wide margins. Planted types are
  recovered exactly (ARI 1.00) at lfc 2 at both dispersions, where the
  nested fit without a null over-splits (ARI 0.51 at NB size 10).
- Poisson noise splits in 2 of 5 runs, by 1 and 3 nats. Under Poisson noise
  most fits find no real split and the null gains bunch up with a few
  outliers, so the normal approximation to their distribution is poor at
  this tail. Not resolved.
- Weak types (lfc 0.5) are mostly not found; the nested fit finds a few of
  them, at the price of splitting noise.
- About 20 times slower than one nested fit (80-250 s for 1000 cells): each
  tested node runs 11 x (1 + 10) fits.

Earlier versions, and what they taught:

1. Two random starts for the two-block fit, 3 null replicates, split when
   the gain beat their maximum and mean + 3 sd: 22 of 25 noise datasets gave
   one cluster. But the null fits often failed to find their best split, so
   that was partly luck: the thresholds were high because of search failures.
   Repeated fits of one dataset gave gains of -44 and +402. Random starts
   stall at a split that moves one cell, while the best split under NB noise
   often divides cells at the median of one highly expressed gene. Hence the
   warm starts.
2. With the stable search, only 14 of 25 noise datasets gave one cluster
   (root gains up to 9000 nats over threshold at NB size 3). The dispersion
   estimates scaled each gene's mean by the cell's library size, which
   includes that gene: a gene with 17% of the counts got NB size 4.6 for a
   true 3, so the null was too quiet for the genes that drive the split.
   With the true NB size, or the leave-gene-out estimate, the null gains
   matched the observed one (31-35k against 33k nats).
3. Estimating dispersions within the two halves of the observed split
   (`divisive(dispersion = "within")`) instead of pooled over the node was no
   better in version 1.

## `calib-onek1k.R`

The matched-null test of `calib-matched-null.R` (code in `lib-divisive.R`) on
real counts: OneK1K cells (CELLxGENE release, raw UMI counts) from the 3
donors with the most cells, extracted with `extract-onek1k-donors.R`. Per
donor: each large annotated type alone (up to 600 cells), the four lineages
naive B, NK, naive CD4 T and EM CD8 T (150 each), and naive vs central
memory CD4 T (300 each). Each set keeps its 1000 genes with the most counts.
Annotated types contain real subtypes and states, so a one-type set is not
pure noise. Run on 2026-12-09 (7 min on 8 cores):

```bash
Rscript tools/calibration/extract-onek1k-donors.R onek1k.h5ad onek1k 3
Rscript tools/calibration/calib-onek1k.R onek1k calib-onek1k.csv 8
```

**One annotated type: clusters found, by donor** (nested fit without a null
| matched null), with the genes separating the null fit's two largest
clusters.

| Type | Nested | Null | Genes of the first split |
|---|---|---|---|
| naive CD4 T | 6, 11, 12 | 1, 1, 1 | |
| naive B | 9, 9, 7 | 1, 3, 5 | IGKC vs IGLC2/3/6/7 (donor 2: kappa vs lambda light chain); NKG7, CCL5 (donor 3: likely NK or T doublets) |
| NK | 10, 12, 9 | 3, 1, 2 | PTGDS, CCL3, LAIR2 vs CD44 (maturity); KLRC2 (NKG2C, adaptive NK) |
| CM CD4 T | 11, 13, 11 | 3, 9, 9 | LGALS1, ANXA2, ITGB1, S100A11 (memory and effector genes), ISG15 (interferon), CCL5 |

**Mixtures: ARI with the annotations (clusters found).**

| Set | Nested | Null |
|---|---|---|
| lineages, donor 1 | 0.76 (9) | 0.78 (6) |
| lineages, donor 2 | 0.57 (9) | 0.65 (6) |
| lineages, donor 3 | 0.56 (15) | 0.68 (6) |
| naive vs CM CD4 T, donor 1 | 0.11 (11) | 0.12 (6) |
| naive vs CM CD4 T, donor 2 | 0.10 (12) | 0.00 (1) |
| naive vs CM CD4 T, donor 3 | 0.10 (12) | 0.10 (13) |

- Naive CD4 T, the most homogeneous type here, gives one cluster in every
  donor, where the nested fit gives 6-12.
- Most splits of one type follow known biology: the kappa/lambda light chain
  in naive B, adaptive (NKG2C+) and mature (PTGDS+) NK, memory and
  interferon programmes within central memory CD4 T. CM CD4 T is split into
  9 clusters in two donors, which looks like a continuum cut into pieces.
- The four lineages give 6 clusters (ARI 0.65-0.78, better than the nested
  fit); the first split separates the cytotoxic cells (GNLY, GZMB, NKG7).
- Naive and central memory CD4 T are not separated (ARI 0.1 by both
  methods), and in donor 3 the null splits them into 13 clusters along
  generic genes (EIF5B, CDC42SE2, G3BP2, BCLAF1). The null treats genes as
  independent given library size, so any programme shared by many genes,
  technical (cell quality, nuclear fraction) or biological, is structure to
  it.
- A split can leave a cluster of 1 cell (lineages, donor 1): MIN_CELLS
  applies to the node tested, not to its halves.
- 30-230 s per set, against 1-5 s for the nested fit.

## Planned

- `calib-mixology.R`: the 10x five-cell-line mixture (sc-mixology), with the
  cell line as ground truth. Reports ARI per hierarchy level and whether the
  bipartite model splits cell lines.
- `bench-schist.R`: runtimes on PBMC 3k and Baron pancreas, against the
  schist timings in Morelli et al. (2021), Table 3.

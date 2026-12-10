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
- Decision: split when the two-block fit is shorter than the one-block fit
  (gain > 0) and the gain is significant against a gamma distribution
  fitted to the null gains, at level 0.05 (n - 1) / (N - 1) for a node of n
  of the N cells (sc-SHC's correction for the tree). Nodes under 10 cells
  are not split; a half under 5 cells is set aside as outliers.

Run on 2026-12-09 with rgraphtool 0.9.0, 5 replicates per setting (16 min
on 8 cores):

```bash
Rscript tools/calibration/calib-matched-null.R 5 calib-matched-null.csv 8
```

**Pure noise: runs out of 5 with one cluster** (`null` gain minus threshold
at the root, in nats).

| NB size | bip_gpa (nested, no null) | null | gain - threshold |
|---|---|---|---|
| Poisson | 5/5 | 5/5 | -49 to -42 |
| 100 | 4/5 | 5/5 | -196 to -43 |
| 30 | 2/5 (3-4 clusters) | 5/5 | -251 to -58 |
| 10 | 0/5 (7-13) | 5/5 | -1053 to -216 |
| 3 | 0/5 (25-30) | 5/5 | -2082 to -45 |

**Six planted types: mean ARI (mean rare-type F1), clusters found.**

| NB size | lfc | bip_gpa | null |
|---|---|---|---|
| 30 | 0.5 | 0.51 (0.14), 4-10 | 0.36 (0.06), 1-5 |
| 30 | 1 | 0.89 (0.93), 6-10 | 0.99 (0.87), 6-8 |
| 30 | 2 | 0.85 (1.00), 6-10 | 1.00 (0.93), 6 |
| 10 | 0.5 | 0.07 (0.08), 7-14 | 0.04 (0.04), 1-2 |
| 10 | 1 | 0.63 (0.51), 9-15 | 0.77 (0.61), 1-6 |
| 10 | 2 | 0.51 (1.00), 12-17 | 1.00 (0.75), 5-7 |

- Calibrated at every dispersion: all 25 noise datasets give one cluster.
  Planted types are recovered almost exactly (ARI 0.99-1.00) at lfc 1-2 with
  NB size 30 and at lfc 2 with NB size 10, where the nested fit without a
  null over-splits (ARI 0.51).
- Weak types (lfc 0.5) are mostly not found; the nested fit finds a few of
  them, at the price of splitting noise. The rare (2%) type is sometimes
  merged with another at NB size 10 (F1 0.75 at lfc 2).
- 7-240 s for 1000 cells against 4 s for one nested fit: each tested node
  with a positive gain runs 11 x (1 + 10) fits. Nodes where the SBM prefers
  one block cost one fit.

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
3. With a normal fit to the null gains and no condition on the sign of the
   gain, Poisson noise split in 2 of 5 runs by 1 and 3 nats. Both gains
   were negative: the best "split" moved one cell and cost about 45 nats,
   in data and null alike (null gains bunched at -50 with outliers at
   -106), so -42 beat -46. Hence gain > 0. Under NB noise the null gains
   are positive and right-skewed (skew 0.65 and 0.14 in two cases of 24
   replicates; a gamma by moments predicts 0.4 and 0.1), hence the gamma.
4. Refusing every split with a half under 5 cells let 2 odd NK cells hide a
   449/149 split of the others (the 2-cell split was the best one, 22,000
   nats over threshold, and stopped the tree). Such halves are now set
   aside as outliers and the tree goes on.
5. Estimating dispersions within the two halves of the observed split
   instead of pooled over the node was no better in version 1. The option
   was dropped.

### Count splitting

`calib-matched-null.R ... split` runs the same design with count splitting
(Neufeld et al. 2024) in place of simulated noise: the counts are thinned
into two independent halves (beta-binomial with the estimated NB sizes), the
division is found on one half and tested on the other against 50
permutations of its cell labels. 2 min for the whole design on 8 cores.

| | matched null | count splitting |
|---|---|---|
| noise, runs with one cluster | 25/25 | 25/25 |
| NB size 30, lfc 0.5 / 1 / 2 (ARI) | 0.36 / 0.99 / 1.00 | 0.00 / 0.81 / 0.98 |
| NB size 10, lfc 0.5 / 1 / 2 (ARI) | 0.04 / 0.77 / 1.00 | 0.02 / 0.31 / 0.92 |
| seconds per dataset | 7-240 | 6-28 |

Calibrated and about 8 times cheaper, but weaker, as expected from finding
the division on half the counts; at NB size 10 and lfc 2 it also over-splits
(7-10 clusters for 6 types). A first version accepted a division when it
shortened the test half's description (no permutations). It was calibrated
with a margin of about 700 nats, the cost of stating a balanced division of
1000 cells, which the matched null cancels; ARI was 0.59 at lfc 1 with NB
size 30. Not run on OneK1K with the scripts; `cluster_cells(test = "split")`
gave 4 clusters (ARI 0.76) on one four-lineage set where the matched null
gave 6 (0.74).

### Rerun with the package function

Until 2026-12-10 these scripts ran their own copy of the method
(`lib-divisive.R`, now removed). They now call `scsbm::cluster_cells()` on
every gene with its default settings (`cluster_all_genes()` in `lib-sim.R`),
so the numbers describe the function users call. Same design, 5 replicates,
new random streams:

| | matched null | count splitting |
|---|---|---|
| noise, runs with one cluster | 25/25 | 25/25 |
| NB size 30, lfc 0.5 / 1 / 2 (ARI) | 0.32 / 0.99 / 1.00 | 0.00 / 0.78 / 0.99 |
| NB size 10, lfc 0.5 / 1 / 2 (ARI) | 0.03 / 0.71 / 1.00 | 0.00 / 0.35 / 0.97 |
| seconds per dataset | 6-416 | 11-50 |

The same as the script version within the spread between replicates. The
times are not comparable with the table above: the two runs overlapped on
one machine (16 processes on 10 cores).

## `calib-onek1k.R`

The matched-null test of `calib-matched-null.R` on
real counts: OneK1K cells (CELLxGENE release, raw UMI counts) from the 3
donors with the most cells, extracted with `extract-onek1k-donors.R`. Per
donor: each large annotated type alone (up to 600 cells), the four lineages
naive B, NK, naive CD4 T and EM CD8 T (150 each), and naive vs central
memory CD4 T (300 each). Each set keeps its 1000 genes with the most counts.
Annotated types contain real subtypes and states, so a one-type set is not
pure noise. Run on 2026-12-09 (6 min on 8 cores):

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
| naive B | 9, 9, 7 | 1, 3, 5 | IGKC vs IGLC2/3/6/7 (donors 2 and 3: kappa vs lambda light chain) |
| NK | 10, 12, 9 | 2 (and 2 outlier cells), 1, 2 | PTGDS, CCL3, LAIR2 vs CD44 (maturity); KLRC2 (NKG2C, adaptive NK) |
| CM CD4 T | 11, 13, 11 | 3, 9, 8 | LGALS1, ANXA2, ITGB1, S100A11 (memory and effector genes), ISG15 (interferon), CCL5 |

**Mixtures: ARI with the annotations (clusters found).**

| Set | Nested | Null |
|---|---|---|
| lineages, donor 1 | 0.76 (9) | 0.78 (5, 1 outlier cell) |
| lineages, donor 2 | 0.57 (9) | 0.65 (6) |
| lineages, donor 3 | 0.56 (15) | 0.68 (6) |
| naive vs CM CD4 T, donor 1 | 0.11 (11) | 0.12 (6) |
| naive vs CM CD4 T, donor 2 | 0.10 (12) | 0.00 (1) |
| naive vs CM CD4 T, donor 3 | 0.10 (12) | 0.19 (8, 3 outlier cells) |

- Naive CD4 T, the most homogeneous type here, gives one cluster in every
  donor, where the nested fit gives 6-12.
- Most splits of one type follow known biology: the kappa/lambda light chain
  in naive B, adaptive (NKG2C+) and mature (PTGDS+) NK, memory and
  interferon programmes within central memory CD4 T. CM CD4 T is split into
  8-9 clusters in two donors, which looks like a continuum cut into pieces.
- The four lineages give 5-6 clusters (ARI 0.65-0.78, better than the nested
  fit); the first split separates the cytotoxic cells (GNLY, GZMB, NKG7).
- Naive and central memory CD4 T are not separated (ARI 0.0-0.2 by both
  methods). In donor 3 the null gives 8 clusters, the first split along
  memory genes (KLRB1, S100A11, LGALS1, ITGB1, S100A4), so it follows the
  right biology without matching the annotation. The null treats genes as
  independent given library size, so any programme shared by many genes,
  technical (cell quality, nuclear fraction) or biological, is structure to
  it.
- 25-210 s per set, against 2-5 s for the nested fit.

**Rerun with `cluster_cells()` (2026-12-10, 11 min on 8 cores).** Clusters
by donor, with the script version in brackets:

| Set | `cluster_cells()` |
|---|---|
| naive CD4 T | 1, 1, 1 (1, 1, 1) |
| naive B | 1, 3, 4 (1, 3, 5) |
| NK | 2 and 2 outlier cells, 3, 2 (2 and 2 outliers, 1, 2) |
| CM CD4 T | 4, 5, 10 (3, 9, 8) |
| lineages, ARI | 0.82, 0.66, 0.65 with 5-7 clusters (0.78, 0.65, 0.68 with 5-6) |
| naive vs CM CD4 T, ARI | 0.05, 0.18, 0.25 (0.12, 0.00, 0.19) |

- Naive CD4 T is one cluster in every donor again, and the lineages are
  recovered as before. The number of clusters inside the heterogeneous types
  (CM CD4 T, NK in donor 2) changes between runs: those divisions are near
  the threshold (NK donor 2: 71 nats over it) and depend on the random
  noise replicates and starts. Per-cell stability over repeated runs is the
  missing piece.
- The script now names the genes of the first division with
  `division_markers()`, which then ranked by a Poisson score that favours abundant genes
  (the table above ranked by log ratio). Lineages: CD74, HLA-DRA, IGKC, IGHM
  against NKG7, GNLY, CCL5 (B cells against cytotoxic cells, with the naive
  CD4 T on the B side). Naive B, donor 2: IGKC against IGLC2/3/6. NK donor
  1: the 2 outlier cells carry haemoglobin (HBB, HBA1, HBA2). In CM CD4 T
  and most other one-type sets the first division sets ribosomal genes
  (RPS, RPL, EEF1A1) against MALAT1 and mitochondrial genes, the usual
  signature of cell quality or nuclear fraction, not of a subtype.
- 43-418 s per set.

## `calib-onek1k-quality.R`

Are the divisions inside one annotated type strata of cell quality? The
first division of most one-type sets lists ribosomal genes against MALAT1
and mitochondrial genes. Each type of each donor is fitted with its 1000
genes with the most counts, and again without quality genes (mitochondrial,
ribosomal protein, MALAT1, NEAT1). Run on 2026-12-10 (49 min on 8 cores):

```bash
Rscript tools/calibration/calib-onek1k-quality.R onek1k calib-quality.csv 8
```

**The two parts of the first division** (larger / smaller part; AUC is the
chance that a cell of the larger part exceeds one of the smaller). Quality
genes hold 49-69% of the counts, which is the share of the score a division
unrelated to them would give them.

| Set | Parts | Quality genes: counts, score | UMI (AUC) | Mitochondrial (AUC) | Ribosomal (AUC) | MALAT1 (AUC) |
|---|---|---|---|---|---|---|
| CM CD4 T, donor 1 | 565/35 | 0.68, 0.27 | 3370/3604 (0.40) | 0.022/0.026 (0.43) | 0.52/0.35 (0.99) | 0.052/0.042 (0.67) |
| CM CD4 T, donor 2 | 462/138 | 0.69, 0.78 | 4354/2688 (0.69) | 0.025/0.038 (0.25) | 0.52/0.43 (0.96) | 0.060/0.113 (0.11) |
| CM CD4 T, donor 3 | 335/265 | 0.69, 0.83 | 5080/3774 (0.62) | 0.022/0.023 (0.48) | 0.53/0.49 (0.77) | 0.051/0.085 (0.00) |
| NK, donor 2 | 146/133 | 0.53, 0.49 | 2824/3180 (0.40) | 0.033/0.035 (0.51) | 0.26/0.33 (0.01) | 0.096/0.084 (0.62) |
| NK, donor 3 | 96/85 | 0.53, 0.53 | 2954/3353 (0.39) | 0.036/0.033 (0.55) | 0.27/0.34 (0.02) | 0.098/0.073 (0.78) |
| naive B, donor 1 | 375/216 | 0.68, 0.02 | 2181/2214 (0.49) | 0.032/0.033 (0.47) | 0.51/0.51 (0.51) | 0.056/0.054 (0.51) |
| naive B, donor 2 | 258/159 | 0.69, 0.02 | 3433/3357 (0.52) | 0.036/0.037 (0.47) | 0.51/0.50 (0.56) | 0.054/0.058 (0.45) |

**Clusters with all genes | without quality genes (ARI between the two).**

| Type | Donor 1 | Donor 2 | Donor 3 |
|---|---|---|---|
| CM CD4 T | 3 \| 3 (0.80) | 8 \| 6 (0.09) | 9 \| 6 (0.07) |
| naive CD4 T | 1 \| 2 | 1 \| 2 | 1 \| 2 |
| NK | 2 \| 1 | 2 \| 1 | 2 \| 2 (0.19) |
| naive B | 3 \| 2 (0.71) | 3 \| 2 (0.43) | 1 \| 3 |

- Not quality in the usual sense: the mitochondrial fraction does not differ
  between the parts (AUC 0.43-0.55 in all but one set), and total UMI
  differs weakly (0.39-0.69).
- The parts differ in the ribosomal fraction (AUC 0.96-0.99 or 0.01-0.02 in
  five sets) and, in CM CD4 T of donors 2 and 3, in MALAT1: the MALAT1-high
  part has 26-38% fewer UMI. That is the pattern of cells with little
  cytoplasm, or of a translation programme (resting against active cells);
  these data cannot tell which.
- Naive B divisions are not on this axis at all (2% of the score): the
  light chain. Ribosomal genes appear among their markers only because they
  are abundant. A division's share of score in a gene set means something
  only against the set's share of the counts.
- Removing the genes does not remove the axis, and uncovers others. CM CD4 T
  keeps 6 clusters. Naive CD4 T, one cluster with all genes, gives two in
  every donor without them: in donors 1 and 2 along translation genes the
  filter did not name (EEF1A1, TPT1, EEF1G, EEF1B2, NACA, at log2 ratios of
  0.3-0.4), in donor 3 along immediate-early genes (JUN, FOS, JUNB, DUSP1),
  the response to handling that the neighbour-graph SBM also follows.
  Dropping genes is therefore not a way to control this.

**Marker score.** The runs above ranked markers by a Poisson likelihood
ratio, which grows with abundance whatever the gene's noise. The score is
now that ratio divided by the gene's dispersion within the parts, and
`division_markers(by = "lfc")` ranks by log ratio among genes with a score
of at least 5. First divisions of five sets (donors 2 and 3, 600 cells at
most, 2026-12-10):

| Set | Quality genes: counts, Poisson score, score | Top by log ratio |
|---|---|---|
| CM CD4 T, donor 2 | 0.69, 0.82, 0.56 | CFLAR, AKAP9, XIST, LUC7L3 against BCAP31, HNRNPM, EEF2 |
| CM CD4 T, donor 3 | 0.68, 0.68, 0.50 | MYO1F, CCL5, LGALS1, NKG7 against EIF3E, EEF1G, EEF1B2 |
| NK, donor 2 | 0.53, 0.40, 0.43 | KLRC2 against FCER1G, PDIA6, WDR1 |
| NK, donor 3 | 0.52, 0.53, 0.48 | KLRC2, TRAC, GAS5 against IGFBP7, SPON2, PRF1 |
| naive B, donor 3 | 0.68, 0.63, 0.41 | NEAT1, GNLY, NEMF against UQCRB, RPS5, RPLP0 |

- The dispersion brings the quality genes' share of the score below their
  share of the counts in four of the five sets, but they still head the
  ranking by score in CM CD4 T and naive B: there the ribosomal against
  MALAT1 axis is the division, not an artefact of the ranking.
- The ranking by log ratio shows what else moves. NK: KLRC2 against FCER1G,
  the adaptive NK phenotype, in both donors. CM CD4 T, donor 3: effector
  genes (CCL5, NKG7, LGALS1) on the MALAT1 side. CM CD4 T, donor 2: long,
  nuclear-retained transcripts (XIST, LUC7L3, AKAP9) on the MALAT1 side,
  which points to cells with little cytoplasm.
- Naive B of donor 2 was not divided in this run (3 clusters in two earlier
  runs): another division near the threshold.

**Cluster markers.** `cluster_markers()` compares each cluster with all
other cells and ranks by AUC by default, as scran's `scoreMarkers()` does.
Donor 2, four lineages (150 cells each, 1000 genes, 5 clusters in 59 s on 8
cores):

| Cluster (annotation) | Top by AUC | Top by log ratio |
|---|---|---|
| 88 cells (naive B) | IGKC, CD74, HLA-DRA, RPL18A, IGHM | IGKC, FCER2, MEF2C, HLA-DMB, TCL1A |
| 61 cells (naive B) | IGLC2, IGHM, CD74, HLA-DRA, CD79A | IGLC3, IGLC2, IGLC1, CD79A, IGHD |
| 152 cells (naive CD4 T) | RPS14, TPT1, RPL32, RPS15A, RPS25 | PRKCQ-AS1, NOSIP, LDHB, CD27, FLT3LG, IL7R |
| 134 cells (EM CD8 T, 18 NK) | CCL5, CMC1, GZMK, IL32, CD8B | GZMK, CD8B, CD8A, DUSP2, CMC1 |
| 165 cells (NK, 33 EM CD8 T) | NKG7, FGFBP2, B2M, PFN1, GZMB | FCER1G, SPON2, CLIC3, TYROBP, PRF1 |

Both rankings name each lineage, and the two B clusters are the kappa and
lambda light chains. For naive CD4 T the AUC lists ribosomal genes (higher
in naive T cells than in the other lineages, and seen in every cell, so
they separate cells well), while the log ratio gives the usual naive T
markers. The two rankings answer different questions and are worth reading
together.

## `calib-onek1k-knn.R`

The schist pipeline (`lib-knn.R`: log-normalised counts, 20 PCs, k = 15
neighbour graph, nested SBM, best of 3 starts) on the naive CD4 T cells of
`calib-onek1k.R` (same cells and 1000 genes), on its shuffled neighbour graph
(the schist paper's control), and on 3 replicates of NB noise matched to
those cells (`nb_null_params()`), through the same pipeline. Run on
2026-12-09 (6 s on 8 cores):

```bash
Rscript tools/calibration/calib-onek1k-knn.R onek1k calib-onek1k-knn.csv 8
```

| Donor (cells) | SBM levels, data | SBM levels, matched noise | Leiden, data / noise | Shuffled graph |
|---|---|---|---|---|
| 1 (279) | 12-1 | 13-2-1, 4-1, 8-1 | 6 / 5-7 | 1 |
| 2 (600) | 27-5-1 | 18-1, 31-2-1, 31-3-1 | 4 / 7-8 | 1 |
| 3 (600) | 38-5-1 | 36-2-1, 22-3-1, 31-3-1 | 6 / 7-8 | 1 |

- The neighbour-graph SBM finds as many fine blocks in noise matched to
  these cells (4-36) as in the cells themselves (12-38). Its fine blocks are
  no evidence of cell types; the matched-null divisive test gives one
  cluster for these sets.
- The shuffled-graph control gives one block every time, in data and noise
  alike, so it cannot tell them apart.
- The coarse level has 5 blocks in the data of donors 2 and 3 against 2-3 in
  noise. Its first split follows immediate early genes (FOS, JUN, DUSP1,
  KLF6, PPP1R15A), the stress response that tissue dissociation induces:
  real covariation, but technical.

## Planned

- `calib-mixology.R`: the 10x five-cell-line mixture (sc-mixology), with the
  cell line as ground truth. Reports ARI per hierarchy level and whether the
  bipartite model splits cell lines.
- `bench-schist.R`: runtimes on PBMC 3k and Baron pancreas, against the
  schist timings in Morelli et al. (2021), Table 3.

# Roadmap

The aim is a tool people outside this lab would choose. Today
[`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
is calibrated on noise, but it has no answer for pooled donors, its
divisions near the threshold change between runs, it is slow, and it has
never been compared with sc-SHC (Grabski, Street & Irizarry 2023), which
makes the same promise. The phases below are in the order they should be
done. Phase 1 comes first because its result decides how much of the
rest is worth building around the SBM statistic.

Every phase ends with numbers in `tools/calibration/README.md`,
including the ones that go against scsbm.

## 0. Housekeeping

- `DESCRIPTION` still describes neighbour-graph fits, consensus with
  per-cell probabilities and label transfer by description length.
  Rewrite it to say what the package does.
- Done: `calib-cell-lines.R` and `calib-reference.R` are in the
  calibration README (rgraphtool 0.10.0). A pure cell line is divided
  into 24-41 clusters, which the phases below have to answer.

## 1. Comparison with sc-SHC

Script: `tools/calibration/calib-scshc.R`, with sc-SHC code kept in
`lib-scshc.R`. `scSHC` is not added to DESCRIPTION, since only this
script uses it.

### Rules, fixed before any run

1.  sc-SHC runs at its published defaults (2500 features, 30 PCs, alpha
    0.05), and scsbm at its own defaults. Neither is tuned on the
    comparison data.
2.  A second run gives both methods the same genes (the 1000 with the
    most counts), to separate the method from the gene selection.
3.  Same cells, same cores, same alpha. Each dataset is run with 5
    seeds.
4.  Metrics and datasets are the ones listed here. Any added later is
    marked as added later.
5.  All results are reported, per dataset and not only as means.

### Data

| Set | Truth | What it tests |
|----|----|----|
| NB noise, Poisson to size 3 (`lib-sim.R`) | one cluster | level, under scsbm’s own null model |
| Noise drawn from sc-SHC’s null (Poisson log-normal, correlated genes) | one cluster | level, under sc-SHC’s own null model |
| Noise from a third model (real one-type cells with genes permuted across cells within library-size strata) | one cluster | level, under neither model |
| Planted types, lfc 0.5 / 1 / 2, NB size 30 / 10 | 6 types, one at 2% | power, rare type |
| Pure 293T, pure Jurkat | one line | level on real cells |
| Jurkat:293T 50:50 and 99:1, five lung lines | cell line (genotype) | power on real cells, rare line |
| OneK1K one-type sets | none | how many pieces, and whether the two methods cut the same cells |
| OneK1K lineages, naive vs CM CD4 T | annotation | agreement with annotation |
| OneK1K cells of one type pooled over 3 donors | no division by donor | batch (sc-SHC with `batch`, scsbm after phase 4) |

Simulating noise from each method’s own null and from a third model
matters: noise from `lib-sim.R` alone would favour scsbm.

### Metrics

- Noise: fraction of datasets with one cluster, and clusters found.
- Truth known: ARI, clusters found, F1 of the best cluster for the rare
  type.
- Stability: ARI between runs of the same data with different seeds.
- Cost: wall time, core-hours and peak memory at 1k, 5k and 20k cells.

### Which part does the work

Both methods are a statistic, a search and a null. If one wins, the
comparison should say which part is responsible, so cross them on the
planted-type and cell-line sets:

|  | scsbm null (NB, independent genes) | sc-SHC null (correlated genes) |
|----|----|----|
| SBM description-length gain, SBM search | [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md) | new |
| sc-SHC statistic, hierarchical clustering on PCs | new | `scSHC()` |

The claim that the SBM is the right choice is the top row against the
bottom row at the same null. The off-diagonal cells need the null
simulators to be callable on their own: `.simulate_null()` already is,
and sc-SHC’s has to be lifted from its source.

### What the result decides

- SBM statistic has more power at the same level: continue as planned,
  and the comparison is the centre of the paper.
- Equal power: scsbm’s case rests on needing no PCA and on gene blocks.
  Speed (phase 5) becomes the priority, since sc-SHC is the cheaper way
  to get the same answer.
- Less power: find out where it is lost before building more. Candidates
  are the flat two-block statistic (a division that needs three blocks
  to show), the gene selection, and the search.
- sc-SHC’s null cuts continua into fewer pieces: take a null with shared
  programmes into scsbm (see phase 3).

## 2. Stability

Divisions near the threshold change between runs (CM CD4 T: 3, 9, 8
clusters, then 4, 5, 10). Two sources, treated separately.

- **Noise in the test.** With 10 null replicates the threshold itself is
  uncertain. Add replicates in rounds until the decision is clear either
  way (a sequential rule with a fixed maximum, its level checked with
  `calib-matched-null.R`). Far from the threshold this stops early,
  which is also the first speed gain of phase 5.
- **Noise in the search.** Repeated fits of the same node find different
  divisions. Report it: `cluster_cells(runs = n)` repeats the whole tree
  with different seeds and returns, per cell, the fraction of runs in
  which it stays with its cluster, and per division, the fraction of
  runs in which it appears. This is invariant 5’s missing consensus.
- Done when: on the OneK1K one-type sets the ARI between two calls is
  reported by default, and a user can see which clusters to trust.

## 3. The null and continua

Real cells of one type reject the null along axes shared by many genes
(ribosomal against MALAT1, immediate-early genes), because the null
treats genes as independent given library size. Removing genes does not
help (`calib-onek1k-quality.R`).

- Test a null with a few shared factors: estimate low-rank gene
  covariation at the node and simulate noise that keeps it, as sc-SHC
  does with its gene covariance. Risk: a factor estimated at a node with
  two real types absorbs the difference between them and removes the
  power. Check with planted types and the cell lines.
- Report what kind of structure a division is: a gap or a gradient. One
  candidate is the distribution of cell margins (`fit$margin`), bimodal
  for types and flat for a continuum.
- Untested from before: the bipartite model on presence/absence or on a
  variance-stabilised integer transform.
- Done when: CM CD4 T is cut into fewer pieces without loss of ARI on
  the lineages, cell lines and planted types.

## 4. Donors and batches

Nothing is modelled yet, and most datasets pool donors. Design question
first, then code. Candidates:

1.  **Donor-specific gene nodes.** Gene g in donor d is its own node in
    the bipartite graph. Degree correction then gives each gene its own
    mean in each donor, so a division of the cells by donor gains
    nothing. Native to the SBM and needs no change to the test. Needs
    the null to simulate within donor, and a check that small donors do
    not inflate the model cost.
2.  **Per-donor means in the null only.** As sc-SHC’s `batch`. Simpler,
    but the search may still find the donor division first and stop
    there.
3.  **Cluster within donor, match across.**
    [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
    per donor and
    [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
    between them. No new model, but types need enough cells in a single
    donor.

- New invariant for AGENTS.md once chosen: cells of one type pooled over
  donors give one cluster.
- Calibration: `calib-donors.R`. One type pooled over 3 and 10 OneK1K
  donors (one cluster expected), lineages pooled over donors (lineages
  expected, no donor clusters), and simulated donor effects on planted
  types.
- [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
  between datasets has the same gap and takes the same fix.

## 5. Scale

- Sequential null replicates (phase 2).
- At large nodes, test on a subsample of cells and divide all of them,
  so that small types are still found further down.
- Fewer fits per replicate: check whether the warm starts alone find the
  best division in noise as often as warm plus random starts.
- Benchmark at 10k, 50k and 200k cells with and without `reference`,
  against sc-SHC and Leiden. Report where rare types are lost under
  `reference`.
- Target: 50k cells in under an hour on 16 cores without `reference`.

## 6. What users touch

- `test_clusters(counts, labels)`: test a partition the user already has
  (Leiden clusters, a proposed subcluster), merging the ones that do not
  beat noise. Fits existing workflows, and is compared with sc-SHC’s
  `testClusters()`. Could come earlier: it reuses the calibrated test
  and needs none of phases 2 to 5.
- Cut the tree at a depth or at a stricter alpha without refitting.
- A test of belonging in
  [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md),
  so that a cell of a type without a cluster is flagged, not assigned.
- Valid gene tests on the held-out half of a count split (invariant 8).
- Plots: the tree with gains and p-values, an embedding coloured by
  cluster, marker dot plot. `ggplot2` and base engines.
- Vignette: cells -\>
  [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
  -\>
  [`gensbm::aggregate_pseudobulk()`](https://diogro.github.io/gensbm/reference/aggregate_pseudobulk.html)
  -\> gene modules.
- Release 0.1.0 when phases 1, 2 and 4 are done.

## Done

- rgraphtool 0.10.0: `knn_graph()`, sparse `bipartite_graph()`, edge
  multiplicities in the flat and nested bipartite states.
- [`cluster_cells()`](https://diogro.github.io/scsbm/reference/cluster_cells.md)
  with the matched-noise test and count splitting, on matrices,
  SingleCellExperiment and Seurat objects.
- [`cluster_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md),
  [`division_markers()`](https://diogro.github.io/scsbm/reference/division_markers.md),
  [`gene_blocks()`](https://diogro.github.io/scsbm/reference/gene_blocks.md).
- [`assign_cells()`](https://diogro.github.io/scsbm/reference/assign_cells.md)
  and `cluster_cells(reference = )`.
- `cores`: the nodes of a level, their replicates and fits share
  workers.
- [`vignette("onek1k")`](https://diogro.github.io/scsbm/articles/onek1k.md).
- Calibration: noise, planted types, OneK1K, cell quality, the
  neighbour-graph check, reference.

## Notes kept from earlier work

- `edge_prior = "unipartite"` (graph-tool’s `pclabel` prior) splits
  noise less and recovers planted types better than the Yen & Larremore
  prior. It is the default.
- The neighbour-graph SBM finds as many blocks in matched noise as in
  data. A null built from neighbour graphs of matched noise is the only
  valid comparison for it.
- Multiplicities in the unipartite SBM are a larger rgraphtool change,
  only if needed.
- Open: whether to select highly variable genes instead of the most
  abundant ones, and how that changes cell degrees.

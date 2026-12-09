# Calibration

Scripts that check a method before anything relies on it. Each script runs
on its own (`Rscript tools/calibration/<script>.R`), seeds itself, and prints
a summary.

Planned:

- `calib-noise.R`: shuffled neighbour graphs (degrees kept) and count
  matrices with each gene permuted across cells must give one cell block.
- `calib-mixology.R`: the 10x five-cell-line mixture (sc-mixology), with the
  cell line as ground truth. Reports ARI per hierarchy level and whether the
  bipartite model splits cell lines.
- `bench-schist.R`: runtimes on PBMC 3k and Baron pancreas, against the
  schist timings in Morelli et al. (2021), Table 3.

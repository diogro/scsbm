# Developing scsbm

How to build, test and check `scsbm`. The rules any change must respect
are in [`AGENTS.md`](https://diogro.github.io/scsbm/AGENTS.md).

## Environment

- R \>= 4.1.0 and [`rgraphtool`](https://github.com/diogro/rgraphtool)
  at the version required in `DESCRIPTION`. rgraphtool needs a C++23
  toolchain.
- Development tools: `roxygen2`, `testthat (>= 3.0.0)`, `pkgload`.
- Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` for tests and
  benchmarks. Threads in rgraphtool are set with
  [`rgraphtool::rgraphtool_set_num_threads()`](https://diogro.github.io/rgraphtool/reference/rgraphtool_threads.html)
  or `nthreads` arguments.

## Everyday workflow

``` bash
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local(stop_on_failure = TRUE)'
```

Test conventions follow `gensbm`: assert numbers against reference
computations, add a regression test for every bug fix, and seed every
stochastic test.

## Vignettes

`vignettes/onek1k.Rmd` runs no fit when it is built. Its chunks that
read the data or fit are marked `eval = FALSE`, and a hidden chunk loads
`vignettes/onek1k.rds`. That file is written by
`tools/vignettes/onek1k-precompute.R`, which runs every chunk a reader
sees, in order and as written, on the downloaded dataset (see the header
of the script). So:

- Code shown in the vignette must run from top to bottom on its own. A
  shown chunk that should not be run by the script takes `purl = FALSE`.
- Run the script again, with the installed `scsbm`, when the shown code
  or the fits change, and reread the prose of the vignette against the
  new numbers. `--smoke` checks in minutes that every chunk runs.

## R CMD check

``` bash
cd "$(mktemp -d)" && R CMD build <path-to-scsbm> && R CMD check --no-manual scsbm_*.tar.gz
```

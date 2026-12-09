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

## R CMD check

``` bash
cd "$(mktemp -d)" && R CMD build <path-to-scsbm> && R CMD check --no-manual scsbm_*.tar.gz
```

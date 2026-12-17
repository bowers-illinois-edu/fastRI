# Laptop diagnostics for the complete balance test

We ran these commands from fastperm with the same RItools checkout as
in the parent directory. R was 4.6.2 on macOS arm64 with R's default
BLAS, coin 1.4-6, libcoin 1.0-13 and bench 1.1.4. Each script runs
the correctness examples in test-full.R first. The txt files preserve
the console results, with non-ASCII formatting removed.

```sh
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript --vanilla dev/block-benchmark/diagnostics/coin.R
VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla dev/block-benchmark/diagnostics/profile.R
VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla dev/block-benchmark/diagnostics/sizes.R
Rscript --vanilla dev/block-benchmark/diagnostics/micro.R
```

In coin.txt the columns are units, draws, seed, seconds, coin p-value,
coin statistic and RItools statistic. We timed the coin formula call
through pvalue(). The earlier times in ../full-laptop.csv start at
the matrix interface. We used the same synthetic inputs. The draws
differ. For this full-rank example with equal blocks and half treated,
the randomization covariance of the centered treated totals is
n/4 times the pooled within-block covariance. Each block contributes
25 x 25 / 50 = 12.5 times its sample covariance. The n/50 blocks
receive equal weight in the pooled covariance. We checked the observed
statistics after multiplying RItools's value by 4/n. This relation
does not generally hold for unequal block sizes or treated fractions.
Coin 1.4-6 uses the simulated fraction with tolerance for ties.
RItools uses >= and includes the observed statistic once.

In sizes.txt the columns are seed, batch size (0 for RItools), seconds
and p-value. In profile.txt the percentages include time spent inside
called functions. In particular stopifnot is part of sample.int.
Use the percentages to locate work, not the absolute times for speed
comparisons. Rprof reported no line locations for the RItools source.
In micro.txt the single-call timings are in microseconds. The two
allocation tables per method show allocation sizes in bytes and
frequencies above 50,000 bytes. They do not measure peak memory.

## Other R packages

We timed coin here. We reviewed the other interfaces without timing them.

| Package | What we could compare |
| --- | --- |
| [coin](https://rdrr.io/cran/coin/man/IndependenceTest.html) | Blocked quadratic tests. The installed coin:::MonteCarlo calls compiled code for permuted linear statistics. Its [methods](https://rdrr.io/cran/coin/src/R/Methods.R) include the p-value convention. |
| [libcoin](https://cran.r-project.org/web/packages/libcoin/libcoin.pdf) | We could obtain permuted covariate totals and apply the RItools quadratic statistic for unequal blocks. |
| [ri2](https://search.r-project.org/CRAN/refmans/ri2/html/conduct_ri.html) | A custom test_function could compute the statistic with a blocked design. |
| [randomizr](https://declaredesign.org/r/randomizr/reference/block_ra.html) | Draw assignments with a fixed treated count in each block. |
| [Rfast](https://search.r-project.org/CRAN/refmans/Rfast/html/exact.ttest2.html) and [Rfast2](https://rdrr.io/cran/Rfast2/man/perm.ttest.html) | Their two-sample t-tests would be comparisons for a separate unblocked problem. Neither interface accepts this multivariate blocked design. |
| [permute](https://rdrr.io/cran/permute/man/shuffleSet.html) | Generate restricted permutations of indices and compute statistics separately. |
| [RcppAlgos](https://rdrr.io/cran/RcppAlgos/man/combinatoricsSample.html) | Sample combinations of 25 out of 50 with replacement across draws. We would still have to combine blocks and score assignments. |

## Follow-up search for "permutation test" R

We have not timed these methods.

- [flip](https://search.r-project.org/CRAN/refmans/flip/html/flip.html)
  can permute within strata. Its [npc](https://search.r-project.org/CRAN/refmans/flip/html/npc.html)
  function combines statistics across outcomes. Before timing it we
  would check whether it uses the same covariance as RItools.
- [simctest](https://search.r-project.org/CRAN/refmans/simctest/html/simctest.html)
  lets us supply a function that reports whether a draw falls in the
  tail. We can bound the risk of a different decision from the exact
  test at a prespecified cutoff. That bound does not guarantee a
  particular relative error for a small p-value.
- [fastPerm](https://github.com/bdsegal/fastPerm) differs from fastperm
  only in capitalization. For unblocked two-sample problems the authors
  group permutations by the number exchanged and model tail frequencies
  within groups. See the [paper](https://doi.org/10.1111/biom.12731).
- [ritest](https://github.com/grantmcdermott/ritest) supports randomization
  at the cluster level within strata for regression tests.
- [mantelhaen.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/mantelhaen.test.html)
  with exact = TRUE gives a reference for binary outcomes and binary
  treatment with fixed margins within strata.

## Direct libcoin timing and the time spent choosing random indices

Use fresh R sessions from the repository root. The second script
uses R's nonuniform Rounding option only as a timing diagnostic.
It discards the assignments and must not be used for inference.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript --vanilla dev/block-benchmark/diagnostics/libcoin.R
Rscript --vanilla dev/block-benchmark/diagnostics/index-cost.R
```

We used R 4.6.2 and libcoin 1.0-13. In libcoin.txt the columns
give units, draws, seed, seconds to generate and discard fastRI
batches, seconds for libcoin's LinStatExpCov and doTest together,
the observed libcoin quadratic statistic and its Monte Carlo p-value.
We requested the permuted statistics. We used the matrix interface
and the same synthetic data as in run-compiled.R. We timed the
compiled sampler first for both seeds. We timed the complete coin
and RItools tests separately in ../compiled-laptop.csv.

In index-cost.txt the columns give seed, R's sample.kind and seconds
to generate and discard 10,000 assignments of 10,000 units.
We reversed the order for the second seed. For the default method
R_unif_index draws from a power of two and retries out-of-range
indices. See [R's source](https://github.com/wch/r-source/blob/trunk/src/main/RNG.c).
In the [libcoin source](https://github.com/cran/libcoin/blob/master/src/libcoin.c)
C_Permute uses a scaled uniform draw. Our diagnostic isolates the
effect of sample.kind on our own code. It cannot apportion the
timing difference between packages.

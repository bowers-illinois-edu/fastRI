# Selecting a small treatment or control group

We tested three builds of fastRI 0.0.0.9006 with R 4.6.2.
We used the same sources on both machines. The laptop used
Apple clang 21 and Koelsch used GCC 15.3. Both used `-O2`.

## Three builds

- In baseline we used the public `cpp_smaller`.
- In numbered we drew one subset number when the number of sets
  fit in 53 bits. We used the [ordering by largest unit](https://doi.org/10.3390/a15020036).
  For two selected units we solved the quadratic for the larger
  unit. We checked both neighboring boundaries using integers.
  For more units we searched a table of binomial coefficients
  computed once per eligible stratum per call. For ten of
  10,000 we used the baseline method.
- In batched we used [Brackett-Rozinsky and Lemire's Algorithm 2](https://arxiv.org/pdf/2408.06213#page=7).
  We drew the largest group of positions that fit in 30 bits
  at each step of the partial shuffle. If we could draw only
  one we asked R for it directly. We used R for every random
  integer with Mersenne-Twister and Rejection in all three builds.

In private.py we copy the package into new directories. We change
only the `cpp_smaller` path for strata above 56 where we used
individual draws. In the two altered copies we prepare the table
or the groups before the first assignment in each call. That time
counts toward both tasks. In strata with a fixed assignment or equal arm sizes, we
use the existing code.

## Reproduce the comparison

We start at the package root in Bash or zsh. We need Python 3,
R with testthat and digest, a C++ compiler and the R build tools.
We use a new directory for each machine. We leave the installed
package alone. On Koelsch we activate mambaR461 and export
`PKG_CXXFLAGS=-O2` before building.

```sh
set -eo pipefail
root=$PWD
t=$(mktemp -d)
mkdir "$t/fastRI" "$t/experiment"
tar -cf - DESCRIPTION NAMESPACE LICENSE R man src/*.h src/*.cpp |
  tar -xf - -C "$t/fastRI"
cp dev/sparse-sampling/{*.R,*.py,*.sh,*.cpp,*.h} "$t/experiment"
cd "$t/experiment"
sh check.sh >check.log 2>&1
python3 run.py >run.log 2>&1
grep '^finished' run.log
```

We run the tests in test-maps.R against the same C++ definitions
we compile in the samplers. After timing began we widened the
index in the test helper for matrices with over two billion
entries. We reran test-maps.R on each machine. No timed code
changed. In test-streams.R we compare draws against independent
R calculations, including a change from individual to grouped
draws within a stratum. We also compare other samplers against
the baseline installation.

Once both machines finish we copy results.csv from each experiment
to laptop.csv or koelsch.csv in a directory with report.R. There
we run the following command.

```sh
Rscript --vanilla report.R
```

## Timing and verification

For each of seven [designs](../../docs/sparse-sampling.md) we time
two tasks. In labels we create the generator, return integer
labels 100 assignments at a time and discard the matrices.
In test we compute the observed treated sum, call
`sample_rank_sums()` once and compute the inclusive upper-tail
p-value. We include the observed assignment once in addition
to all the draws. We compute the scores before timing either task.
They are twice the midranks of outcomes sampled from 1 through
11 with seed 63.

We rotate which method goes first across seeds 901, 902 and 903.
We use a separate process per seed, task, design, method and
draw count. We warm up each process three times. We repeat short
calls with the same seed and save the mean elapsed seconds per
call. The repetitions improve timing precision. They provide no
additional independent assignments. The CPU column also includes
resetting the seed and recording time. Process peaks in MiB include
startup, warmup, repetitions and saving the result.

In a separate process we replay the seed for the final repetition.
For both tasks we compare the number of draws and the final RNG
state. We check all treatment counts in the replay. We hash
the ordered replayed labels in groups of 100 for comparison
across tasks and machines. We do not save the timed label matrices.
For the test we also compare every timed sum in that repetition
with the cross product of the replayed labels and the scores.
The sums here are integers below the exact limit. We verify
the number of ties, the inclusive upper tail and the p-value.

In summary.csv we give medians over seeds in seconds and MiB.
Each ratio divides the baseline median time by the alternative
median. The two columns ending in `_faster` count seeds for which
the method took less time than baseline. Small differences can
reflect other work on either machine. We used one numerical thread
per process. Koelsch had a one-minute load average of about 39 on 40 cores
before we started.

## Why grouping can require more draws

With 4 of 820 treated we could choose the first three positions
together. There are $820(819)(818) = 549{,}352{,}440$ ordered
triples. We have $2^{30}$ possible inputs. We can give each
triple just one input. We retry all three choices for nearly
half the inputs.

In [R's integer sampler](../../docs/integer-draws.md) we need
two calls to `unif_rand()` per 30-bit attempt. The expected number
of calls for a triple is twice the reciprocal of the success
probability. The last position needs one call per attempt with
success probability $817/1024$. In total we expect
$2(2^{30})/(820(819)(818)) + 1024/817 = 5.16$ calls.
Selecting one at a time takes $1024/820 + 1024/819 + 1024/818 +
1024/817 = 5.00$ calls on average.

We have yet to time two pairs. We can give each ordered pair
many inputs, so we would rarely retry. In R we can compute the
expected number of calls for two pairs.

```r
choices <- c(820 * 819, 818 * 817)
accepted <- floor(2^30 / choices) * choices
sum(2 * 2^30 / accepted)  # 4.001862
```

We count calls under independent uniform inputs. We still need
timings because the arithmetic and memory access also take time.

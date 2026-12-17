# Searching the sorted null sums in C++

I recommend keeping the C++ search in the CMRSS integration proposal.
With the same fastRI sampler in both versions, we cut the median time
for the combined test and all 500 lower confidence limits by 65 percent
on the laptop and 61 percent on Koelsch.

## Time and memory for the full analysis

We repeated the [500-unit experiment](cmrss-public.md) with four
Stephenson scores. We drew 10,000 assignments for each treatment
labeling for the test. We drew another 10,000 for each labeling for
the limits. We used direct sums, reused endpoint values and shared
treated ranks across scores in both versions. We changed only how
we searched the sorted null sums.

| Machine | Seed | R seconds | C++ seconds |
| --- | ---: | ---: | ---: |
| Laptop | 601 | 4.574 | 1.589 |
| Laptop | 602 | 4.428 | 1.561 |
| Laptop | 603 | 4.285 | 1.557 |
| Koelsch | 601 | 16.786 | 6.407 |
| Koelsch | 602 | 16.880 | 6.477 |
| Koelsch | 603 | 16.161 | 6.711 |

On the laptop we saved (4.428 - 1.561) / 4.428 = 64.7 percent.
On Koelsch we saved (16.786 - 6.477) / 16.786 = 61.4 percent.
Median peak memory rose from 304 to 327 MiB on the
[laptop](../dev/cmrss-benchmark/whole-tail-laptop.csv) and from
272 to 274 MiB on [Koelsch](../dev/cmrss-benchmark/whole-tail-koelsch.csv).
These are three repetitions on one synthetic data set.

## Ties and p-values

We kept the binary search from CMRSS's `whole_share_at_least()`.
In R, CMRSS extracts a row and calls `RIQITE::whole_compare()`
at each step. In [C++](../dev/cmrss-benchmark/whole-tail.cpp) we read
RIQITE's digits directly, starting with the most significant digit.
We discard only sums strictly below the observed sum, so we include
every tie. We never convert a large sum to a single R number.

For each seed we got the same one-sided p-values, combined test,
500 lower limits and final random number state on both machines.
The combined p-value was zero in every timed run. In a separate
64-unit example we got a combined p-value strictly between zero
and one. There we also checked each of the four p-values before
taking the minimum for each labeling.

We independently enumerated every treated pair with `gmp` for two
examples from CMRSS's `test-whole-number-cre.R`. For treated ranks
11 and 60 among 60 units with Stephenson parameter 10, we reproduced
65/1,770. For ranks 31 and 100 among 100 units with parameter 30,
we reproduced 71/4,950. On each machine we got the expected results
for all 60 new assertions and 158 earlier ones.

## Where to work next

In a separate [laptop profile](../dev/cmrss-benchmark/README.md)
for seed 602, R recorded the tail search in 243 of 366 samples
with the R version and 1 of 132 with C++. With C++ we saw R
computing treated ranks in 53 of 132 samples and computing the
observed sums in 50 of 132. I would next investigate whether we
can compute those four sums together.

We used private copies of the CMRSS functions. RIQITE compares each
sum with a single threshold when computing its own confidence limits.
We have no estimate of a speedup there.

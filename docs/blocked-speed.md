# Where to spend time on the blocked permutation test

The fastRI prototype took less than half the time of RItools in the
largest comparison. Coin still took less than half the time of the
prototype. I would keep C++ in dev/ while testing further ideas.

## Complete tests with the compiled sampler

We timed all three methods on the laptop for five covariates and 25
treated per block of 50. Each entry is the mean in seconds over
seeds 901 and 902. We excluded compilation. Coin includes formula
processing. We used the same input matrices for all three tests.

| Units | Draws | RItools | C++ sampler with R scoring | coin |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1,000 | 0.56 | 0.25 | 0.13 |
| 10,000 | 10,000 | 5.57 | 2.36 | 0.99 |
| 100,000 | 1,000 | 5.64 | 2.49 | 1.50 |
| 100,000 | 10,000 | 55.86 | 23.26 | 10.33 |

We replaced the R calls to sample.int() with a single compiled call
per batch. We still construct the matrix of assignment indicators.
Every simulated statistic, p-value and final random-number state
matched RItools. Coin uses different draws and a different convention
for computing Monte Carlo p-values. We checked its observed statistic
after scaling. See dev/block-benchmark/compiled-laptop.csv.

## Earlier laptop timings with the pure R sampler

We timed the complete test through the p-value. Each entry is the
mean in seconds for seeds 901 and 902.

| Units | Draws | coin | RItools | RItools with fastperm |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1,000 | 0.14 | 0.57 | 0.60 |
| 10,000 | 10,000 | 0.99 | 5.42 | 6.02 |
| 100,000 | 1,000 | 1.50 | 5.57 | 6.01 |
| 100,000 | 10,000 | 10.31 | 55.11 | 60.10 |

I timed [coin](https://rdrr.io/cran/coin/man/IndependenceTest.html)
separately on the same laptop. Coin includes formula processing here.
Both RItools versions start with the covariate matrix. For this design
we verified that the observed quadratic statistics agree after scaling.
Coin draws different assignments and uses a different convention for
Monte Carlo p-values. We cannot require identical p-values from coin.

## Why RItools took less time

At 100,000 units we draw within 100,000 / 50 = 2,000 blocks.
For 10,000 assignments both R versions call sample.int() 20 million
times. In a separate profile at 10,000 units, R spent about 69 percent
of sampled time inside sample.int() in both versions. This explains
why both have little to gain from faster scoring alone.

RItools fills a vector and scores it immediately. Fastperm indexes
a matrix for each block. It also builds the matrix before scoring
the batch. In the profile we saw R generating assignments in 91 percent
of samples for fastperm versus 84 percent for RItools. We saw R in
crossprod() in 7 percent versus 10 percent. These percentages do not
tell us how much time each extra step takes.

We also timed 2,000 draws for 10,000 units with three seeds. RItools
took a median 1.128 seconds. Fastperm took 1.197 seconds with 100 draws per batch. When we
reduced the batch to one draw, fastperm took 1.198 seconds.
None of the five batch sizes beat RItools. I would stop tuning batch
size for this case.

## What to try

Coin calls compiled code to permute and compute covariate totals.
I would try selecting just the 25 treated rows per block in compiled
code. We could accumulate the five treated totals as we draw, then
subtract their fixed expectations. We would avoid returning a large
assignment matrix when the caller wants only the statistic. We must
check ties because changing the order of addition can change rounding.
We have yet to time scoring during sampling.

For a pure R alternative we could split a block into five groups
of ten. We would need to randomize how many units receive treatment
in each group. Fixing five per group would change the design.

The profile, scripts and timings are in dev/block-benchmark/diagnostics/.
The package survey is in that directory's README.md.

## Tests before timing

I ran dev/block-benchmark/test-compiled.R with --reference-only.
The current R generator reproduced RItools's assignments for 25 of 50
with two seeds and batches of 1, 8 and 37. We also checked that
stopping early leaves the next random draw unchanged. For fixed blocks
we use fastperm's convention of consuming no random numbers.

The tests reuse the RItools balance test to check ties, a p-value of
0.05 and the five-covariate example. The next experiment would change
only how we draw assignments. We could then tell whether compiling
that loop alone saves enough time to compete with coin.

## Package name and review

The package now installs as fastRI. The local directory and GitHub
repository remain fastperm. We kept the five exported function names.
Riposte still uses the old namespace. We need to update that dependency
before switching riposte to fastRI.

The package tests, CMRSS and RIQITE comparisons and temporary installation
succeeded. After the rename devtools::check() reported zero errors,
warnings and notes for fastRI 0.0.0.9001.

The next experiments are in docs/faster-draws.md.

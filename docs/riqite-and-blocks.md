# Batching in RIQITE and drawing assignments within blocks

I recommend proposing batches for RIQITE and testing whether fastperm can
reduce the time spent looking up block sizes and treated counts. The RIQITE maintainers could get
most of the memory savings with their existing generator. Using fastperm
also reduced elapsed time in the largest experiment we timed.

## RIQITE with 1,000 units and 500 treated

For a researcher with a 16 GB laptop, the question is whether the whole
analysis fits in memory. I timed a Stephenson test with parameter 10
and all 1,000 lower confidence limits on Koelsch. We reused the same
null rank sums for the test and the limits. The test concerned whether
the largest individual effect was at most zero.

I compared three ways to generate the sums. RIQITE normally builds
one matrix of assignments. In the second calculation I called RIQITE
repeatedly for 1,000 draws at a time. In the third, fastperm drew
1,000 assignments at a time and RIQITE scored them. In both batch
calculations RIQITE joined the whole-number sums before computing
the p-value and confidence limits.

The entries below are medians over three seeds. Each cell gives
elapsed seconds followed by peak memory for the R process in MiB
(1,048,576 bytes). We ran the three methods concurrently in separate
R processes, each with one OpenBLAS thread.

| Draws | RIQITE | RIQITE in batches | fastperm draws, RIQITE scores |
| ---: | ---: | ---: | ---: |
| 10,000 | 5.21 s / 362 MiB | 5.17 s / 191 MiB | 5.00 s / 177 MiB |
| 100,000 | 11.39 s / 2,154 MiB | 12.37 s / 197 MiB | 10.22 s / 176 MiB |
| 1,000,000 | 82.04 s / 19,609 MiB | 83.70 s / 251 MiB | 63.04 s / 241 MiB |

At a million draws RIQITE used 19,609 / 1,024 = 19.15 GiB.
That exceeds the physical memory of a 16 GB laptop. Batching with
RIQITE's own generator brought the peak down to 251 MiB. At that
same batch size fastperm reduced the median time by 83.70 - 63.04 =
20.66 seconds. Compared with the original RIQITE call, the reduction
was (82.04 - 63.04) / 82.04 = 23 percent.

Within each seed and draw count, the checksums agreed for the ordered
sums, the confidence limits and the final random-number state.
All three calculations gave the same nonzero p-value. For example,
at one million draws and seed 701 the p-value was 469,092 / 1,000,000.
The [individual measurements](../dev/riqite-benchmark/results.csv),
[time ranges](../dev/riqite-benchmark/summary.csv) and
[reproduction instructions](../dev/riqite-benchmark/README.md) cover
one synthetic example with complete randomization. The [laptop comparison](riqite-laptop.md)
covers 1,000 and 10,000 draws. Neither package has changed its dependencies.

## Randomization within blocks

For 10,000 units we timed setup and generation of 200 assignments in
two batches of 100. We ran all four methods again on Koelsch with R
4.6.2. Each entry is the median over three seeds. Each cell shows
elapsed seconds followed by peak resident memory of the R process
in MiB. We kept both matrices and excluded scoring and inference.

| Treated per block | fastperm | CMRSS | riposte | RItools |
| --- | ---: | ---: | ---: | ---: |
| 1 of 2 | 0.155 / 109 | 0.252 / 88 | 5.615 / 112 | 4.699 / 91 |
| 5 of 10 | 0.123 / 105 | 0.204 / 97 | 1.363 / 119 | 1.205 / 91 |
| 25 of 50 | 0.426 / 90 | 0.424 / 85 | 0.419 / 120 | 0.351 / 92 |

With 10,000 / 2 = 5,000 pairs, riposte calls `sample.int()` once per
pair per draw, or 5,000 x 200 = 1,000,000 times. CMRSS makes one call
per pair per batch, or 5,000 x 2 = 10,000 calls. Fastperm makes one
call per batch, or two calls. For five of ten treated, fastperm lists
the 252 possible assignments once and samples from the list in the
same way. In both designs fastperm took less time than CMRSS but used
more memory. CMRSS returns integers and the others return doubles.

For 25 of 50 the list would contain `choose(50, 25) = 126410606437752`
assignments. All four generators draw subsets directly. RItools took
the least time here. We collected its draws in matrices to make the
timings comparable. RItools normally scores each draw immediately.

Every block in every draw had the required number treated. For every
fastperm run we also reproduced the same columns and the same final
random-number state in one batch of 200. The
[benchmark instructions](../dev/block-benchmark/README.md) describe
the [36 runs](../dev/block-benchmark/four-results.csv) and the
[summary with timing ranges](../dev/block-benchmark/four-summary.csv).

### Which assignments should fastperm generate?

Suppose units 1 and 3 form a pair and units 2, 4 and 5 form a triple.
We treat one unit in each block independently and uniformly. The
treated sets are (1,2), (1,4), (1,5), (3,2), (3,4) and (3,5).
Each has probability (1/2) x (1/3) = 1/6. Drawing two of the five
units without regard to their blocks would also allow (1,3).
The design rules out treating both members of the pair. Checking just the overall treated count would
miss that error.

With seed 123, we compared 20 draws in one batch with two batches
of ten for this example. All four generators preserved the treated
counts. Fastperm, riposte and RItools reproduced the same columns in order.
CMRSS did not. Drawing for an entire block at a time changes which
random numbers go to which assignment when the batch size changes.
That difference affects reproducibility even when both approaches
draw from the correct distribution.

## What fastperm now does

The internal function `blocked_randomization_batches()` takes the observed
treatment vector, the stratum labels, the number of new assignments and
an optional batch size. It keeps each stratum's treated count fixed.
A single stratum uses the existing complete randomization generator.

When all blocks with a random choice have the same size and treated
count, the generator can reuse one table of possible assignments.
For example, treating five of ten units gives 252 columns of ten
entries each. Each block gets its own independent choice of column
for each draw. The generator fills one assignment before moving to
the next, so changing batch size preserves the sequence of draws.

I used a provisional rule for making the table. It must fit in one
million entries. The total number of choices across blocks and
draws must be at least the number of columns in the table. Otherwise
the generator samples a subset directly in each block. It also samples
directly when the varying blocks differ in size or treated count.
Changing the total number of draws may therefore change the method
and the seeded sequence. The table uses memory in addition to the
batch. We have timed three designs, but have
not established where to switch methods.

The tests in `tests/testthat/test-blocked-randomization.R` ran without
errors. The seeded examples for matched pairs and for a pair plus
a triple agreed with riposte and RItools. In separate checks, all 252
columns for five of ten were distinct and had five treated units.
For blocks of ten and fifty, splitting 85 draws into batches of 42,
42 and 1 reproduced the assignments and final random-number state.

With the new blocked generator included, `devtools::check()` reported
zero errors, zero warnings and zero notes.

## What fastperm can learn from RItools

In blocks of 50, both packages use `sample.int()` to choose 25 treated
units. Fastperm stores the size and treated count of each block in
vectors whose entries carry block names. But in the loop we already know
the position of each block. RItools uses an unnamed vector of treated
counts and gets each block's size directly from its row indices.

To see whether names or the way we fill the matrix mattered more, we
varied them separately. We timed the same 200 assignments in blocks of
50 on Koelsch. This time we ran one method at a time after a small
preliminary example. The medians over seven seeds belong to this
experiment alone. We used the same random draws within each seed.

| How we stored the draws | With names on sizes and counts | Without names |
| --- | ---: | ---: |
| Write directly into the matrix | 0.319 s | 0.276 s |
| Fill a vector first, then copy it into the matrix | 0.329 s | 0.286 s |

In both rows removing names saved 0.043 seconds. For the matrix
calculation that is (0.319 - 0.276) / 0.319 = 13.5 percent.
Filling a vector first added 0.010 seconds in each column. Getting
block sizes from row indices took 0.279 seconds with unnamed treated
counts and direct matrix writes.

In this second experiment fastperm took 0.321 seconds and RItools
took 0.265 seconds. Removing names in the experimental loop accounted
for much of that gap. For each seed the checksums of the two assignment matrices
and the final random-number state agreed across all seven methods.
The [49 measurements](../dev/block-benchmark/storage.csv) include
the times for each seed.

## What the new tests check

The three tests starting at line 141 of
`tests/testthat/test-blocked-randomization.R` passed with the current
generator. In the first two, we use `sample.int()` to draw treated units
directly from known rows. We compare every assignment with fastperm's
output, first with fixed and varying blocks together and then with
25 of 50 units treated per block at three batch sizes.

In the third test, we rename blocks without changing their order and
split the draws across two batches. We check that fastperm chooses
the same treated pairs from its table. In all three tests we also
check that R ends in the same random-number state.

## Timing fastperm before and after removing names

On Koelsch we timed setup and 200 assignments for 10,000 units in
two batches of 100. We ran each of seven seeds in both orders because
the second run was often faster. Each row below gives the median
elapsed time for each version over 14 runs.

| Treated per block | Before (ms) | After (ms) |
| --- | ---: | ---: |
| 1 of 2 | 47 | 47.5 |
| 5 of 10 | 22.5 | 22.5 |
| 25 of 50 | 323.5 | 278 |

For 25 of 50, fastperm samples directly from each block. Removing
names reduced the median time by (323.5 - 278) / 323.5 = 14.1 percent.
The new version ran faster in all 14 comparisons. For the smaller
blocks, fastperm looks up subsets in a table. Whichever version ran
second was faster in every comparison for those designs.

Across all 3 x 14 = 42 comparisons, both versions returned identical
assignments and left R in the same random-number state. The full test
suite passed. We timed assignment generation alone. The measurements
are in `dev/block-benchmark/names.csv`.

## Does RItools still take less time for 25 treated per block of 50?

Yes. We kept the change to fastperm and timed both generators with
the same assignments. The earlier comparison varied block size at
10,000 units. Here we kept block size fixed and increased the number
of units. For each run we recorded the cumulative time after 1,000
and 10,000 draws. Each entry is the mean in seconds for seeds 901
and 902. For example, fastperm took (54.048 + 54.209) / 2 = 54.1285
seconds on the laptop for the largest case.

| Machine | Units | Assignments | fastperm | RItools |
| --- | ---: | ---: | ---: | ---: |
| Laptop | 10,000 | 1,000 | 0.531 | 0.506 |
| Laptop | 10,000 | 10,000 | 5.452 | 5.102 |
| Laptop | 100,000 | 1,000 | 5.424 | 4.932 |
| Laptop | 100,000 | 10,000 | 54.129 | 50.089 |
| Koelsch | 10,000 | 1,000 | 1.622 | 1.512 |
| Koelsch | 10,000 | 10,000 | 15.886 | 15.072 |
| Koelsch | 100,000 | 1,000 | 15.125 | 14.212 |
| Koelsch | 100,000 | 10,000 | 144.331 | 136.985 |

We timed setup and generation only. We collected RItools draws
into matrices to match fastperm. We retained one batch per generator
and compared every entry and the random-number state after each
batch. They agreed throughout. The two seeds give little information
about how much timing varies. On Koelsch we ran the four jobs
concurrently and on the laptop we ran them in sequence, so we
compare generators within each machine.

For this design I would keep the RItools generator. To decide whether
to switch for a particular analysis, we need to time the calculation
of the test statistic and the tail count as well. We can count draws
at least as extreme as the observed statistic before discarding each
batch. These timings do not establish how many draws suffice for a
decision near a p-value cutoff.

The scripts, measurements and instructions are in
`dev/block-benchmark/`. The files starting with `stream-` cover these
runs. The earlier checks with 20 or 200 draws used seven seeds in
both orders and retained all the draws for comparison.

## Complete tests of covariate balance

I would keep RItools's simulation code for this design. RItools took
less time in all 16 comparisons (two machines, two study sizes, two
draw counts and two seeds). With 100,000 units and 10,000 assignments,
the laptop took 60.10 - 55.11 = 4.99 more seconds with fastperm.

We timed RItools's sigma_x_test from the covariate matrix, block labels
and observed assignment through the returned p-value. We compared
the original calculation with a private copy that used fastperm
to generate batches and scored each batch with a matrix product.
Both versions used RItools for covariance estimation, the observed
statistic and the p-value. We excluded formula parsing and creation
of the input data. We treated 25 units in each block of 50.

Each entry gives elapsed seconds averaged over seeds 901 and 902.
We reversed the order for the second seed. We ran the laptop jobs
in sequence and four jobs concurrently on Koelsch. We can compare
the two methods within a machine. Two runs tell us little about
variation in timing.

| Units | Draws | Laptop RItools | Laptop fastperm | Koelsch RItools | Koelsch fastperm |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1,000 | 0.57 | 0.60 | 1.69 | 1.79 |
| 10,000 | 10,000 | 5.42 | 6.02 | 16.12 | 17.58 |
| 100,000 | 1,000 | 5.57 | 6.01 | 16.59 | 17.67 |
| 100,000 | 10,000 | 55.11 | 60.10 | 160.15 | 171.22 |

### Decisions near 0.05

We selected two synthetic examples with five independent normal
covariates to put the observed imbalance near the 0.05 cutoff.
We chose the data seeds before drawing assignments. These examples
cannot tell us how often researchers would change a decision.

For 100,000 units and 1,000 draws we counted 48 statistics at least
as large as the observed one with seed 901 and 52 with seed 902.
Including the observed assignment once gives 49/1001 = 0.04895
and 53/1001 = 0.05295. At 10,000 draws the corresponding estimates
were 456/10001 = 0.04560 and 498/10001 = 0.04980. The first 1,000
draws recur in the longer run for each seed. Agreement between two
seeds does not establish which side of 0.05 the exact p-value lies on.

Both methods agreed on every tail decision, p-value and final
random-number state within each run. On Koelsch the largest absolute
difference in simulated statistics was about 1.22e-9. On the laptop
the scores agreed exactly. The files full-laptop.csv and
full-koelsch.csv in dev/block-benchmark/ contain the timings, counts
and p-values. The README there gives the commands.

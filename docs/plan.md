# What fastperm could do for CMRSS, RIQITE, riposte and RItools

The [RIQITE and blocked randomization benchmarks](riqite-and-blocks.md)
report the completed RIQITE comparison from Section 3 and timings for
the existing blocked generators in CMRSS, riposte and RItools.

A saddlepoint p-value for each rank sum cannot tell us which sums
occurred together on the same assignment. CMRSS needs that information
to combine tests. I recommend starting with complete randomization
because we can test the same code in two ways. In RIQITE we can measure
how much memory we save by keeping one batch of assignments at a time.
In CMRSS we can check whether we reproduce the combined test when we
compute several rank sums on each assignment.

This month's goal would be a pure R function in fastperm that both
packages can try without changing their dependencies. I would then
extend it to randomization within blocks for riposte. Its optional
saddlepoint calculations already use fastperm for linear and quadratic
statistics. Its default permutation tests still need draws.

## What the four packages could share

I recommend maintaining one assignment generator in fastperm. Each
package would tell fastperm which units can receive treatment together
and how many to treat in each block. The package would then use the
same batch for every statistic it needs. We would start with uniform
randomization at fixed treated counts. If a study randomized clusters,
the caller would supply one row per cluster.

| Package | What the package would continue to compute |
| --- | --- |
| CMRSS | It would combine rank sums from the same assignment and calculate confidence limits. |
| RIQITE | It would handle rank scores, whole-number arithmetic and hypotheses about individual effects. |
| riposte | It would transform outcomes and combine tests. |
| RItools | It would form cluster summaries and measure covariate balance. |

The local RItools already has a use for this. In
`balanceTest(sigma_x_test = TRUE, null = "simulate")`,
`draw_within_stratum_z()` selects treated units in each stratum.
We could replace that step and check every balance statistic against
the current calculation on the same assignments.

The caller must know whether the observed assignment is included.
For random draws, I propose that fastperm return only the draws.
RItools already adds one to the tail count and denominator. riposte
puts the observed assignment first. Doing both would count it twice.

I would keep fastperm independent of all four packages. Once the tests
and timings support adoption, we could export the generator and replace
one local loop at a time. We can keep each package's public functions
and test them against saved examples. We should propose the change
to the RIQITE maintainers separately from the whole-number work.

## Where memory goes

In the local RIQITE fork, `pval_quantile()` defaults to a million draws.
Unless the researcher supplies assignments or null statistics,
`null_dist()` calls `assign_CRE()` to store every assignment. At 1,000
units the matrix alone takes 1,000 x 1,000,000 x 8 bytes = 8 GB.
With 1,000 draws per batch the corresponding matrix takes
1,000 x 1,000 x 8 bytes = 8 MB. These are storage calculations for
doubles. We still need to measure peak memory including copies and results.

CMRSS already draws in batches. In the local draft of `null_stats_cre()`,
the researcher can request several rank sums. For each batch CMRSS keeps
both the indices of treated units and a matrix of zeros and ones.
CMRSS uses the indices to add ordinary scores and passes the matrix to
RIQITE's `whole_sums()` to add large whole numbers without rounding.
We can omit the matrix when all scores are ordinary. For whole numbers,
I would first keep the matrix for one batch and measure how much time
we spend creating it and adding the scores.

## How much time does riposte spend drawing assignments?

In riposte, `riposte_over_draws()` already limits the size of each batch.
But `riposte_draw_generator()` still calls `sample.int()` separately for
each block with treated units on each draw. At a million units in blocks
of 50, 1,000 draws require (1,000,000 / 50) x 1,000 = 20 million calls
if every block has treated units. The timing in riposte's
`FASTPERM_INTEGRATION.md` predates the current code. We need a new timing.
For pairs I would try what CMRSS already does in
`R/CMRSS_SRE.R`. For each pair it draws the treated member for a
whole batch in one call. For larger blocks with few possible assignments
it lists the possibilities once and samples from that list.

## When a tail count suffices

Suppose we treat two of four units with scores 1, 2, 3 and 4. The six
possible pairs give sums 3, 4, 5, 5, 6 and 7. For an observed sum of 5,
we need only count the sums at least 5. Both ties count, so the upper
tail is 4/6. For 7 it is 1/6.

Could we skip the draws by using fastperm's saddlepoint approximation?
I compared fastperm at commit `cd8a2dc` with the exact Wilcoxon test
in `coin` version 1.4.6. I put the treated group first so that
"greater" refers to larger treated ranks.

```r
devtools::load_all()
combn(1:4, 2, sum)
upper <- function(z) {
  fastperm_spa_linear(1:4, z, rep(1, 4), "greater")$p.value
}
upper(c(1, 0, 0, 1))  # 0.5
upper(c(0, 0, 1, 1))  # NaN, with a warning

y <- 1:4
arm <- factor(c("control", "control", "treated", "treated"),
              levels = c("treated", "control"))
coin::pvalue(coin::wilcox_test(y ~ arm, distribution = "exact",
                              alternative = "greater"))  # 1/6
arm <- arm[c(3, 1, 2, 4)]
coin::pvalue(coin::wilcox_test(y ~ arm, distribution = "exact",
                              alternative = "greater"))  # 4/6
```

The saddlepoint approximation misses the ties at the center and fails
at the maximum in this example, as in the README's matched-pair example. I would add these cases to the tests
and keep approximation an explicit choice. The existing linear test
in `tests/testthat/test-saddlepoint-vs-exact.R` checks values outside
the possible range but misses the upper tail at the maximum.

For one fixed threshold, we can discard each statistic after comparing
it. This saves memory. We still evaluate every assignment we draw.
For confidence limits we can sometimes discard most of the sums.
RIQITE's `conf_quant_larger()` sorts the sums from largest to smallest.
At a 5 percent test level with 100,000 draws it uses just the sum in
position 0.05 x 100,000 + 1 = 5,001. We could keep the largest 5,001
sums seen so far after each batch, counting repeated values separately.
A discarded sum can never move up as we add draws. We would check that
the cutoff and every confidence limit agree with the full sort.

RIQITE's `ci_max_effect()` reuses assignments across
candidate effects. In `pval_imp_both()` the ranks can change with the
candidate effect and the assignment. We should reproduce the same
assignments for each candidate and recompute those ranks.

For the combined CMRSS test we need even more information. For each
assignment, CMRSS computes the fraction of assignments at least as
extreme for each score and takes the smallest fraction. If we sort
each score's sums separately and lose the assignment labels, we cannot
tell which fractions to compare. We must keep the sums aligned across
scores. The same requirement applies to riposte's minimum p-value test.

## Proposed order of work

### 1. Reproduce the existing answers

I would start with the six ways to treat two of four units. We would
first record each package's results on the full assignment matrix.
Then we would give each package those same columns in batches from
fastperm. Within each package we would compare every rank sum, the
count of ties, the combined p-value where applicable and the confidence
limits. We would require agreement even with one column per batch or
a final partial batch.

We would include RIQITE's reversal of treatment labels when fewer than
half receive treatment. We would compare large whole numbers without
converting them to ordinary R numbers. The pending whole-number work
in both repositories can proceed independently.

I would pause for review after writing these tests. Later, for riposte,
we would combine a pair and a group of three, treating one in each.
All 2 x 3 = 6 assignments should appear once in complete enumeration.
We would also test reordered units and blocks with everyone or no one
treated.

### 2. Draw and list assignments in pure R

I propose an internal R function that returns the next batch on each
call. Its inputs describe the units in each block, the treated counts,
the method and the batch size. Complete randomization has one block.
A caller could request treated indices or a zero-one matrix.
We would also accept assignments supplied by the caller. Each package
would decide which results to retain and how to handle ties.

- For random draws, choose a uniform subset of the specified size in
  each block independently. Start afresh for each draw. A unit cannot
  appear twice in a subset. A whole assignment may recur. With a fixed
  seed, changing batch size must preserve the sequence of assignments.
  For CMRSS we should also reproduce the current seeded sequence.
  Drawing by block across a batch can change the order in which we
  use random numbers. We would test that optimization separately.
- For enumeration, advance through combinations of treated indices in
  each block, advancing the next block when the previous one wraps
  around. This replaces the full `combn()` matrices both packages
  construct for `nperm = Inf`. Stopping partway through that ordered
  list would not give a random sample. Before a large run, report the
  product of the numbers of combinations and require an explicit choice
  to enumerate. Batching does nothing to reduce that count.

For a comparison with an existing iterator, I would time
[`RcppAlgos::comboIter()`](https://cran.rstudio.org/web/packages/RcppAlgos/vignettes/CombinatoricsIterators.html).
Its `nextNIter()` returns the next batch of combinations. I could
not verify which implementation Mark Fredrickson used.

For a new test of no effect on any unit with a fixed number of independent random
draws, we would count the observed assignment once alongside the draws,
as riposte does. With 999 draws and 4 draws at least as large as the
observed statistic, the p-value is (4 + 1)/(999 + 1) = 0.005.
When listing all assignments we already included the observed one.
For the random-draw argument see
[Hemerik and Goeman on random permutations](https://pmc.ncbi.nlm.nih.gov/articles/PMC6405018/).
For CMRSS and RIQITE, we would change only how we supply assignments
and keep each package's existing calculation of the p-value.

### 3. Measure the benefit before changing a dependency

I would run the repeated benchmarks on koelsch, keeping small
correctness tests local. For each comparison we would record the
revision and local edits, R and package versions, seed, batch size,
thread count, elapsed time and peak memory in a fresh R process.
We would time drawing alone, scoring supplied draws and the entire call.
We would repeat each timing and report the median and range.

| Comparison | What we would measure |
| --- | --- |
| RIQITE `null_dist()` at 1,000 units, half treated | Increase draws from 10,000 to 100,000 to a million. Separate the memory for retained sums from the memory for assignments. |
| CMRSS `null_stats_cre()` on the same design | Compare one score with several shared scores, including whole-number Stephenson scores. Time a full confidence-limit calculation too. |
| riposte with 50 units per block and half treated | Repeat the earlier 1,000 draws at 2,200, 100,000 and a million units. Compare current batches with drawing across many equal-sized blocks at once. |


I would offer RIQITE a separate change if the assignment memory stays
bounded as draws increase and the answers agree on supplied draws.
I would keep the current CMRSS and riposte code unless the full calls
use less memory or run faster without a material loss on the other
measure. For clustered experiments we would first use riposte's existing
checks and summaries, then draw among clusters within blocks.

### 4. Reduce the number of sums we compute

When we need just one upper tail for a sum of fixed scores, we can
sometimes count many assignments at once. For the combined test we
would still compute each score's sum for each assignment. In the four-unit example, to reach 7
we can rule out every pair containing 1 because even 1 + 4 = 5.
More generally, we add the largest remaining eligible scores up to
each block's remaining treated count. If even that sum plus the scores
already selected falls short, we skip all those assignments. If the
smallest completion reaches the threshold, we count every completion
using the number of combinations. I would test this first on whole
numbers against complete enumeration at every attainable threshold.

For large designs I would compare this with the existing linear
saddlepoint calculation and with `coin` for Wilcoxon scores.
Where enumeration is feasible we would compare each answer with the
exact tail, reporting absolute error and error divided by the exact
tail probability when positive. We would also report any changes in
the decision at the researcher's threshold. For a rare event and a statistic without such
bounds, a later experiment could draw extreme assignments more often
and weight each draw by its probability under the design divided by
its probability under the new sampling rule. We would need positive
sampling probability wherever the event can occur and a measure of
uncertainty before reporting estimates. A weighted estimate alone
does not establish that a test controls false rejections.

If drawing still dominates after batching, I would profile a compiled
version of just that loop against the R version. I would consider a GPU
when scoring many assignments dominates, including the time to move
data and results. I would use the timings to decide whether to change languages.
I propose leaving automatic method selection and sensitivity analysis
out of this month's tests. The existing saddlepoint functions would
keep their signatures.

## Replaying supplied assignments

The first tests concern assignments supplied by a caller. They do not
yet test random sampling or enumeration. The internal call
`next_batch <- assignment_batches(assignments, batch_size)` gives the
caller a function. Each call to `next_batch()` returns the next columns
as a matrix, then `NULL` once the caller has received all columns.

From the fastperm root, the two commands are

```sh
Rscript -e 'devtools::test(filter = "assignment-batches")'
Rscript dev/test-complete-randomization.R
```

The second command loads the local RIQITE and CMRSS_jake sources.
The installed versions here predate their whole-number changes.
With the six assignments split by hand, CMRSS reproduced its combined
p-value of 3/6 and RIQITE its Wilcoxon p-value of 4/6. Each reproduced
its own confidence limits. CMRSS has no public argument for supplying
the sums to its interval function, so the test temporarily substitutes
the pooled sums inside CMRSS for the duration of that comparison.

With `assignment_batches()` supplying one, three or five columns at
a time, both packages reproduced the results from the full matrix.
The tests also covered RIQITE's reversal of treatment labels and two
large Stephenson sums that differ by one. All fastperm unit tests ran
without errors.

For supplied assignments the function retains the original matrix.
The new generator below draws one batch at a time.

Before adding the generator, R reported zero errors, warnings or
notes in `devtools::check()`.

## Choosing a batch size

I initially proposed riposte's limit of 10 million entries in the
assignment matrix. At eight bytes per double, 10 million entries take 80 MB.
For a million units, 10 million / 1 million = 10 draws per batch.
For 1,000 units the same budget allows 10 million / 1,000 = 10,000.
We would never request more draws than remain. If even one assignment
exceeds the budget, we would tell the caller how many bytes one column needs.

A larger batch means fewer calls to the scoring function. It also
means more memory for the matrix, copies, treated indices and any
temporary calculations. In CMRSS, for example, a million units with
half treated require another 500,000 integer indices per draw.
At four bytes each, that adds 2 MB per draw before scoring. A limit
on matrix entries alone cannot guarantee a limit on peak memory.

For each comparison in Section 3, I would time one draw per batch,
then powers of two up to the matrix budget, including the largest
batch that fits. We would hold the seed and total draws fixed and
check the results before comparing times. We would exclude runs
that exceed the available memory per worker. If several batch sizes
give similar elapsed times across repeated runs, I would use the
smallest of them. I would only add automatic tuning if the timings
show that a fixed budget consistently slows the full test.

## Tests for drawing assignments on demand

The internal call is
`next_batch <- complete_randomization_batches(n, m, nperm, batch_size)`.
Here `n` is the number of units, `m` is the number treated, `nperm` is
the total number of draws and `batch_size` is the maximum number
returned by one call to `next_batch()`.

With two of four treated, seven draws from six possible assignments
must include a repeat. The tests compare the draws in order with
independent calls to `sample.int()` for the same seed. They also
check how far R has advanced through its random numbers after each
batch. That would catch drawing all the assignments in advance.
Only a separate measurement can tell us how much memory R allocated.

In the local sources, CMRSS and RIQITE returned the same eleven draws
with seed 17 and four treated out of nine. Fastperm reproduced those
assignments for batches of one, five and eleven.

## Batch sizes on Koelsch

I recommend a starting budget of one million assignment entries, with
an option to specify the batch size. We would divide one million by
the number of units, round down and use at least one draw. The budget
would cover 1,000,000 x 8 bytes = 8 MB of doubles. Even one column
would exceed that budget for more than a million units.

After comparing a range of batch sizes, I compared this budget with
riposte's ten million entries using five fresh seeds. I timed generation
and one upper-tailed Wilcoxon test, treating half the units. In the
table I used RIQITE's whole-number functions to add the ranks. Each
pair of values shows the smaller budget first. Times are median elapsed
seconds across the five runs. Memory is the median of the five peak
resident sizes of the R process in MiB (1,048,576 bytes).

| Units | Total draws | Draws per batch | Seconds | Peak MiB |
| ---: | ---: | ---: | ---: | ---: |
| 1,000 | 20,000 | 1,000 / 10,000 | 1.361 / 1.566 | 142 / 331 |
| 10,000 | 2,000 | 100 / 1,000 | 1.245 / 1.450 | 140 / 316 |
| 100,000 | 200 | 10 / 100 | 1.722 / 1.717 | 139 / 323 |
| 1,000,000 | 20 | 1 / 10 | 2.888 / 2.524 | 150 / 342 |

The smaller budget used less peak memory at every sample size. At
a million units it took 2.888 - 2.524 = 0.364 seconds longer. With
ordinary matrix multiplication at that size, the corresponding medians
were 1.795 and 1.813 seconds. I would leave batch size adjustable and
defer automatic timing inside the package.

For each seed and sample size, both calculations gave the same ordered
rank sums and p-value across all batch sizes. In that comparison I did not time full
confidence intervals, multiple scores, blocked designs or a million
draws. The broader comparisons in Section 3 remain open. The
[reproduction instructions](../dev/batch-benchmark/README.md) and
[results with timing ranges](../dev/batch-benchmark/confirmation-summary.csv)
give the details.

With the generator included, `devtools::check()` reported zero errors,
zero warnings and zero notes.

## Full CMRSS analysis on Koelsch

For a synthetic experiment with 500 units, I timed a combined test
using four Stephenson scores and all 500 lower confidence limits.
CMRSS used 20,000 draws for each of four calculations. I ran each
setting with the same three seeds. Times and peak resident memory
below are medians over the three runs for each setting.

| Source of assignments | Draws per batch | Seconds | Peak MiB |
| --- | ---: | ---: | ---: |
| CMRSS | 1,000 | 43.131 | 304 |
| fastperm with 500 x 2,000 = 1 million entries | 2,000 | 41.634 | 306 |
| fastperm with 500 x 20,000 = 10 million entries | 20,000 | 42.058 | 550 |

The smaller fastperm batch saved about 550 - 306 = 244 MiB compared
with the larger one. The two fastperm timing ranges overlapped.
CMRSS already used about the same memory as the smaller fastperm
batch. The benchmark also changed how the scores received the
assignments, so we cannot attribute the time difference from CMRSS
to the generator alone.

For each seed the three calculations agreed on all 500 limits and
the combined p-value. All nine calls returned a p-value of zero.
That result cannot tell us whether the methods would agree on a
nonzero tail count. The earlier six-assignment comparison did cover
a nonzero combined p-value. The [benchmark instructions](../dev/cmrss-benchmark/README.md)
and [nine measurements](../dev/cmrss-benchmark/results.csv) give the details.

## Default batch size

The generator now defaults to one million entries. The four tests in
`tests/testthat/test-default-batch-size.R` cover rounding down to
whole columns, returning at least one column when draws remain,
stopping at the requested count and preserving seeded draws with
an override. All four ran without errors.

With the new default, `devtools::check()` reported zero errors,
zero warnings and zero notes.

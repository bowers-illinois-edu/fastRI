# Drawing the smaller group in large strata

The timings below compare the original sampler at commit `4575757`
with the private prototype. We have since added `sampler = "cpp_smaller"`
as an option. We kept the original defaults so researchers can
reproduce earlier p-values with their saved seeds.

## The study where libcoin was faster

In the [earlier comparison](mixed-strata.md), libcoin took less
time than fastRI on both machines when there were no pairs.
We repeated that study with 100,000 units. In each group of 500,
we treated 1 of 3, 2 of 3, 12 of 56, 19 of 57, 29 of 58, 10 of 100,
90 of 100 and 87 of 123. For the last two strata we now select
10 and 36 controls respectively. We sum the remaining treated
scores directly to [preserve ties](assignment-theory.md).

Here are median seconds across three seeds for the full upper-tail
test of a treated sum. We used integer scores from -2 to 2,
included all ties and added the observation once.

| Machine | Assignments | Current fastRI | Private fastRI | libcoin |
| --- | ---: | ---: | ---: | ---: |
| Laptop | 1,000 | 0.877 | 0.351 | 0.526 |
| Laptop | 10,000 | 8.711 | 3.442 | 5.253 |
| Koelsch | 1,000 | 1.660 | 0.773 | 1.037 |
| Koelsch | 10,000 | 16.630 | 7.653 | 10.124 |

At 10,000 assignments the private build took
$1-3.442/5.253 = 34.5\%$ less time than libcoin on the laptop
and $1-7.653/10.124 = 24.4\%$ less on Koelsch.

## Where the time went

We timed each task separately at 10,000 assignments with seed 901.
The assignment task returns batches of treatment labels. For the
other two tasks we sum scores as we draw. The full test includes
the sums, so the times do not add.

| Task | Laptop current | Laptop private | Koelsch current | Koelsch private |
| --- | ---: | ---: | ---: | ---: |
| Assignments | 8.911 | 3.526 | 19.686 | 9.754 |
| Sums | 8.702 | 3.419 | 16.412 | 7.471 |
| Full test | 8.717 | 3.470 | 16.587 | 7.557 |

On the laptop the prototype used 142 MiB at peak when returning
labels and 89 MiB when returning sums. On Koelsch these peaks
were 130 and 82 MiB. These figures include the entire R process.
For the full test
the median peaks across seeds were 89 MiB for both fastRI builds
and 82 for libcoin on the laptop. On Koelsch they were 82 MiB
for both builds and 76 for libcoin.

## Other designs

Here are median seconds for 10,000 units and 10,000 assignments
across three seeds. In the mixed study we put half the units in
pairs. Under complete randomization we treated 90% of the units.

| Design | Laptop current | Private | libcoin | Koelsch current | Private | libcoin |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Complete | 1.928 | 0.361 | 0.419 | 3.435 | 0.707 | 0.995 |
| Mixed | 0.472 | 0.215 | 0.531 | 0.932 | 0.494 | 1.049 |
| Pairs | 0.083 | 0.113 | 0.503 | 0.212 | 0.212 | 1.101 |

We saw no speed gain for pairs alone. Both builds use the same
pair algorithm. Because the laptop times differed, we repeated
the paired test with 100,000 units and four seeds. The medians
for current and private fastRI were 0.728 and 0.746 seconds on
the laptop and 2.115 and 2.121 on Koelsch.

## Reproducibility

The two machines reproduced the same ordered sums and final
random number states within each method. The two fastRI builds
can produce different Monte Carlo p-values at the same seed.
In the study without pairs at seed 901, current fastRI gave
$5768/10001 = 0.5767$ and the prototype gave
$5837/10001 = 0.5836$. Both include the observed assignment.

We timed one statistic. The libcoin times include its moment
calculations. We did not time libcoin as a generator of assignment
matrices. The [measurements](../dev/smaller-group/timing/summary.csv)
and [reproduction instructions](../dev/smaller-group/timing/README.md)
cover all the designs.

## Package option

We added `sampler = "cpp_smaller"` to `complete_randomization_batches()`,
`blocked_randomization_batches()` and `sample_rank_sums()`.
We use the [pair method](mixed-strata.md) even for one pair.
For strata with more than 56 units and unequal groups we draw
the smaller group. We kept the existing methods for other strata.
We recorded the [sources](credits.md#drawing-controls-when-most-units-receive-treatment)
of the sampling methods.

On the laptop and Koelsch, fastRI met all 715 previous expectations
and all 81 [new expectations](../tests/testthat/test-cpp-smaller.R).
On Koelsch we repeated seven full tests with seed 901 and 10,000
draws each. In [all seven comparisons](../dev/smaller-group/README.md#checking-the-package-option)
we reproduced the prototype's sums in order, ties, p-values and
final random number state.

## Package check and timing the public option

On December 15, 2026 we ran `devtools::check()` on the laptop
with R 4.6.2 and fastRI 0.0.0.9005. R reported no errors, warnings or
notes. All 796 expectations passed. R ran the examples and rebuilt
the vignette.

We then [timed the public option](public-sampler-timing.md) on
both machines.

We then [compared 10%, 50% and 90% treated](complete-fractions.md).
We obtained the shortest median times for fastRI at 50% treated.
We [compared 49%, 50% and 51% treated](near-balance.md) on both machines.
We [timed the private sampler](unequal-sampler.md) with unequal groups.
We [compared six more allocations and tested the public option](auto-sampler.md).

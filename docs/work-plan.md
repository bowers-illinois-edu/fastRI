# Work plan for fastRI

Keep one general sampler for researchers who supply any statistic,
including one that requires refitting a model on every assignment.
Offer [exact counting](assignment-lattice.md) and approximations
when the statistic permits them. Keep the caller's design fixed.

## Which sampler we use and what to test next

We kept R's random number generator. We wrote our own code to
draw a treatment assignment. For example, with `cpp_rule` we can
start by marking units independently and then correct the count
within each stratum. At 40% and 60% treated we [beat libcoin](three-eighths.md)
on both computers with that approach before trying a different
integer conversion.

In the [private prototype](correction-timing.md) we used Daniel
Lemire's conversion when we could reduce rejections during
corrections. We still drew the random bits from R. We kept
[one correction loop](loop-timing.md) for further experiments.
We did not adopt [Rfast2's integer conversion](integer-draws.md).
We have not decided to offer the 15-bit method publicly.

We [timed a difference in variances](variance-timing.md) on
both machines. We measured peak memory and checked each decision
about ties by replaying the assignments.

We [compared three samplers for small treated groups](sparse-timing.md).
Numbering subsets helped most for two treated among 10,000 when
we computed the rank test directly. Grouping choices helped when
we treated 10 of 100.
We then [reused the list of units](reuse-timing.md) in a private
copy of `cpp_smaller`. We preserved seeded assignments. We saved
time with two or ten treated among 10,000 but sometimes took
longer when we selected a larger share.

We [varied the treated count](reuse-switch.md) at five fixed
stratum sizes. Reuse helped the rank test with few treated units.
We [tested the 2% rule](reuse-validation.md) in four new stratum
sizes and five mixed designs. We then [tested reuse between
2% and 4%](reuse-range.md). At 10,000 assignments we met the
5% requirement through 2.5% treated at all four sizes. We still
saved time through 4% but often less than 5%. We now reuse the
list in `sample_rank_sums()` with `"cpp_smaller"` for strata of
at least 2,048 units with at most 2.5% treated. We will study
labels separately.

We [compared two ways of grouping choices](grouped-timing.md)
with the updated sampler. Planning groups saved time for 4 of 820
treated. For 2 of 4,096 we spent time planning only to select the
same units individually. We now offer `cpp_grouped` separately.
We skip planning when even the last two choices cannot fit in
one 30-bit integer. None of the defaults changed.

## 1. Use the same randomization design everywhere

In [the two-pair example](joint-normal.md), R merges the numeric
labels `1e15` and `1e15 + 1` in the former approximation code.
With scores (0, 0) in one pair and (1, 1) in the other, the
samplers always treat one unit per pair. The sum is always 1.
When we merge the pairs, the six treated sums are 0, 1, 1, 1, 1, 2.
Their variance is $(1+1)/6=1/3$ instead of zero.

We tested the groupings, attainable sums and joint moments under
both labelings. We included interleaved pairs, unequal treated fractions,
fixed strata and whole clusters. For a constant statistic both
inclusive one-sided p-values equal one.

## 2. Draw independent assignments faster

We [timed returning labels and computing sums separately](storage-and-draws.md).
We also [timed a complete test with an R callback](variance-timing.md).
The 40% and 60% results below motivated a new starting probability.
In the [full upper-tail test for a single treated sum](auto-sampler.md),
`cpp_auto` beat libcoin at 48%, 50% and 52% treated on both machines.
Libcoin beat `cpp_auto` at 40% and 60% on both. We measured the
whole test, so we cannot attribute the difference to drawing
assignments alone.

1. We [tested subset numbers and grouped choices](sparse-sampling.md)
   in private copies of `cpp_smaller`. We also [tested reuse](reuse-timing.md).
   We [compared group sizes](grouped-timing.md).
   [Two pairs may need fewer calls to R than a triple and a single](../dev/sparse-sampling/README.md#why-grouping-can-require-more-draws).
2. At 40% and 60% treated the [3/8 prototype](three-eighths.md)
   finished before libcoin and the public cpp_auto on both machines.
   We [compared all three methods](sampler-range.md) at smaller
   group sizes from 30% through 45%. We [tested the proposed rule](sampler-strata.md)
   in 119 blocked designs. We added `cpp_rule` as a separate option.
   We kept earlier draws reproducible. We [compared predicted times](sampler-distance.md)
   with measurements on both machines.
3. We [compared whole tests of the difference in sample variances](variance-timing.md)
   with the time to return labels. We saved both sets of measurements
   in dev/variance-benchmark. Other statistics may take different amounts
   of time per assignment.
4. We [timed riposte's six representations](riposte-fixed.md)
   with the same fastRI assignments, checking signed sums, ties,
   quadratic values and p-values on both machines. We also
   [tested a correction](riposte-median.md) for a change in the
   Huber scale under row reordering. Both remain private examples.

Keep earlier samplers available to reproduce published draws.
Require identical draws across batch sizes within each sampler.

Verify small designs by counting the ways to draw each assignment.
Check that all score columns use the same assignments.
Check ties even when the sum over both arms
exceeds the range of exact integers in R.

Then time three tasks separately on the laptop and Koelsch.

- Return the same form of assignment matrix in batches.
- Return one or several treated sums without the matrix.
- Compute the whole test through the inclusive p-value. Include
  a user function that needs labels, such as a difference of
  variances, alongside the rank tests.

Use 1,000 and 10,000 assignments, repeated seeds and single-core
timings. Report peak memory with 16 GB laptops in mind.
Include complete randomization, pairs, mixed strata and the [study where libcoin was faster](mixed-strata.md).
Compare with randomizr for assignments and with coin, libcoin
and RItools for whole tests where their designs and statistics match. Report where each method wins.

## 3. Compute exact tails for fixed scores

After [testing extreme sums](sampler-status.md#tests-for-exact-tails)
we compared [both tails at interior sums](interior-tails.md) with
enumeration for tied and untied whole-number scores. We compared
[time and peak memory with coin](exact-coin.md) on both machines.
We then tried the [array used by the coin authors](codeberg.md)
while keeping our early stopping rules. We [timed the same seven
tests](exact-arrays.md) with the new code on both machines.

For riposte start with a binary outcome, then try tied ranks.
When units share all fixed scores within a block, compare drawing
treated counts for those groups with drawing individual labels.
Keep outcomes at their recorded precision. Include [libcoin with both
indices supplied](codeberg.md) in the comparison of 10,000 draws.

Next try a one-sided maximum of raw and rank sums. Both increase
in the same order within a block. The distance scores in riposte
can go down as an outcome increases. For the default two-sided
minimum-p test, keep all [six sums on each assignment](joint-riposte.md).
A table of joint sums with their multiplicities could replace
enumeration only if riposte reproduces the quadratic statistic,
component mid-p values, ties and final combined p-value. Separate
marginal tails cannot do this. Set a memory limit for exact
counting. Report an unfinished calculation if we reach it.

## 4. Offer two approximations

For [one tail](tail-theory.md), compute the derivatives for the
saddlepoint in the same recursion as the sum of weights. For
[several sums](joint-normal.md), use the exact design covariance.
For the covariance-standardized quadratic, keep as many centered sums
as possible with nonsingular covariance. Under joint normality
the chi-square degrees of freedom equal the number we keep.
For a maximum integrate a rectangle under the joint normal.
For other combinations draw the score vectors jointly.

Compare p-values with exact tails. Report absolute error near 0.05,
relative error in small positive tails and any change in the decision.
Include tied pairs, one dominant stratum and redundant score columns.
Keep the method explicit until we know where each approximation works.

### Vignette on choosing an approximation for permutation inference

- [x] We compared exact, normal and saddlepoint p-values for one
  treated sum in [four examples](../vignettes/choosing-an-approximation.Rmd).
  We changed the observed sum in 120 pairs, counted ties in ten pairs
  and added a block with one of 16 people treated. We also checked
  whether a continuity correction changed the decision at 0.05.
  With fastRI installed, run
  `Rscript --vanilla dev/test-choosing-an-approximation.R`
  from the package root to reproduce the checks.

## 5. Reduce draws and evaluate parallel computation

Compare [conditional Monte Carlo](tail-theory.md) and [control
variates](assignment-lattice.md) for precision per second.
For rare tails evaluate Harrison's corrected importance sampling.
For decisions at a cutoff compare sequential tests with stated
error guarantees. Check Type I error control separately.

For parallel sampling, assign random numbers by draw and stratum.
Require the same results across worker counts. Consider a GPU for
large tables of integer sums only after measuring the work and
memory transfers on a CPU.

## Cluster randomized trials and RItools

We added [complete and blocked cluster draws](../dev/cluster-comparison/README.md)
with `cluster_randomization_batches()`. We hold the observed number
of treated schools fixed within each district. The number of
treated pupils can change. With `sample_rank_sums(clusters = school)`
we can sum pupil scores by school once before drawing assignments.

For RItools, compare the chosen statistic with enumeration on
small designs. Use unequal school sizes so the comparison can
detect a change in weights. Keep the choice of weighting
schools or pupils in RItools.

## Other ideas to retain

- Keep [revdoor](revdoor.md) for visiting every subset once.
  Use independent draws with repeats for ordinary Monte Carlo.
- [Subset sampling](assignment-theory.md) also covers random bit
  reuse, splitting a large stratum and reproducing sums across
  processors.
- Keep [cross-entropy sampling and multilevel splitting](tail-theory.md)
  for further research. Before offering either for tests, establish
  how to preserve validity with adaptive sampling and tied values.
- Keep the [integration proposals](blocked-integration.md) for CMRSS, RIQITE,
  riposte and RItools, plus [ri2](ri2-proposal.md). The calling
  packages retain their hypotheses, statistics and combining rules.
- For hidden bias, investigate both extrema in [Rosenbaum's
  Proposition 19](assignment-lattice.md). Keep arbitrary statistics
  eligible for sampling even when this result does not apply.

## Package check and next tests

For each change, two agents review the statistical expectations before Jake reviews
the tests. Implementation follows his approval. Jake reviews the
implementation before the package check.

On December 17 we ran `devtools::check()` for fastRI 0.0.0.9007
on the laptop. R reported no errors, warnings or notes. All 1,917
expectations passed without skips.

In [the example with a large fixed score](rounded-extremes.md), fastRI
now returns the exact upper-tail p-value of 1/3. All 11 additional
expectations succeeded on the laptop.

On December 16 we ran `devtools::check()` with R 4.6.2 on the
laptop after adding the two arrays. R reported zero errors,
warnings or notes for fastRI 0.0.0.9006. All 1,338 expectations
passed without skips.

With two treated units and scores 1, 2, 3, 4, the six possible
sums are 3, 4, 5, 5, 6, 7. At 5 the exact upper-tail probability
is 4/6. The saddlepoint approximation gives 0.5.

Two agents reviewed the [tests](../tests/testthat/test-exact-linear-tail.R)
for the private C++ function `.exact_linear_tail()`. Using the
built package, we compared both tails
with enumeration for [three layouts of nine units](interior-tails.md).
The private function can return zero when R rounds very small
probabilities. We still need to investigate log probabilities for
interior sums.

Two agents reviewed the [storage tests](../tests/testthat/test-exact-array.R)
and the C++ changes. All 1,338 expectations passed on both
machines. In [the follow-up study](storage-and-draws.md) we compared
budgets up to 64 MiB. We have yet to choose a release default.
We [reduced the common spacing](exact-spacing.md) in a private
comparison and preserved ties. Near 0.05 the arrays saved time.
Very near the maximum the map took less time.

We [tested switching from a map to arrays](../dev/exact-switch/README.md)
and then sized the arrays by how far the observed sum lies below
the maximum. With 64 of 128 treated we saved space near the
maximum. With large gaps between scores the map still saved time
when the arrays were mostly empty.

We [tested occupied fractions](../dev/occupancy/README.md)
on both machines. For smaller arrays the chosen fraction led
us to switch every time the arrays fit. Starting with those
arrays took less time overall.

We [tested the median gap between distinct scores and the required
array size](../dev/gaps/README.md) on both computers. The rules
with and without gaps chose identical storage in the 22 validation
cases. A separate comparison with large gaps showed when a map
could save time despite fitting both arrays in memory. We kept
the package default at 2 MiB.

We [compared rank scores from riposte, CMRSS and RIQITE](../dev/rank-storage/README.md)
twice per computer. The smaller arrays saved time for both
seven-site rank sums. The map saved time for some polynomial
and Stephenson scores at a single site.

We [compared full and smaller arrays](../dev/array-layout/README.md)
for the same 55 cases. At 2 MiB both layouts fit on both machines
in 36 cases. We found a consistent speedup of at least 1.10x for
the smaller arrays in six of those cases and none for the full
arrays. We now use the smaller arrays only where the full arrays
would have fit. We kept all previous map choices. We passed all
2,099 package expectations on each computer.
The [55 checks at each budget](../dev/array-layout/verify-layout.R)
confirmed the original storage choices and the new array sizes.
The laptop devtools::check() reported zero errors, warnings or
notes for fastRI 0.0.0.9007 with the smaller arrays.

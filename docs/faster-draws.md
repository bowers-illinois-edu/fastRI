# How could fastRI beat libcoin?

I would first test a different way to select 25 units from 50.
We can keep the current C++ sampler when we need RItools's seeded
assignments. The new method would draw from the same design but
give different assignments for the same seed.

## What we have to beat

For 100,000 units, five covariates and 10,000 draws, I timed the
following on the laptop. Each entry is the mean for seeds 901 and 902.

| Calculation | Seconds |
| --- | ---: |
| libcoin, from matrices through the p-value | 9.86 |
| coin, including the formula interface | 10.33 |
| fastRI prototype, generating and discarding batches only | 15.97 |
| fastRI prototype, complete test | 23.26 |
| RItools, complete test | 55.86 |

Coin already calls libcoin. I timed libcoin directly in a separate run.
I would use it as the single-core target. I would keep RItools for
checking the assignments, statistics, ties and p-values whenever we
promise to reproduce its draws. The numbers above do not establish
a ranking for other designs or a reliable difference between coin
and libcoin. See dev/block-benchmark/diagnostics/README.md.

## Fewer random draws per block

We currently request 25 random indices in each of 2,000 blocks for
10,000 assignments. That is 500 million calls to R_unif_index().
On 10,000 units, changing only R's index sampler from Rejection to
Rounding reduced assignment generation from 1.56 to 0.82 seconds.
R warns that Rounding is nonuniform. I discarded those draws.

Instead, we can number the choose(50, 25) subsets and draw one uniform
integer per block. We can recover the subset ten rows at a time.
Exactly choose(10, k) times choose(40, 25 - k) subsets treat k of the
first ten units. These counts tell us which values of the random
integer correspond to each k. We can then recover the selected rows
among the first ten and repeat for the remaining rows. This adapts
[RcppAlgos](https://github.com/cran/RcppAlgos/blob/master/src/NthCombination.cpp).
We would need to time the conversion from integer to subset. For this
design every subset number fits exactly in an R double. We cannot
assume that for larger blocks.

I would check every integer against enumeration on small designs.
Then I would compare the samplers with identical scoring. Finally
I would add the five covariate totals while drawing to avoid returning
assignment matrices. We should check near ties against the original
scoring order.

## More precision per independent draw

For the balanced design, we can partition the blocks into four groups
before drawing. Reversing treatment and control throughout one group
negates its five centered totals. Every reversal has the same probability
under independent uniform assignment within blocks. We add the four
signed vectors before computing the quadratic statistic. Reversing
all signs together leaves it unchanged, so we need only 16 / 2 = 8
statistics per draw.

We could average the eight upper-tail indicators. This is the conditional
expectation of one indicator given the assignments up to group reversals.
It has the same expectation and no larger variance. We would estimate
uncertainty across independent draws. We cannot treat the eight scores
as independent or assume the usual Monte Carlo p-value correction
still applies. We should compare variance times elapsed time at a fixed
draw count before considering sequential decisions. This shortcut
requires reversal symmetry. It fails for 20 treated out of 50.

## Outcome tests

The five covariates above belong to the RItools balance benchmark.
For the next experiment we need treatment, block labels and an outcome.
The sampler uses treatment and block labels alone. For an upper-tailed
difference in means with half treated in each block, we can sum the
outcomes among the treated units. The overall outcome sum is fixed,
so the order of the assignments by this sum is the same as their
order by the difference in means. This shortcut does not cover
arbitrary statistics.

I wrote three sets of tests in dev/outcome-tests/. To run the
reference calculations from the repository root:

```sh
for f in dev/outcome-tests/test-*.R; do
  Rscript --vanilla "$f" --reference-only || exit 1
done
```

- test-subsets.R checks subset counts and large integer ranks.
  The prototype must reproduce the full set of assignments on small
  blocks and preserve its seeded sequence across batches.
- test-reversals.R uses four matched pairs. We enumerated all 16
  assignments. The upper-tail p-value for the centered sum is 5/16.
  For its square the p-value is 10/16. Reversing groups preserves
  each tail separately. A one-sided test needs both signs.
- test-stopping.R uses artificial intervals to check which draws
  enter the estimate when we stop within a batch. At the limit we
  would report an unresolved decision if the interval still includes
  the cutoff. We have yet to choose and validate a way to construct
  intervals that remain valid at every look for fractional observations.

## Prototype results for one outcome

I would keep the new sampler in dev/ while we investigate adding
the treated outcomes during sampling. Both versions still write
an assignment matrix for each batch. For 100,000 units and 10,000
draws, the new sampler reduced elapsed time by
(17.364 - 8.3345) / 17.364 = 52 percent.

We timed the one-sided difference in means from input vectors through
the Monte Carlo p-value. Each block had 25 treated out of 50. We
averaged seconds over two seeds on the laptop. We used independent
draws without reversal averaging or sequential stopping.

| Units | Draws | Earlier sampler | New sampler | libcoin |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1,000 | 0.167 | 0.079 | 0.055 |
| 10,000 | 10,000 | 1.677 | 0.812 | 0.548 |
| 100,000 | 1,000 | 1.711 | 0.831 | 0.545 |
| 100,000 | 10,000 | 17.364 | 8.335 | 5.470 |

The methods use different random draws. For 10,000 units and 10,000
draws, seed 901 gave p = 0.05339 with the earlier sampler, 0.04770
with the new sampler and 0.04980 with libcoin. These times do not
establish which method gives the most precise decision near 0.05.

I checked every subset size for blocks of 1 through 14 units.
The decoder returned each legal subset exactly once. The prototype
supports blocks up to 56 units. The reversal and stopping tests also
ran successfully. We still need a way to compute sequential intervals
before we can stop a live permutation test with an error guarantee.

The scripts and timing-laptop.csv are in dev/outcome-tests/.
Run the commands in its README.md to exercise the implementations.

On 2026-12-14 devtools::check() reported zero errors, warnings or notes.
See docs/libcoin-source.md for the next experiment.

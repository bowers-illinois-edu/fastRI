# When should fastRI reuse the list of units?

We first tested the 2% rule in `sample_rank_sums()` with `cpp_smaller`.
We later [raised the cutoff to 2.5%](reuse-range.md).
In this study we restored only the positions we changed when we sampled treated
units in a stratum of at least 2,048 units with at most 2% treated.
For other partial shuffles we rebuilt the list.
I chose 2,048 to define a large stratum for this test.
We have no evidence for an abrupt change in speed at either cutoff.

## How much time did we save?

We timed an upper-tail rank test with scores already computed.
We required at least 5% less median time and a shorter time for
at least three of four paired seeds on each computer. At 10,000
assignments, 11 of the 12 eligible single-stratum designs met
both requirements. At 1,000 assignments, eight did.

Here are median milliseconds for 10,000 assignments. Each entry
gives the time before reuse followed by the time
with the rule.

| Treated / units | Laptop | Koelsch |
|---|---:|---:|
| 62 / 12,500 | 19.60 -> 10.98 | 72.79 -> 50.76 |
| 250 / 12,500 | 49.28 -> 42.66 | 208.40 -> 196.60 |
| 12 / 2,500 plus 20 / 4,096 plus 25 / 5,000 | 16.30 -> 11.95 | 70.07 -> 47.01 |
| 50 / 2,500 plus 81 / 4,096 plus 100 / 5,000 | 50.42 -> 46.89 | 198.46 -> 179.17 |

For the first three-stratum study we saved about
$(16.30-11.95)/16.30 = 27\%$ on the laptop and
$(70.07-47.01)/70.07 = 33\%$ on Koelsch.
In the eight-stratum study we reused the list in three strata.
We still had to draw 1,000 of 2,500 units in another stratum.
We saved less than 3% on either computer.

## Why stop at 2%?

We also tried reusing the list for every partial shuffle.
At one treated unit above the cutoff, this saved at least 5%
against rebuilding on both computers for three of
four stratum sizes at 10,000 draws. For example, at 82 of 4,096
the rule took 8.61 ms on the laptop and 55.10 ms on Koelsch.
With reuse we took 7.38 and 47.66 ms. At about 4% treated,
only one of four sizes met our requirements. That result did
not repeat on the laptop.

We would give up some speed just above 2%. In the [earlier study](reuse-timing.md)
we took longer with reuse in some strata with many treated units.
I would keep 2% as a starting point while we investigate the range
between 2% and 4%.

## What repeated?

We repeated all laptop timings in fresh R sessions with the
same seeds. At 10,000 draws, 49 of 2,500 now met our requirements
but 50 of 2,500 fell short. With two eligible strata out of four,
the laptop saving fell from 6.0% to 3.8%. In a study where no
stratum qualified, the original code took 21.10 ms for 1,000
draws versus 9.55 ms with the rule. On the repeat we measured
9.37 and 9.33 ms. We cannot attribute that difference to reuse.

For each of three builds on each computer we verified
$25(4)(1{,}000+10{,}000)=1{,}100{,}000$ rank sums against
replayed assignments. The ordered assignment checksums, rank sums,
ties, p-values and final R random states agreed. Using two lists
in the four-stratum study with two eligible strata took 2,500
extra integers. We did not measure peak memory.

The [scripts and designs](../dev/reuse-validation/README.md),
[original timings](../dev/reuse-validation/summary.csv) and
[laptop repeat](../dev/reuse-validation/sensitivity.csv) are in
`dev/reuse-validation`. We used private builds for the timings.

## Package implementation

Jake approved the rule for rank sums only. We added it to
`sample_rank_sums()` with `sampler = "cpp_smaller"`. We left
the default sampler and assignment matrices unchanged.

Two reviewers approved the [package tests](../tests/testthat/test-rank-reuse.R).
We verified the choice of method in C++ at both cutoffs.
On the laptop we also [replayed the original runs](../dev/reuse-validation/README.md#checking-the-package-implementation).
We reproduced all 1,100,000 rank sums, the ties, upper-tail counts,
p-values and final R random states.

On December 17, 2026, we ran `devtools::check()` on the laptop
with R 4.6.2. For fastRI 0.0.0.9006 we found no errors, warnings
or notes. All 1,652 test expectations passed with none skipped.

We then [tested fractions between 2% and 4%](reuse-range.md)
on both computers.

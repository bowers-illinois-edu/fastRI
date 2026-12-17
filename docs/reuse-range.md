# How far should fastRI reuse the unit list?

We raised the cutoff from 2% to 2.5% treated for
`sample_rank_sums()` with `cpp_smaller`. We kept the minimum
stratum size at 2,048. We left the default sampler and the
functions that return assignments unchanged.

For 10,000 assignments we saved at least 5% in every comparison
from just above 2% through 2.5% treated. We tested three treated
counts at each of four stratum sizes in this range. With two
machines, two rounds and four seeds we had
$3(4)(2)(2)(4)=192$ paired timings. We took less time with reuse
in all 192.

## How much time would we save?

We timed the upper-tail rank test after computing the ranks.
We compared the original 2% cutoff with a temporary 4% cutoff.
Above 2% through 4% the original version rebuilt the list of unit
numbers for every assignment. The temporary version restored
only the positions we changed.

Here we treated the largest whole number of units allowed by
2.5%. The entries are median milliseconds for 10,000 assignments
in the second round. In each cell we give the 2% time first.

| Treated / units | Laptop | Koelsch |
|---|---:|---:|
| 62 / 2,500 | 17.98 -> 16.82 | 30.01 -> 28.08 |
| 102 / 4,096 | 10.27 -> 9.07 | 31.10 -> 28.00 |
| 125 / 5,000 | 35.87 -> 33.83 | 60.99 -> 56.27 |
| 312 / 12,500 | 60.13 -> 53.54 | 128.24 -> 116.01 |

For example, at 312 of 12,500 on Koelsch we saved
$128.24-116.01=12.23$ milliseconds per test.
With 1,000 assignments only eight of the twelve designs met
our speed requirement on both computers.

## Why stop at 2.5%?

Before timing we required at least 5% lower median time and a
shorter time for at least three of four paired seeds on each
computer in both rounds of 10,000 assignments. We stopped
extending the range for each size at the first tested count
where we missed either requirement.

| Units | Last treated count meeting both requirements | First miss |
|---:|---:|---:|
| 2,500 | 62 (2.48%) | 68 |
| 4,096 | 163 (3.98%) | None through 163 |
| 5,000 | 137 (2.74%) | 150 |
| 12,500 | 437 (3.50%) | 468 |

At 68 of 2,500 the laptop saving fell from 5.19% in the first
round to 3.98% in the second. We still saved time. In fact,
the median was lower with reuse at every tested count where
the methods differed. We did not find where reuse becomes
slower. We tested only four sizes, each as a single stratum.

## What stayed the same?

At each size we timed two more counts where both versions used
the same method. In both long rounds the median times differed
by at most 1.54% at those counts.

For each build on each computer we checked
$44(4)(1{,}000+10{,}000+10{,}000)=3{,}696{,}000$ rank sums
against draws from R's `sample.int()`. Every sum agreed.
We also reproduced the ties, p-values and final R random states.

The [scripts](../dev/reuse-range/README.md),
[timings](../dev/reuse-range/comparisons.csv) and
[results by count](../dev/reuse-range/counts.csv) are in
`dev/reuse-range`.

## Checking the 2.5% implementation

Two agents approved the [package tests](../tests/testthat/test-rank-reuse.R).
We verified in C++ that fastRI restored the list at 125 of
5,000 treated and rebuilt it at 126. For 2,500 units we restored
at 62 and rebuilt at 63 because 2.5% of 2,500 is 62.5.

All 1,722 package test expectations passed. On the laptop we
[replayed both studies](../dev/reuse-range/README.md#checking-the-25-package-cutoff)
with the new cutoff. We reproduced all
$3{,}696{,}000+1{,}100{,}000=4{,}796{,}000$ rank sums, including
those from mixed strata. The ties, upper-tail counts, p-values
and final R random states also agreed.

On December 17, 2026, we ran `devtools::check()` on the laptop
using R 4.6.2. For fastRI 0.0.0.9006, R reported no errors,
warnings or notes. All 1,722 test expectations passed without skips.

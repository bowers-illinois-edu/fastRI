# When two treated sums should tie

For outcomes recorded to one decimal place, I now use
`whole_units(y, digits = 1)` before computing either the observed or
the simulated sums. The helper is optional. It is in
`dev/outcome-tests/whole-units.R`. The README.md in that directory
shows how to use it with both prototypes.

## A decision at 0.05

We treat four of eight units. The outcomes are 0.1, 0.2, ..., 0.8.
We observed treatment on units 4, 5, 7 and 8. Of the 70 possible
assignments, these four belong in the upper tail.

| Treated units | Sum in tenths | Sum from the C++ prototype |
| --- | ---: | ---: |
| 3, 6, 7, 8 | 3 + 6 + 7 + 8 = 24 | 2.3999999999999999 |
| 4, 5, 7, 8 | 4 + 5 + 7 + 8 = 24 | 2.4000000000000004 |
| 4, 6, 7, 8 | 4 + 6 + 7 + 8 = 25 | 2.5 |
| 5, 6, 7, 8 | 5 + 6 + 7 + 8 = 26 | 2.6000000000000001 |

The exact p-value is 4/70 = 0.0571. With decimals we miss the first
tie and get 3/70 = 0.0429. Reversing the rows restores the tie for
this assignment. We have the same data in either order.

I also drew 10,000 assignments with seed 901. On those same draws
both the matrix and direct methods gave p = 0.0423 with decimals
and p = 0.0570 with whole tenths.

## Three pairs

We treat one member of each pair. The outcomes are (0.1, 0.3),
(0.2, 0.2) and (0.3, 0.1). We treated the first member in each pair.
Two assignments give 0.8. Four give 0.6. The upper-tail p-value is
6/8 = 0.75. We get 4/8 = 0.50 in the prototype because adding 0.3,
0.2 and 0.1 gives a slightly smaller sum than adding them in reverse.
Even with the same code for observed and simulated assignments, we
can encounter the same values in different orders.

## Why ask the caller

In the eight-unit example I lowered outcome 3 by 2^-40. Now the
first sum really is smaller. Rounding to tenths or treating differences
below sqrt(.Machine$double.eps) as ties gives 4/70 instead of 3/70.
We cannot tell from the small difference alone whether to keep it.

I ran the comparisons with
`Rscript --vanilla dev/outcome-tests/investigate-decimals.R`.

## How this relates to CMRSS and RIQITE

In this example the outcomes in tenths equal their ranks. I checked
all 70 comparisons against the Wilcoxon scores from the local RIQITE
checkout. Both methods identified the same two ties and gave 4/70.

In RIQITE, whole_scores() builds Wilcoxon and Stephenson scores from
the ranks. RIQITE keeps large whole numbers in several pieces so that
whole_sums() can add them exactly. In CMRSS_jake/R/whole_sums.R,
whole_rank_score() uses this arithmetic for supported rank scores in
completely randomized experiments. For example, CMRSS uses
RIQITE::whole_power() for polynomial scores of whole-number degree.

A researcher running these rank tests need not tell us how many
decimal places were recorded. For polynomial scores of noninteger
degree, knowing the precision of the raw outcomes does not tell us
how to sum the scores exactly.

On 2026-12-14 devtools::check() reported zero errors, warnings or notes.
I ran the helper tests and decimal examples separately because the
package check excludes dev/.

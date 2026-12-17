# When fastRI draws treatment labels in groups of 30

In fastRI 0.0.0.9006 we added `sampler = "cpp_auto"` to both assignment generators
and to `sample_rank_sums()`. We kept the defaults and the seeded
draws for the existing methods.

## Why 45% through 55% treated?

In [the first comparison](../dev/smaller-group/range/summary.csv)
we timed two ways to draw an assignment. With `cpp_smaller` we
selected the members of the smaller arm one at a time. In the prototype
we drew up to 30 fair labels at once. We then switched randomly
chosen units from the group with too many members until we reached
the required counts.

At 45%, 48%, 52% and 55% treated, the prototype took less time
than `cpp_smaller` for every seed on both machines. At 40% and 60%
it took less time on Koelsch but more time on the laptop.
We chose 45% and 55% as inclusive cutoffs. We did not test every
fraction between 40% and 45% or between 55% and 60%.

With `cpp_auto`, fastRI makes this choice separately for each
stratum larger than 56 units. For example, in a stratum of 57,
26 treated is inside the interval because $26/57 = 45.6\%$
after rounding. With 25 treated we have $25/57 = 43.9\%$.
There we select the 25 treated units directly. We kept the
[methods for pairs and small strata](credits.md#drawing-a-random-sample-of-assignments).

## Full upper-tail tests with the new package option

We used 10,000 units, supplied integer scores from -2 to 2 and
drew 10,000 assignments. We included ties and added the observed
assignment once. The entries give median seconds over seeds 901
through 906. We abbreviate `cpp_smaller` and `cpp_auto` in the table.

| Treated | Laptop smaller | Laptop auto | Laptop libcoin | Koelsch smaller | Koelsch auto | Koelsch libcoin |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 40% | 0.8255 | 0.8265 | 0.4090 | 1.5145 | 1.5205 | 0.9795 |
| 45% | 0.9240 | 0.5090 | 0.4095 | 1.7095 | 0.7925 | 0.9730 |
| 48% | 0.9910 | 0.2530 | 0.4090 | 1.8215 | 0.4695 | 0.9870 |
| 50% | 0.1220 | 0.1190 | 0.4100 | 0.3065 | 0.3050 | 0.9835 |
| 52% | 1.0050 | 0.2765 | 0.4095 | 1.8315 | 0.4840 | 0.9785 |
| 55% | 0.9515 | 0.4895 | 0.4085 | 1.7270 | 0.8230 | 0.9780 |
| 60% | 0.8480 | 0.9000 | 0.4095 | 1.5835 | 1.5790 | 0.9970 |
| Mixed strata | 0.8955 | 0.5690 | 0.5150 | 1.6000 | 1.0070 | 1.0245 |

At 48%, 50% and 52%, `cpp_auto` finished before libcoin for
every seed on both machines. At 45% and 55% libcoin was faster
on the laptop. At 40% and 60% libcoin was faster on both machines.
We saw the same ordering with [1,000 assignments](../dev/smaller-group/range/public/summary.csv).

In the mixed design we repeated a pair and six larger strata
twenty times. At 10,000 assignments we saved
$1 - 0.569/0.8955 = 36.5\%$ on the laptop and
$1 - 1.007/1.600 = 37.1\%$ on Koelsch relative to `cpp_smaller`.
On Koelsch `cpp_auto` finished before libcoin for five of the
six seeds at 10,000 assignments but only one at 1,000.

## Verification

Both machines reproduced the ordered sums and final random state
for each method and seed. For `cpp_auto` we also drew the mixed
assignments again and checked every treated count and sum.
All $6 \times (1000 + 10000) = 66000$ matched on each machine.
We recorded [the commands and individual measurements](../dev/smaller-group/range/README.md).

Two reviewers approved the [new tests](../tests/testthat/test-cpp-auto.R)
and the implementation. On each machine fastRI met the 796 existing
expectations and 160 new ones, or 956 in all.

On December 16, 2026, we ran `devtools::check()` on the laptop
with R 4.6.2. R reported zero errors, warnings or notes. All 956
expectations succeeded without skips. R ran the examples and
rebuilt the vignette.

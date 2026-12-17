# Exact one-sided tests in fastRI and coin, December 16, 2026

We ran this comparison before [trying two arrays](exact-arrays.md).
With ranks 1 through 64 and 32 treated, coin was faster near $p=0.05$
on both machines. When the rank sum was at least as large as the
observed one under only two assignments, fastRI was faster on both.

## What we measured

Starting with scores and treatment labels, we timed one inclusive
upper-tail p-value. We called fastRI's unexported `.exact_linear_tail()`
or fitted a new test with coin's shift algorithm. In coin we obtained
a reusable distribution. In fastRI we obtained just the requested tail.

We report median elapsed milliseconds per call over six batches.
For pairs we used the faster of coin's `independence_test()` and
`symmetry_test()` on each machine. We saved [both results](../dev/exact-coin/summary.csv).

| Design | Upper p | Laptop fastRI | Laptop coin | Koelsch fastRI | Koelsch coin |
|---|---:|---:|---:|---:|---:|
| Treat ranks 17 through 48 | 0.50266 | 5.125 | 1.606 | 23.000 | 11.929 |
| Treat ranks 21 through 52 | 0.04348 | 4.571 | 1.625 | 21.000 | 11.857 |
| Treat 32 plus 34 through 64 | 1.091e-18 | 0.0165 | 1.600 | 0.145 | 12.071 |
| Two scores, 80 of 160 treated | 0.04084 | 0.025 | 1.560 | 0.209 | 12.500 |
| 80 pairs, equal gaps | 0.04646 | 0.227 | 6.458 | 1.238 | 48.250 |
| 80 pairs, gaps 1 through 4 | 0.05576 | 0.506 | 7.458 | 2.964 | 48.250 |
| 36 strata, treat 1/2, 1/4 or 2/3 | 0.04229 | 0.1815 | 3.609 | 1.262 | 28.000 |

On Koelsch we saw the same pattern in CPU time even under
[heavy load](../dev/exact-coin/README.md).

We measured peak memory of the entire R process twice per case.
The ranges below include both runs across all seven cases.
We loaded both packages even when we ran no test.

| Machine | No test (MiB) | fastRI (MiB) | coin, either method (MiB) |
|---|---:|---:|---:|
| Laptop | 231.4 to 240.4 | 231.7 to 239.1 | 238.0 to 256.5 |
| Koelsch | 221.5 to 222.1 | 221.7 to 222.7 | 228.1 to 240.6 |

On the laptop the highest peak without a test exceeded every fastRI
peak. We cannot infer how much memory fastRI alone used from these runs.

Before timing, we checked both inclusive tails against independent
[calculations](../dev/exact-coin/test-agreement.R). In all 54 comparisons
on each machine we would make the same decision at 0.05. The packages
differed by less than $1.1 \times 10^{-15}$ in absolute probability.

## Original proposal for the array comparison

I recommend trying the [storage used in coin](codeberg.md) for the
two rank tests where coin was faster. For each treated count we
would store probabilities for consecutive sums in adjacent cells.
We would still stop early if all remaining choices qualify or none do.

We need two arrays because we read probabilities from one while
writing the next set to the other. For 32 treated out of 64, we
need 33 rows for counts 0 through 32. The highest possible sum
is $33 + 34 + \cdots + 64 = 1552$. Including zero gives 1553 columns.
At 16 bytes per probability we need $2(33)(1553)(16) = 1{,}639{,}968$
bytes. I propose a 2 MiB limit for these two arrays together.
That leaves room for both even on machines where the compiler uses 16 bytes
for a C++ `long double`. We would check the required space before
allocating either array. For a larger table we would keep the current
method of storing only the sums we still need.

The [statistical tests](../tests/testthat/test-exact-storage.R)
cover the three rank cases above. We also checked both tails for
every assignment in two small designs. All 16 new expectations
and the 229 existing ones for exact tails passed on the laptop
with the current code.

Two agents approved the [proposed storage tests](../tests/testthat/test-exact-array.R).
We would add two arguments to the unexported function. With
`diagnostics = TRUE` we could verify which method we actually used
and how many bytes we reserved for the arrays. With
`max_array_bytes = 0` we could repeat the same test with the current
method. The existing `max_states` limit would still apply to the
number of unresolved combinations of treated count and sum.

Jake approved this proposal. We [repeated the seven comparisons](exact-arrays.md)
on the laptop and Koelsch.

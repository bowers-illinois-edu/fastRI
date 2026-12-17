# Does faster sampling speed up a test of the difference in variances?

I recommend using the public C++ samplers for this test. I would
keep the 15-bit method private. We saved seconds by moving from
the R sampler to C++ in mixed strata. We saved at most 44 milliseconds
by changing how cpp_rule chooses a row.

## Whole upper-tail tests

For each assignment we called the same R function.

```r
difference <- function(y, z) {
  var(y[z == 1L]) - var(y[z == 0L])
}
```

We computed the statistic across all units. We held the number
treated fixed in each block. We drew 10,000 assignments in batches
of 100. We counted ties in the upper tail and added the observed
assignment once. The [earlier private sampler](correction-timing.md)
uses cpp_rule with the single correction loop.

Here are median elapsed milliseconds over three seeds. For each
design the first time is for the R sampler. The next two are for
the public and private versions of cpp_rule.

| Computer | Design | R | Public | Private |
|---|---|---:|---:|---:|
| Laptop | 820 treated of 2,049 | 481 | 366 | 359 |
| Laptop | 1,000 pairs | 408 | 280 | 272 |
| Laptop | 1,000 units in mixed strata | 5,022 | 204 | 179 |
| Laptop | 10,000 units without pairs | 5,499 | 1,379 | 1,358 |
| Koelsch | 820 treated of 2,049 | 1,966 | 1,565 | 1,559 |
| Koelsch | 1,000 pairs | 1,871 | 1,277 | 1,301 |
| Koelsch | 1,000 units in mixed strata | 34,462 | 963 | 919 |
| Koelsch | 10,000 units without pairs | 32,804 | 5,699 | 5,672 |

In mixed strata we had 250 pairs and eight other blocks.
In the [R sampler](../R/blocked-randomization.R) we called
sample.int separately in every varying block of every assignment.
With 1,000 pairs alone we could use the same two patterns for
every block. In cpp_rule we drew up to 30 pair labels at once
even in the mixed design.

The [other public samplers](../dev/variance-benchmark/summary.csv)
sometimes finished sooner. For example, in the mixed study on
the laptop cpp_smaller took 184 milliseconds. The private sampler
took 179. We would need more repetitions with different timing
orders to distinguish small differences.

## How much time did drawing labels take?

At 820 treated of 2,049 on the laptop, we took 63 milliseconds to
return and discard the labels with public cpp_rule. We took 45
with the private sampler. That saved $63-45=18$ milliseconds.
Timing the entire test separately we saved $366-359=7$.
On Koelsch we saved $331-310=21$ milliseconds on labels and
$1565-1559=6$ on the test. The whole-test times overlapped across
seeds on Koelsch. We cannot infer a general speedup for other
statistics from one R function.

## Memory and verification

For the mixed design on the laptop the R process peaked at 94 MiB
with the R sampler and 145 MiB with public cpp_rule. Across all
whole tests the largest process peaks were 252 MiB on the laptop
and 141 MiB on Koelsch. Each peak includes startup and three seeds.

We [replayed the draws](../dev/variance-benchmark/README.md) and
checked the direction of every comparison using integer arithmetic.
We checked $27(1000+10000)3=891,000$ comparisons per computer.
Both machines agreed on their order, including all ties.

With 1,000 pairs on the laptop, plain `>=` missed
[an exact tie at draw 4,142](../dev/variance-benchmark/README.md#a-tie-in-the-paired-study).
We got $8113/10001=0.8112$ instead of $8114/10001=0.8113$.
We verified the tolerance for these designs and integer outcomes
only.

Should we next compare ways to select a small treated group
in large strata?


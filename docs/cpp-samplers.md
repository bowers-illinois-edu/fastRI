# C++ sampling for complete and blocked randomization

In fastRI 0.0.0.9004, researchers can use `sampler = "cpp"` to draw
assignments in C++ and compute their own statistics in R. I kept
`sampler = "R"` as the default so existing scripts reproduce their
assignments with the same seed.

## Time to compute an upper-tail p-value

I timed a test of the sum of treated outcomes for 100,000 units.
Under complete randomization I drew 50,000 treated units. Under
blocked randomization I drew 25 treated units independently in each
of 2,000 blocks of 50. I timed setup, sampling, computing sums with
`crossprod()` in R and calculating the p-value. Times are in seconds
for one run per setting.

| Design | Draws | Laptop R | Laptop C++ | Koelsch R | Koelsch C++ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Complete | 1,000 | 2.47 | 0.31 | 3.39 | 0.52 |
| Complete | 10,000 | 28.30 | 2.59 | 33.41 | 5.25 |
| Blocked | 1,000 | 11.76 | 0.64 | 14.44 | 0.78 |
| Blocked | 10,000 | 97.16 | 7.55 | 144.39 | 7.68 |

With 10,000 draws under complete randomization, I got p = 0.8273
using R and p = 0.8351 using C++ on both machines. The samplers use
random numbers differently, so the same seed can give different draws.
I used ten assignments per batch throughout. In separate package tests
I changed the batch size and reproduced the same sequence of assignments
within each sampler without making other random draws.

I saved the [script](../dev/batch-benchmark/compiled.R),
[replication instructions](../dev/batch-benchmark/README.md)
and results for the [laptop](../dev/batch-benchmark/compiled-laptop.csv)
and [Koelsch](../dev/batch-benchmark/compiled-koelsch.csv).
These timings cover one statistic per assignment. I also timed
[several rank sums per assignment](combined-sums.md) in CMRSS and riposte.

## Drawing assignments

```r
library(fastRI)
set.seed(901)
draw <- complete_randomization_batches(100000, 50000, nperm = 10000,
                                       sampler = "cpp")
first <- draw()
dim(first)  # 100000 rows, 10 assignments

z <- c(1, 1, 0, 0, 0)
block <- c(1, 2, 1, 2, 2)
draw <- blocked_randomization_batches(z, block, nperm = 10000,
                                      sampler = "cpp")
rowsum(draw(3), block)  # one treated unit in each block in each draw
```

By default fastRI returns up to a million entries per batch, with at
least one column while draws remain. At 100,000 units, ten columns
of doubles take 8 MB for the entries alone. I did not measure peak
memory in these runs.

## How fastRI samples within each block

For complete randomization fastRI treats the whole study as one block.
The C++ sampler uses R's default `sample.kind = "Rejection"` when
drawing uniform integers.

| Block | How fastRI draws the treated subset |
| --- | --- |
| All treated or all controls | Keep the labels without using random numbers. |
| Up to 56 units with both groups present | Draw a uniform integer that identifies one subset of the required size. |
| More than 56 units with half treated | Start with independent fair labels. Switch uniformly chosen members of the larger group until the groups are equal. |
| Other blocks above 56 units | Select the required number of treated units uniformly without replacement. |

For up to 56 units R can represent every possible subset number
exactly. We have not measured which method is fastest at every block
size.

Why is every balanced assignment equally likely after the switches?
Relabeling units changes neither the probability of the initial labels
nor the rule for switching. We can turn any balanced assignment into
any other by relabeling units. So all have the same probability.

The [tests](../tests/testthat/test-compiled-batches.R) compare draws
with independent calculations in R. For example, with two matched
pairs, reusing one random choice in both pairs would give only two
of the four possible assignments. We check all four outcomes and
the order in which we drew them. The [credits](credits.md) describe
where the sampling methods came from.

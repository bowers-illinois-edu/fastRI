# fastRI

We renamed the R package from `fastperm` to `fastRI` (fast randomization
inference). Existing functions keep their original names. For example,
use
[`fastRI::fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md).

Fast, general-purpose permutation tests for arbitrary test statistics
and as-if-randomized designs. The long-term aim includes Rosenbaum-style
sensitivity analysis over the Gamma bias parameter; see Status for what
is built today.

## Status

Version 0.0.0.9007. Researchers can sample treated rank sums under
complete or blocked randomization and enumerate them under complete
randomization. They can draw and replay assignments in batches for other
test statistics. They can also obtain saddlepoint p-values for linear
and quadratic statistics under within-stratum permutation. All three
assignment generators default to `sampler = "R"`. For C++ draws, all
three accept `sampler = "cpp"`, the default for
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md).
For studies with matched pairs, use `sampler = "cpp_pairs"` in
[`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md)
or
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md).
All four functions accept `sampler = "cpp_smaller"` to combine the pair
method with faster draws in large strata where most units receive
treatment. Use `sampler = "cpp_auto"` to choose the method separately
for each stratum according to its size and the fraction treated. With
`sampler = "cpp_rule"` we also use a [third
method](https://bowers-illinois-edu.github.io/fastRI/docs/sampler-switching.md)
for allocations such as 40% or 60% treated. With
`sampler = "cpp_grouped"` we can draw several positions from one random
integer.

In [Choosing an approximation for a permutation
p-value](https://bowers-illinois-edu.github.io/fastRI/vignettes/choosing-an-approximation.Rmd)
we compare exact, normal and saddlepoint p-values for the same treated
sum. Two examples show how both approximations can lead us to reject at
0.05 when the exact test would not. With the vignettes installed, run
[`vignette("choosing-an-approximation", package = "fastRI")`](https://bowers-illinois-edu.github.io/fastRI/articles/choosing-an-approximation.md).

See [the permutation
memo](https://bowers-illinois-edu.github.io/fastRI/docs/permutations.md)
for examples of enumeration, sampling, memory use and ties in the upper
tail. We credit the people behind the algorithms, code and comparisons
in [Whose work are we building
on?](https://bowers-illinois-edu.github.io/fastRI/docs/credits.md).

| Function | What it does |
|----|----|
| [`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md) | Return treated sums for every assignment under complete randomization |
| [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md) | Compute several treated sums on the same random draws in C++ |
| [`complete_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md) | Draw a uniform subset of a fixed size for each assignment |
| [`blocked_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md) | Draw independently within blocks at the observed treated counts |
| [`cluster_randomization_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/cluster_randomization_batches.md) | Randomize whole clusters with or without blocks and return one row per person |
| [`assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/assignment_batches.md) | Replay columns of a supplied matrix in order, including repeats |
| [`fastperm_linear_cgf()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_linear_cgf.md) | Exact CGF of a linear statistic under the within-stratum permutation null |
| [`fastperm_linear_cgf_mv()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_linear_cgf_mv.md) | Joint CGF of a vector of linear statistics under the same null |
| [`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md) | Compute a one-sided probability at a supplied threshold for a linear statistic |
| [`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md) | Compute a permutation p-value for the observed treated sum |
| [`fastperm_spa_quadratic()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_quadratic.md) | Saddlepoint tail probability of a quadratic form |

Not implemented: Tier 0 (deferral to Rosenbaum’s packages), Tier 2
(cross-entropy importance sampling), Tier 3 (Monte Carlo with
Besag-Clifford stopping), the Gamma tilt, and the warm-started
sensitivity curve. The exponential tilting that does appear in `R/` is
the saddlepoint’s own mechanism, not Rosenbaum’s Gamma tilt.

The methodology and remaining API live in `docs/memo.md`; the companion
paper repository is `~/repos/fastperm-paper/`.

## Motivation

Rosenbaum’s sensitivity-analysis software (`sensitivitymv`,
`sensitivitymw`, `sensitivityfull`) is powerful but locked into specific
designs and test statistics. This package generalizes that machinery: a
user supplies a test statistic T, a design (permutation null), and
optionally a Gamma, and gets a p-value without being restricted to
Rosenbaum’s templates.

## Cluster randomized trials

Suppose we randomized schools and recorded outcomes for pupils. School A
has two pupils, B has one, C has three and D has one. We treated A and
D. We can draw two of the four schools under complete randomization. If
we randomized one school in each district, we must keep that
restriction.

``` r

library(fastRI)
school <- c("A", "B", "A", "C", "D", "C", "C")
district <- c(1, 1, 1, 2, 2, 2, 2)
z <- c(1, 0, 1, 0, 1, 0, 0)
y <- c(3, 4, 4, 5, 6, 6, 8)

# Complete randomization of schools
draw <- cluster_randomization_batches(z, school, 10, sampler = "cpp_grouped")
colSums(draw())

# Randomization within districts
set.seed(781)
draw <- cluster_randomization_batches(z, school, 10000, strata = district,
                                       sampler = "cpp_grouped")
Z <- draw()
stopifnot(all(Z[1, ] == Z[3, ]), all(Z[1, ] + Z[2, ] == 1),
          all(Z[4, ] + Z[5, ] == 1))

# Inclusive upper tail for the sum of treated pupils' scores
set.seed(781)
sums <- sample_rank_sums(y, z, 10000, clusters = school, strata = district,
                         sampler = "cpp_grouped")
stopifnot(identical(sums, crossprod(Z, y)))
(1 + sum(sums >= sum(y[z == 1]))) / 10001
```

The number of treated pupils can vary. For a difference of means we can
use the columns of `Z` to recompute both denominators. For a statistic
that weights schools equally we can supply one row per school to the
ordinary generators. Each cluster ID must identify one school across the
study.

## Grouping random choices

For 4 of 820 treated, `"cpp_grouped"` selects two pairs of positions in
the shuffle. These are four choices without replacement in a single
stratum. We do not need a matched-pair design. We choose the groups to
minimize expected calls to R’s generator. See the [comparison on two
computers](https://bowers-illinois-edu.github.io/fastRI/docs/grouped-timing.md)
for cases where this saved time and where it took longer.

``` r

set.seed(782)
draw <- complete_randomization_batches(820, 4, 1000, sampler = "cpp_grouped")
Z <- draw()
set.seed(782)
sums <- sample_rank_sums(1:820, 1:820 <= 4, 1000, sampler = "cpp_grouped")
stopifnot(identical(sums, crossprod(Z, 1:820)))
```

## Usage

For a blocked experiment we can draw 10,000 assignments in batches. Here
we treat one unit in a pair and two in a triple. We keep these counts
fixed and include ties in the upper tail.

``` r

library(fastRI)
set.seed(701)
z <- c(1, 0, 1, 0, 1)
block <- c(1, 1, 2, 2, 2)
y <- c(2, 1, 1, 2, 3)
draw <- blocked_randomization_batches(
  z, strata = block, nperm = 10000, batch_size = 1000,
  sampler = "cpp_pairs"
)
observed <- drop(crossprod(y, z))
hits <- 0
repeat {
  Z <- draw()
  if (is.null(Z)) { break }
  hits <- hits + sum(crossprod(y, Z) >= observed)
}
(1 + hits) / 10001
```

With whole-number scores we can compute the same sums without storing
any assignments. We reset the seed and use the same sampler to reproduce
the draws.

``` r

set.seed(701)
sums <- sample_rank_sums(y, z, 10000, strata = block, sampler = "cpp_pairs")
stopifnot(sum(sums >= observed) == hits)
(1 + sum(sums >= observed)) / 10001
```

With `"cpp_pairs"` we use one random integer for up to 30 pairs with one
treated member each. We draw treatment for these pairs first. We use the
usual C++ method for all other strata.

With `"cpp_smaller"` we use the same method for pairs. In strata with
more than 56 units and a treated majority, we draw the controls without
replacement. With 90 of 100 treated we need just ten selections. We add
the 90 treated scores directly to preserve ties. The [prototype
timings](https://bowers-illinois-edu.github.io/fastRI/docs/smaller-group-timing.md)
include designs with and without pairs.

With `sampler = "cpp_smaller"`,
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
reuses the list of units within a call for each stratum with at least
2,048 units and up to 2.5% treated. After each draw we restore the
positions we changed. We draw the same units for the same seed. We chose
these cutoffs from [timings on two
computers](https://bowers-illinois-edu.github.io/fastRI/docs/reuse-range.md).

``` r

set.seed(902)
draw <- complete_randomization_batches(100, 90, 10, sampler = "cpp_smaller")
Z <- draw()
set.seed(902)
z <- as.numeric(1:100 <= 90)
sums <- sample_rank_sums(1:100, z, 10, sampler = "cpp_smaller")
stopifnot(identical(sums, crossprod(Z, 1:100)))
```

With `"cpp_auto"` we use the `"cpp_smaller"` method except in strata
larger than 56 units with 45% through 55% treated, inclusive. There we
start with independent fair labels. We switch randomly chosen units from
the group with too many members until we reach the requested counts. We
chose the cutoffs from [timings of full upper-tail
tests](https://bowers-illinois-edu.github.io/fastRI/docs/auto-sampler.md).
We keep all defaults unchanged.

``` r

# Treat 49 of 100 in one stratum and 80 of 100 in the other.
block <- rep(1:2, each = 100)
z <- as.integer(rep(1:100, 2) <= c(49, 80)[block])
scores <- rep(0:4, 40)
set.seed(903)
sums <- sample_rank_sums(scores, z, 10000, block, sampler = "cpp_auto")
observed <- sum(scores[z == 1])
(1 + sum(sums[, 1] >= observed)) / (1 + nrow(sums))
```

With `"cpp_rule"` we keep the same methods for pairs and strata of up to
56 units. In larger strata we use the fraction in the smaller group.
Below 32% we select its members one at a time. From 32% through 43% we
mark each unit independently with probability 3/8. Above 43% we start
with fair labels. After either start we switch uniformly chosen units to
reach the required counts. We chose the cutoffs from [timings on two
machines](https://bowers-illinois-edu.github.io/fastRI/docs/sampler-strata.md).

``` r

# Treat 40 of 100. Draw the same assignments for labels and sums.
z <- as.integer(1:100 <= 40)
set.seed(904)
draw <- complete_randomization_batches(100, 40, 100, sampler = "cpp_rule")
Z <- draw()
set.seed(904)
sums <- sample_rank_sums(1:100, z, 100, sampler = "cpp_rule")
stopifnot(identical(sums, crossprod(Z, 1:100)))
```

Changing the sampler can change the assignments for a given seed.
Changing the batch size preserves them. See [the comparison of R and C++
draws](https://bowers-illinois-edu.github.io/fastRI/docs/cpp-samplers.md).

For a small completely randomized experiment, we can compute several
rank sums on exactly the same assignments. In this example we treated
ranks 1 and 6. We include ties in each upper tail.

``` r

library(fastRI)
r <- 1:6
scores <- cbind(Wilcoxon = r, Stephenson = choose(r - 1, 2))
observed <- colSums(scores[c(1, 6), ])
sums <- exact_rank_sums(scores, m = 2)
colMeans(sweep(sums, 2, observed, ">="))
# Wilcoxon  Stephenson
# 0.6000000  0.3333333
```

Each row of `sums` represents one assignment. We use whole-number scores
so that we can add and subtract them without losing ties. By default the
enumeration can contain up to one million numbers. For larger designs we
can use
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
to compute the sums as we draw treatment. Here we sample from the same
design as above so we can compare the Monte Carlo and exact p-values.

``` r

set.seed(901)
z <- c(1, 0, 0, 0, 0, 1)
draws <- sample_rank_sums(scores, z, nperm = 10000)
hits <- colSums(sweep(draws, 2, observed, ">="))
(1 + hits) / (1 + nrow(draws))
```

We add the observation once and keep every random recurrence. For
[blocked
designs](https://bowers-illinois-edu.github.io/fastRI/docs/public-rank-sums.md),
supply `strata` to hold the observed treated count fixed within each
block.

``` r

library(fastRI)

# Saddlepoint permutation p-value for a linear statistic, 8 matched pairs.
y      <- c(14.1, 16.0, 7.4, 15.3, 4.3, 11.5, 7.6, 10.9,
            9.5, 15.7, 7.5, 11.9, 12.2, 7.9, 13.4, 13.4)
strata <- rep(1:8, each = 2)
trt    <- rep(c(0, 1), 8)

fastperm_spa_linear(score = y, treatment = trt, strata = strata)$p.value
#> [1] 0.06052
```

For one-sided tests at the smallest and largest possible treated sums,
fastRI computes exact probabilities. Suppose we treat two of four units
with scores 1, 2, 2, 3. We can reach the maximum sum of 5 by treating
the unit with score 3 and either unit with score 2. The upper-tail
p-value is 2/6.

``` r

y <- c(1, 2, 2, 3)
z <- c(0, 1, 0, 1)
fastperm_spa_linear(y, z, rep(1, 4), "greater")$p.value
#> [1] 0.3333333
```

For independent strata, fastRI multiplies the probabilities of
[attaining the extreme in each
stratum](https://bowers-illinois-edu.github.io/fastRI/docs/tail-theory.md).
For a probability too small for R to store, we can ask for its log with
`saddlepoint_tail(cg, cg$supmax, log.p = TRUE)`, where `cg` is the
result of `fastperm_linear_cgf(y, z, rep(1, 4))`.

## The four-tier dispatch (the plan)

The intended design routes each call to the fastest method that is
accurate for the user’s combination of design, statistic, and Gamma.
**Only Tier 1 exists today.**

- **Tier 0** — defer to Rosenbaum’s own software when the design and
  statistic match a case his asymptotics cover. *Not implemented.*
- **Tier 1** — saddlepoint approximation for linear or
  asymptotically-linear statistics. Closed-form and fast.
  **Implemented** for linear and quadratic statistics.
- **Tier 2** — cross-entropy adaptive importance sampling for nonlinear
  statistics on exchangeable or stratified designs. *Not implemented.*
- **Tier 3** — Monte Carlo with Besag-Clifford adaptive stopping, as a
  fallback. *Not implemented.*

Sensitivity analyses are intended to warm-start the tilt across the
Gamma grid rather than recompute at each Gamma. *Not implemented.*

## Known limitations

When R stores the [minimum and maximum as the same
number](https://bowers-illinois-edu.github.io/fastRI/docs/rounded-extremes.md),
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
can still identify an observed extreme from the treatment labels for a
one-sided test. If an interior sum rounds to an extreme, fastRI reports
a precision error.
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
also reports a precision error when distinct extremes both round to the
supplied threshold.

For thresholds strictly between the smallest and largest sums, fastRI
still uses a continuous saddlepoint approximation. For two-sided tests
we evaluate both tails at the observed distance from the mean. Either
threshold can fall inside the range.

When few sums are possible, the approximation can understate the
p-value. For example, in 10 matched pairs with many zero outcomes we
found 19 distinct sums among 1,024 assignments. At two interior
thresholds we obtained 0.124 and 0.174. The exact p-values were 0.188
and 0.250.

There is a hard limit underneath this that no approximation can cross. A
discrete permutation distribution has a smallest attainable p-value –
0.0625 in that example – and no p-value below it is achievable at any
computational budget. A continuous approximation will nonetheless report
values below the floor on some designs. Where multiplicity corrections
need thresholds near or under that floor, use exact enumeration instead
of the saddlepoint.

The quadratic module discusses the same effect:
`vignettes/ mathematical-foundations.Rmd` treats the residual at small
stratum counts as a finite-discrete-representation effect rather than
curvature, and a lattice-aware correction is noted there as deliberately
out of scope for now. A dispatcher that chooses Tier 1 automatically
will need a support-size check, not only a check on the CGF’s
convergence domain: on a coarse lattice the CGF is perfectly well
behaved and the approximation is still wrong.

## Installation

From the root of a checkout with `Package: fastRI` in `DESCRIPTION`, run

``` r

remotes::install_local(".")
```

Building from source requires a C++ compiler. The package includes
Daniel Steinberg’s [revdoor](https://github.com/dstein64/revdoor) header
with its MIT license. The compiled functions use R’s native interface
and require no additional R package.

## Related

- Companion paper repository (local sibling): `~/repos/fastperm-paper/`
- Design memo: `docs/memo.md`
- Mathematical vignette: `vignettes/mathematical-foundations.Rmd`
- Intellectual lineage: Robinson (1982, JRSS-B); Mehta, Patel, and
  Senchaudhuri (1988, JASA); Besag and Clifford (1991); Rosenbaum’s
  sensitivity-analysis line of work; Gao et al. (2024) on the
  conditional saddlepoint.

## License

MIT. See `LICENSE` and `LICENSE.md`.

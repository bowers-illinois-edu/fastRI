# fastRI

fastRI draws or lists binary treatment assignments under complete,
blocked and cluster randomization. Researchers can evaluate their own
statistics on the assignments. Package authors can also use fastRI to
compute several treated sums on the same assignments or approximate
p-values for linear and quadratic statistics.

## Installation

Building fastRI from source requires R 4.1 or later and a C++ compiler.
From the package directory, we can install fastRI and its vignettes with

``` r

remotes::install_local(".", build_vignettes = TRUE)
```

We can install fastRI 0.2.3 from GitHub with the vignettes using

``` r

remotes::install_github("bowers-illinois-edu/fastRI@v0.2.3",
                        build_vignettes = TRUE)
```

We renamed the package from `fastperm` to `fastRI`. Existing functions
keep their original names, including
[`fastRI::fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md).

## Testing with your own statistic

With
[`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
we can test whether treatment changed anyone’s outcome. Here we treat
one person in each of two pairs. We compare the sample variance among
treated people with the sample variance among controls. For each
assignment fastRI calls `difference(y, z)` with the same outcomes `y`
and the corresponding treatment vector `z`.

``` r

y <- c(0, 1, 2, 4)
z <- c(1, 0, 0, 1)
pair <- c(1, 1, 2, 2)
difference <- function(y, z) {
  var(y[z == 1]) - var(y[z == 0])
}
difference(y, z)  # 15/2
fastRI::perm_test(y, z, statistic = difference, strata = pair,
                  method = "exact", alternative = "greater")$p.value  # 1/4
```

With one person treated per pair, we have four possible assignments.
Only the observed assignment gives a difference as large as 15/2, so the
upper-tail p-value is 1/4. For larger experiments we can use
`method = "monte_carlo"` and specify `nperm` in advance. In either
method we can supply a data frame of outcomes and covariates as `y`. The
statistic must return one finite number using the same rule for every
assignment.

## Choosing a method

For a statistic such as a difference of variances, we can draw
assignments in batches and compute the statistic on each column. For a
small experiment,
[`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md)
lists every assignment once, including the observed one. Each call to
the returned function supplies up to 1,024 columns by default. We pool
results across batches, including a short final batch. For an example
with schools of different sizes, see
[`vignette("exact-assignment-batches", package = "fastRI")`](https://bowers-illinois-edu.github.io/fastRI/articles/exact-assignment-batches.md).
For whole-number scores we can compute treated sums directly in C++ with
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md).
Under complete randomization we can also compute the treated sums for
every assignment with
[`exact_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_rank_sums.md).

[`exact_linear_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_linear_tail.md)
computes an inclusive one-sided p-value for a single fixed whole-number
score per unit under complete or blocked randomization. It conditions on
the treated count in each block. Use `log.p = TRUE` for very small
probabilities. The function stops if the unresolved sums exceed its
state limit.

In ten pairs with scores 0 and 1, suppose eight higher scorers receive
treatment. Of 1,024 assignments, 45 tie the observed sum and 11 exceed
it.

``` r

score <- rep(1:0, 10)
treated <- c(rep(1:0, 8), rep(0:1, 2))
pair <- rep(1:10, each = 2)
fastRI::exact_linear_tail(score, treated, pair)  # 56/1024 = 0.0546875
```

For a much smaller tail, treat one person in each of 1,075 independent
pairs scored 0 and 1. If every higher scorer receives treatment, the
upper tail is $`2^{-1075}`$, halfway between zero and the smallest
positive double. Depending on the platform, the ordinary result can be
zero with a warning or the smallest positive double without a warning.
Request the log probability directly to recover `-1075 * log(2)`.

When sampling, the calling package chooses the weights, score
transformations, treatment of ties and combination of tests. In the
upper-tail examples below we count equality and include the observation
once in addition to the random draws.

For a linear sum or a quadratic form in sums we can approximate a
p-value without sampling. We supply one row per randomized unit and a
single stratum for complete randomization. For a trial that randomizes
schools, we first total pupil scores by school if we want the sum for
treated pupils. If the number of treated pupils varies, their mean has a
varying denominator. We can recompute that mean on each draw.

[`fastperm_spa_quadratic()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_quadratic.md)
defaults to `method = "gaussian"`. With `method = "saddlepoint"` we use
numerical integration for small numbers of independent score columns.
With 32 nodes per dimension the limit is three such columns. We use the
Gaussian approximation at or below the permutation mean of the
quadratic, near that mean and in some extreme tails where integration
fails.

fastRI does not yet support more than two treatment levels or
sensitivity analysis with Rosenbaum’s Gamma.

## Reproducing draws

We record the R and fastRI versions, all three settings from
[`RNGkind()`](https://rdrr.io/r/base/Random.html), the seed and the
sampler. We keep the order of rows and factor levels fixed. fastRI
orders clusters by first appearance. Changing the sampler can change the
assignments for the same seed. Changing the batch size preserves the
sequence if we use no other random numbers between batches.

For example, riposte uses these R settings and `"cpp_smaller"` for its
optional fastRI sampler.

``` r

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(719)
```

All C++ samplers require `sample.kind = "Rejection"`. The assignment
generators default to `"R"`. The default sampler for
[`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md)
is `"cpp"`. For Monte Carlo tests,
[`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md)
uses `"cpp_rule"`.

## Reference

In [Choosing an approximation for a permutation
p-value](https://bowers-illinois-edu.github.io/fastRI/articles/choosing-an-approximation.html)
we compare exact, normal and saddlepoint p-values for the same treated
sum. Two examples show how both approximations can lead us to reject at
0.05 when the exact test would not. With the vignettes installed, we can
run
[`vignette("choosing-an-approximation", package = "fastRI")`](https://bowers-illinois-edu.github.io/fastRI/articles/choosing-an-approximation.md).

See [the permutation
memo](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/permutations.md)
for examples of enumeration, sampling, memory use and ties in the upper
tail. We credit the people behind the algorithms, code and comparisons
in [Whose work are we building
on?](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/credits.md).

| Function | What it does |
|----|----|
| [`perm_test()`](https://bowers-illinois-edu.github.io/fastRI/reference/perm_test.md) | Compute an exact or Monte Carlo p-value for a statistic you supply |
| [`exact_assignment_batches()`](https://bowers-illinois-edu.github.io/fastRI/reference/exact_assignment_batches.md) | List every assignment once for individuals or whole clusters, with or without blocks |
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
| [`fastperm_spa_quadratic()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_quadratic.md) | Approximate the upper tail of a quadratic form |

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

## Blocked randomization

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

## Choosing a C++ sampler

- With `"cpp"` we sample independently in each stratum.
- With `"cpp_pairs"` we use one random integer for up to 30 pairs with
  one treated member each. Choose this option for blocked draws, cluster
  draws or
  [`sample_rank_sums()`](https://bowers-illinois-edu.github.io/fastRI/reference/sample_rank_sums.md).
- With `"cpp_smaller"` we also draw controls in strata larger than 56
  where most units receive treatment. We sum treated scores directly to
  preserve ties. When the treated fraction is small we can [reuse the
  list of
  units](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/reuse-range.md).
- With `"cpp_auto"` or `"cpp_rule"` we choose a method for each stratum
  according to size and treatment fraction. We report [timings against
  libcoin](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/sampler-strata.md)
  for the latter.
- With `"cpp_grouped"` we can [draw several
  positions](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/grouped-timing.md)
  from one random integer.

## Enumerating and sampling rank sums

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
designs](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/public-rank-sums.md),
supply `strata` to hold the observed treated count fixed within each
block.

## One treated unit or one control

When treatment varies in just one stratum with one treated unit or one
control,
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
computes exact p-values. We can ignore strata where everyone receives
the same treatment because they add the same amount to every treated
sum.

Suppose we treat the person scoring 0. Two of the three possible scores
are at least 0, so the upper-tail p-value is 2/3. If we leave that
person as the only control, we subtract the control’s score from the
total. The lower-tail p-value is then 2/3.

``` r

library(fastRI)
y <- c(-1, 0, 1)
z <- c(0, 1, 0)
fastperm_spa_linear(y, z, rep(1, 3), "greater")$p.value
fastperm_spa_linear(y, 1 - z, rep(1, 3), "less")$p.value
```

For a two-sided test we compare absolute distances from the permutation
mean. We include ties in all three tests.

## Approximating tails

``` r

library(fastRI)

# Saddlepoint permutation p-value for a linear statistic, 8 matched pairs.
y      <- c(14.1, 16.0, 7.4, 15.3, 4.3, 11.5, 7.6, 10.9,
            9.5, 15.7, 7.5, 11.9, 12.2, 7.9, 13.4, 13.4)
strata <- rep(1:8, each = 2)
trt    <- rep(c(0, 1), 8)

fastperm_spa_linear(score = y, treatment = trt, strata = strata)$p.value
#> [1] 0.06051821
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
stratum](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/tail-theory.md).
For a probability too small for R to store, we can ask for its log with
`saddlepoint_tail(cg, cg$supmax, log.p = TRUE)`, where `cg` is the
result of `fastperm_linear_cgf(y, z, rep(1, 4))`.

## Known limitations

When R stores the [minimum and maximum as the same
number](https://github.com/bowers-illinois-edu/fastRI/blob/main/docs/rounded-extremes.md),
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
can still identify an observed extreme from the treatment labels for a
one-sided test. When we need an approximation but an interior sum rounds
to an extreme, fastRI reports a precision error.
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
also reports a precision error when distinct extremes both round to the
supplied threshold. If rounding prevents fastRI from locating the
saddlepoint reliably, it now reports a precision error. This can happen
when score differences vary widely across strata.

At interior thresholds
[`saddlepoint_tail()`](https://bowers-illinois-edu.github.io/fastRI/reference/saddlepoint_tail.md)
approximates each tail. For observed sums
[`fastperm_spa_linear()`](https://bowers-illinois-edu.github.io/fastRI/reference/fastperm_spa_linear.md)
uses that approximation outside the exact cases above. Very near the
mean fastRI uses a normal approximation. If the Lugannani-Rice
calculation gives an invalid probability in either tail, fastRI reports
an error.

With ten pairs scored 0 and 1 we can treat the person scoring 1 in eight
pairs. The exact upper tail is (45 + 10 + 1)/1024 = 0.0546875. Both
approximations give p-values below 0.05.

A continuous approximation can give a smaller p-value than any we could
obtain by enumerating assignments. When this could affect a decision we
can use exact enumeration where feasible or compare with a test using
sampled assignments. The [mathematical
vignette](https://bowers-illinois-edu.github.io/fastRI/articles/mathematical-foundations.html)
explains the quadratic approximation.

## License

The package includes Daniel Steinberg’s
[revdoor](https://github.com/dstein64/revdoor) header with its MIT
license. The compiled functions use R’s native interface. See
[LICENSE](https://github.com/bowers-illinois-edu/fastRI/blob/main/LICENSE)
and
[LICENSE.md](https://bowers-illinois-edu.github.io/fastRI/LICENSE.md).

# Joint normal approximations for several statistics

For a balance test or the maximum of several standardized rank sums,
I would compute the joint permutation moments once. We may then need
no draws at all. We must keep [the assignment sampler](assignment-theory.md)
for statistics that depend on the individual assignments in other ways.

## Which part is exact

Under the sharp null hold the score vectors fixed. Within a stratum
of $n$ units choose $k$ uniformly for treatment, independently across
strata. Let $s_i$ be the score vector for unit $i$ and $\bar s$ the
stratum average. For $n>1$ and the sum $T$ of treated score vectors in this
stratum,

$$
E(T)=k\bar s,\qquad
\operatorname{Cov}(T)=
\frac{k(n-k)}{n(n-1)}
\sum_{i=1}^n(s_i-\bar s)(s_i-\bar s)^\top.
$$

Each unit has probability $k/n$ of treatment. Each distinct pair
has probability $(k/n)((k-1)/(n-1))$ of joint treatment.
Expanding the covariance with those probabilities gives the formula.
A singleton or a fixed assignment contributes zero covariance.
We add means and covariances across strata. Sizes and treated
fractions can differ. [Strasser and Weber, Remark 2.4](https://www.math4tune.com/publications/Strasser%201999%2C%20permutation%20statistics%2C%20article.pdf#page=8)
and [Hothorn et al., Appendix A](https://doi.org/10.18637/jss.v028.i08)
give the underlying results.

[fastperm_linear_cgf_mv()](../R/cgf-stratified-mv.R) already computes
these moments. Before using them more widely we should share the
[sampler's grouping rule](numeric-block-labels.md). On the laptop
`as.factor(c(1e15, 1e15 + 1, 1e15, 1e15 + 1))` returned one level.
The sampler groups units 1 and 3 together and units 2 and 4 together.
With scores 0, 1, 0, 1 in that order and one treated per pair,
the treated sum is always 1, so its variance is zero. If we treat
two of four in a single stratum, one of six assignments gives 0,
four give 1 and one gives 2. The variance becomes $(1+1)/6=1/3$.

## When to use the joint normal distribution

The normal approximation in Section 3.2 of the coin article assumes
that every block grows. For pairs mixed with larger strata,
[Tuvaandorj, Corollary 2.3(b)](https://arxiv.org/pdf/2402.14764v2#page=6)
gives one sufficient alternative. Drop deterministic strata.
Keep the number of scores fixed. As the total number $N$ of remaining
units grows, center scores within strata. Suppose the largest centered
score vector length divided by $\sqrt N$ tends to zero and the
average squared length stays bounded. Suppose the smallest eigenvalue
of the total covariance divided by $N$ stays bounded away from zero.
The binary labels satisfy the other moment condition because they
are bounded by one. Then the centered vector standardized by its
covariance converges in distribution to a standard multivariate normal.
We would remove exact linear dependencies before applying this result.

[Tian, Yang and Ding, Theorems 1 and 4](https://arxiv.org/pdf/2503.13986)
give bounds on absolute error for one linear statistic and for
convex regions of a standardized vector. The latter include the
regions below a maximum or a positive quadratic threshold. The
bound in Theorem 4 can be uninformative with many small blocks.
Neither result guarantees small relative error in a rare tail.

For example, suppose four pairs each have scores 0 and 1. All
other pairs are tied at zero. If we treat all four high scores,
the exact upper tail is $(1/2)^4=0.0625$. The mean is $4/2=2$
and the variance is $4/4=1$. The uncorrected normal upper tail is
`pnorm(2, lower.tail = FALSE)`, or 0.02275. At 0.05 we would make
opposite decisions. Adding tied pairs leaves the variance at one,
so the variance per unit tends to zero. If we drop those pairs,
the number of remaining units stays at eight.

## What to compute

- For a centered quadratic using the inverse permutation covariance
  on its positive variance directions, the joint normal calculation
  reduces to a chi-square tail. Standardization gives independent
  standard normals in those directions. We square and sum them.
  The degrees of freedom equal the rank. For positive rank I would
  use `pchisq()` directly in this case. [The Gaussian option](../R/saddlepoint-quadratic.R)
  currently adds a saddlepoint approximation to the weighted
  chi-square calculation. For another metric the weights can differ.
- For a maximum, all components must stay below the threshold for
  the maximum to do so. We can integrate that rectangle using
  [mvtnorm](https://cran.r-project.org/web/packages/mvtnorm/refman/mvtnorm.html).
  Its default algorithm uses randomization. We should record its
  seed and numerical error separately from the normal approximation.
- For a more complicated combination of a few fixed sums, we could
  draw the score vector jointly, then compute the combination.
  Independent component draws would destroy the dependence.
  Marginal normality alone cannot justify this step. If scores
  change with assignment we need a separate argument.

For a single linear statistic see [direct tail methods](tail-theory.md).

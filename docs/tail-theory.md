# Computing one randomization tail

For a fixed score per unit, I would first ask how many distinct
treated sums we need to track. With few sums we can often compute
the tail exactly. With many sums across independent strata I would
keep the saddlepoint approximation. For an arbitrary statistic I
would keep [sampling assignments](assignment-theory.md).

We condition on fixed outcomes under the sharp null. We draw a
uniform subset of the specified size independently in each stratum.
For the treated sum $T$ and its observed value $t$ we want
$P(T\ge t)$. For the lower tail we can use $-T$ and $-t$.
Subtracting one inclusive tail from one loses the ties.

## An exact tail without the whole distribution

We start with the treated sum so far. Within each
stratum we add the smallest scores we can still treat to meet its
quota. This gives the minimum final sum. Using the largest scores
instead gives the maximum. If the minimum reaches $t$, we can count
every completion at once. If the maximum is below $t$, we can
discard them all. In each stratum with $r$ units left and $j$ still
to treat, we have $\binom rj$ completions. We multiply across strata.
With many ties we can also combine partial assignments with the same
sum and the same choices left, retaining their multiplicities.

[Mehta, Patel and Senchaudhuri (1992)](https://doi.org/10.1080/10618600.1992.10474574)
use the maximum remaining sum to discard partial assignments
that cannot reach the threshold (Section 3.1, pp. 28--33).
They retain the distribution in the requested tail. When we
only want its probability, we can also count completions that
are certain to qualify. See [the example with a pair and a larger
stratum](assignment-lattice.md) for how to preserve ties and the
original denominator. Pruning may save little near the center with distinct
scores. The [benchmark](../dev/pair-benchmark/worker.R) used only
five score values. We should distinguish results for those scores
from results for untied ranks.

At the maximum we need only count ties. If we treat two of four
units with scores 1, 2, 2, 3, we must treat the 3 and one of the
two 2s. The exact upper tail at 5 is $2/\binom42=1/3$.
For independent blocks we multiply the fractions attaining each
block maximum. This calculation also covers constant blocks.
At the maximum of a nonconstant sum no finite saddlepoint exists.
For finite $\theta$, weights proportional to $\exp(\theta T)$
still give smaller sums positive probability. The weighted mean
therefore stays below the maximum.

## When a saddlepoint can help

[Robinson (1982)](https://doi.org/10.1111/j.2517-6161.1982.tb01191.x)
developed tail approximations for permutation tests.
[fastperm_spa_linear()](../R/spa-linear.R) already approximates
either tail without draws. A finite-sample result by
[Niu, Huang, Ray Choudhury and Katsevich](https://doi.org/10.1093/biomet/asag063)
lets us say more for independent strata.

Here is a sufficient condition derived from
[Theorem 1, equations 18--21](https://arxiv.org/pdf/2407.08911v6#page=8).
Center each stratum's random treated sum at its design mean.
Let $a$ be the largest absolute value any centered stratum sum
can take. Let $V>0$ be the variance of their sum. Write
$z=|t-E(T)|/\sqrt V$. If

$$
\frac{a(1+z)}{\sqrt V}\longrightarrow 0,
$$

the relative error of their Lugannani--Rice formula vanishes along
that sequence of designs and thresholds.

To see why, each centered sum $X$ satisfies
$|E(X^k)|\le a^{k-2}E(X^2)$ for integers $k\ge3$. This suffices for (18).
Using $a$ for every stratum in (19), the two quantities in (20)
become $a(1+z)/\sqrt V$ and $az/\sqrt V$. Both vanish. The bound
in (21) is a universal constant times the first quantity.

For $m$ independent pairs with scores 0 and 1 in each pair,
$a=1/2$ and $V=m/4$. The condition reduces to
$(1+z)/\sqrt m\to0$. Adding tied pairs changes neither $a$ nor
$V$. For one large stratum $a\ge\sqrt V$, so we need a different
argument. This is a sufficient condition, without a numerical
cutoff for choosing a method. The theorem concerns the formula.
It does not cover our numerical derivatives or our normal
approximation near the mean.

## Where physics and numerical analysis help

For $k$ treated among $n$ units with scores $s_i$, the coefficient
of $x^k$ in $\prod_{i=1}^n(1+x\exp(\theta s_i))$ gives the sum
of $\exp(\theta T)$ over assignments. Each selected term contributes
one treated unit. Dividing by $\binom nk$ gives the moment generating
function. Physicists use the same polynomial for a fixed number of
fermions [Schmidt and Schnack, p. 7](https://arxiv.org/pdf/cond-mat/0104293#page=7).

[Our recursion](../R/cgf-stratified.R) computes the log of this
coefficient, then repeats the calculation at nearby values of
$\theta$ to estimate derivatives. I would weight each partial assignment by $\exp(\theta u)$
for its sum $u$, normalizing within each treated count. I would
carry the weighted mean and variance through the recursion. When we include
a unit we add its score to the mean. When we combine the two cases
we use the within-case variance plus the variance of the case means.
For the moment generating function $M$, differentiating the
exponentials gives weighted mean $M'/M$ and second moment $M''/M$.
Thus $(\log M)'=M'/M$ and $(\log M)''=M''/M-(M'/M)^2$ is the variance.
We could also use the control count when smaller by negating the
scores and adding the fixed total. We still need roughly
$n\min(k,n-k)$ updates per evaluation. A large balanced experiment
can favor direct sampling.

## Other ways to spend fewer draws

- For mixed strata we could compute the distribution of one part
  exactly. On drawing a sum $u$ for the rest, we would use the exact
  probability that the first part reaches $t-u$. Averaging these
  probabilities estimates the tail without bias. It removes the
  variance from redrawing the first part given the rest. [Asmussen](https://doi.org/10.1017/S1748499517000252)
  reviews conditional Monte Carlo. We still need to compare precision
  per second. Unbiased estimation alone does not ensure test validity.
- To oversample rare assignments, we can choose a sampling law that
  gives every allowed assignment positive probability. For a fixed
  number of independent draws from that same law, [Harrison, Theorem 2](https://arxiv.org/pdf/1004.2910#page=5)
  gives a valid test. Weight each assignment by its design probability
  divided by its sampling probability. Include the observed assignment
  in both sums. Divide the weight in the inclusive tail by total
  weight. Choose the law independently of the observed assignment.
  We can use fixed scores to do so. Tuning to the observed statistic,
  as in [cross-entropy estimation](https://doi.org/10.1515/sagmb-2021-0067),
  requires separate justification even with fresh final draws.
- For complicated tails, [Golikov et al., Sections 3.1 and 3.4](https://arxiv.org/pdf/2607.12853)
  study successively more extreme thresholds. For two pairs scored
  0 and 1, the squared centered sum is largest when we treat both
  high scores or both low scores. Flipping one pair leaves that
  extreme set. A sampler restricted to it cannot reach the other
  maximum by single flips. I would defer this approach.
- If we need only a decision, [Gandy](https://arxiv.org/abs/math/0612488)
  bounds the chance of disagreeing with the ideal decision.
  [Fischer and Ramdas](https://doi.org/10.1093/jrsssb/qkaf014)
  give tests valid under optional stopping. Neither goal requires
  estimating a rare p-value precisely. Near a cutoff we may still
  need many draws.

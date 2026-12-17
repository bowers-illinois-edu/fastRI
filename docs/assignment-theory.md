# Faster draws from the randomization design

I would keep the C++ sampler as the first priority. A researcher
can use the assignments for any statistic. For fixed scores we can
often avoid returning the assignments. For a single p-value we may
even avoid drawing them. See [tail calculations](tail-theory.md)
and [joint normal approximations](joint-normal.md).

I assume independent strata with a fixed treated count in each.
Within each stratum we draw uniformly. Under complete randomization
we have one stratum. For cluster randomization we assign whole
clusters. We allow repeats across independent draws.

## Where we can save work

In the [study without pairs](mixed-strata.md) libcoin computed the
upper-tail p-value faster than either fastRI sampler on both machines. We timed the entire test.
We measured [the time to return assignments](smaller-group-timing.md#where-the-time-went)
separately in the subsequent comparison.

In [our C++ sampler](../src/assignment_batch.cpp) we number the possible
treated subsets for strata up to size 56. We draw one number uniformly
and recover the corresponding subset. We can do this for some larger
strata too. The limitation on the number we pass to R depends on
how many subsets we have.

Four strata in each [group of 500 units](../dev/pair-benchmark/worker.R)
use the partial shuffle. Each time we choose one unit we call
`R_unif_index()`. The totals below cover only those four strata.
The last column uses subset numbers when the number of choices
is at most $2^{53}$.

| Treated | Current | Choose smaller group | Number subsets where feasible, otherwise choose smaller group |
| --- | ---: | ---: | ---: |
| 19 of 57 | 19 | 19 | 1 |
| 10 of 100 | 10 | 10 | 1 |
| 90 of 100 | 90 | 10 | 1 |
| 87 of 123 | 87 | 36 | 36 |
| Total | 206 | 75 | 39 |

Every possible set of controls determines a unique treated set.
For either allocation in 100 units we have
$\binom{100}{10}=17{,}310{,}309{,}456{,}440$ choices.
We need 44 bits to number them starting at zero.
We need 50 bits for $\binom{57}{19}$ choices but 104 bits for
$\binom{123}{36}$. R can represent all integers through $2^{53}$
exactly as doubles. We would precompute only the subset counts we need. Otherwise even intermediate counts can overflow.

I would compare both alternatives. [R's rejection sampler](https://github.com/wch/r-source/blob/trunk/src/main/RNG.c#L849-L872)
uses three calls to `unif_rand()` per attempt at 44 bits.
We may need retries. We also pay to recover the subset.
The table predicts neither seconds nor a winner.

## Alternatives for other designs

- For a small sample from a large stratum, [Ting, Algorithm 2](https://arxiv.org/pdf/2104.05091#page=2)
  stores just the positions changed by the partial shuffle. We can
  avoid initializing an array as long as the stratum. This helps
  most when we return indices or sums. Returning every treatment
  label still requires writing every label.
- For a large stratum with both groups large, [Sanders et al., Sections 3.1--3.2](https://arxiv.org/pdf/1610.05141#page=4)
  split the units into two groups. We can draw the treated count in
  the first group from the hypergeometric distribution. We then draw
  uniformly within both groups given their counts. This splits work
  across processors without imposing a new block restriction.
- For many pairs, we already use one random bit per pair in
  `cpp_pairs`. For other designs [Zhang, preprint, Section 6](https://arxiv.org/pdf/2607.14302)
  shows why reusing information about selection order can bias a
  partial shuffle. I would keep the simpler samplers until we know
  how much time we spend generating random bits.

## Reproducibility and ties

I would keep the existing R random stream available. For parallel
draws, [Random123](https://random123.com/) lets us request a random
word by number. We could reserve a distinct sequence for each
assignment and stratum, including retries. A worker could then
reproduce assignment 500 without knowing which worker drew 499.
We would record the generator, version, seed and ordering of units
and strata. We would also record how we number the words. This would be a new stream.

We must also reproduce the comparisons with the observed statistic.
Suppose 90 of 100 units receive treatment. One score is $2^{53}-90$.
All other scores equal one. The largest treated sum is
$2^{53}-90+89=2^{53}-1$. But the total across both arms is
$2^{53}+9$. Even if we add exactly before rounding to the nearest double,
we store $2^{53}+8$. Subtracting ten ones gives $2^{53}-2$.
We would miss a tie with the directly computed maximum.
Even with integer scores allowed by [sample_rank_sums()](../R/sample-rank-sums.R),
subtracting the control sum from a rounded total can change a tie.
I would sum treated scores directly unless we can guarantee exact
intermediate sums. [Ahrens, Nguyen and Demmel](https://www2.eecs.berkeley.edu/Pubs/TechRpts/2015/EECS-2015-229.html)
describe how to reproduce a sum across addition orders. Repeating
the same rounding error would still leave the tie unresolved.

Before timing, I would verify the subset probabilities on small
designs, including mixed strata. I would then require identical
assignments across batch sizes within each sampler, identical sums
from the same assignments and identical tail decisions at ties.

## Test the smaller group first

I recommend trying one change in a private build of fastRI.
When a stratum has more than 56 units and more treated units
than controls, draw the controls without replacement. Use the
remaining rows to sum the treated scores directly. Keep the
current package available to reproduce earlier draws.

The [tests](../dev/smaller-group/test-smaller-group.R) compare
the proposed C++ draws with independent calculations in R.

- With 55 of 57 treated, we can choose the two controls in
  $57 \times 56 = 3192$ orders. Each ordered pair is equally
  likely under uniform sampling without replacement. Each pair
  occurs in two orders, so each assignment has probability
  $2/3192 = 1/1596$. With seed 343 I verified that the R reference
  draws included both orders of every pair.
- With 57 units we also compare treating 1 versus 56 and 28 versus
  29. For the proposed sampler the same seed should reverse each
  label when we exchange the sizes of the two groups.
- In the mixed study, we check every label and score sum after
  splitting the draws into batches. We check R's random number
  state as well, so the next draw stays reproducible. We use one
  indicator per unit to recover the treatment labels from the sums.
- With 90 of 100 treated, we check the large tie above for both
  tails. We compare the Monte Carlo p-values on the same draws.

## Private build results

The [private sampler](../dev/smaller-group/README.md) reproduced
all 54 expectations for drawing the smaller group on the laptop.
Four of the 715 existing expectations require the old sequence
of draws. The current package still meets all 715. I recommend
keeping the current samplers available for reproducibility.

We measured [time and peak memory](smaller-group-timing.md) for
assignments, treated sums and full tests on both machines.
The private sampler took less time than libcoin for the study
without pairs. We added [the package option](smaller-group-timing.md#package-option)
without changing the existing samplers or defaults.
We recorded the [prior work](credits.md#drawing-controls-when-most-units-receive-treatment)
on sampling the complement and the partial shuffle.

The public package passed the [laptop check](smaller-group-timing.md#package-check-and-timing-the-public-option).
We [timed the full test](public-sampler-timing.md) on both machines.

We then [compared 10%, 50% and 90% treated](complete-fractions.md).
We obtained the shortest median times for fastRI at 50% treated.
We [compared 49%, 50% and 51% treated](near-balance.md) on both machines.
We [timed the private sampler](unequal-sampler.md) with unequal groups.
We [compared six more allocations and tested the public option](auto-sampler.md).

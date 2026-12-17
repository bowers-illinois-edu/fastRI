# Selecting a small treated group in a large stratum

We [finished this comparison](sparse-timing.md) on both machines.
We planned to time two private C++ alternatives to `cpp_smaller`.
We may save time by asking R for fewer random integers. We may
also spend more time recovering unit numbers than we save.

## Three ways to treat two of 57

With `cpp_smaller` we ask R to pick one of 57 units uniformly.
We remove that unit, then ask R to pick one of the remaining 56.
We can select each pair in two orders, so the probability of
each treated pair is $2/(57 \times 56) = 1/1{,}596$.

We could instead number the pairs from 0 through 1,595.
In order of the larger member we start with (1,2), (1,3),
(2,3), (1,4). We ask R for one uniform integer in that range.
Each pair again has probability $1/1{,}596$. We can recover
the pair without listing all pairs. For example, we know that
pair number 3 starts the group ending in 4 because we can
form exactly three pairs from the first three units.
[Kruchinin and colleagues](https://doi.org/10.3390/a15020036)
describe this ordering for groups of any size.

We could also keep the two ordered choices but obtain both from
one accepted random integer. We would use
[Brackett-Rozinsky and Lemire's Algorithm 2](https://arxiv.org/pdf/2408.06213#page=7).
For example, with five units we have $5 \times 4 = 20$ ordered
choices. With eight random bits we have $2^8 = 256$ equally
likely inputs. Since $256 = 12 \times 20 + 16$, we give each
ordered pair 12 inputs. For the other 16 we start both choices
over. Each unordered pair gets $2 \times 12 = 24$ of the 240
accepted inputs.

## Where to switch

For this experiment we would change only the way we select
individual units in strata larger than 56. We would still select
the smaller group. When we select controls we would add the
treated scores directly to preserve ties.

- We would number subsets only when we can represent all the
  numbers exactly in R. With 100 units we can do this for 13
  treated but need the current sampler for 14.
  In R, `lchoose(100, 13:14) / log(2)` gives the number of bits
  before rounding up. Only the first fits in 53 bits. In C++
  we would use integer arithmetic to decide.
- To draw several positions together we would use the largest
  group with at most $2^{30}$ ordered choices. If only one
  position fits we would ask R for it directly, then try
  grouping again. We already use 30 random bits from R for
  pairs. [R can use several draws](integer-draws.md) to supply
  one integer, so we need to measure elapsed time.

## What we would compare

On the laptop and Koelsch we would time returning assignments
and computing an inclusive upper-tail p-value for a treated
rank sum separately. We would record peak memory in a fresh R
process for each run. For both 1,000 and 10,000 assignments we
would rotate the order of the three methods across seeds 901,
902 and 903.

We would treat 2 of 57, 10 or 90 of 100, 4 of 820, and 2 or 10
of 10,000. For the mixed design we would treat 1 of 2, 2 of 57,
10 of 100, 90 of 100, 0 of 4, 14 of 100 and 3 of 3.
We would replay each method's own assignments
to verify every sum and the treatment of ties. Changing methods
can change which assignments we get from a particular seed.
The installed package would stay unchanged.

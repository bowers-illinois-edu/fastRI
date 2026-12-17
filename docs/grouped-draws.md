# Choosing several units with one random integer

I recommend timing two ways to group choices against the current
`cpp_smaller` sampler. We might spend more time choosing the groups
than we save by calling R's random number generator less often.
We would use temporary copies of fastRI because changing groups
can change which assignments we get from a seed.

## Why try two pairs when we treat 4 of 820?

In our [earlier comparison](sparse-timing.md) we chose the largest
group we could draw from one 30-bit integer. We could select three
units together, then one more. But there are almost twice as many
possible inputs as ordered triples. We have to discard nearly half
the inputs to give every triple the same probability.

With two pairs we discard fewer inputs. Here is how to compute
the expected number of calls to R's `unif_rand()` for each method.
R needs two calls per 30-bit attempt. For one unit here R needs
one call per attempt with 1,024 possible inputs.

```r
group <- function(ways) {
  accepted <- floor(2^30 / ways) * ways
  2 * 2^30 / accepted
}
sum(1024 / (820:817))                       # 5.00 calls, one at a time
group(820 * 819 * 818) + 1024 / 817         # 5.16 calls, three then one
group(820 * 819) + group(818 * 817)         # 4.00 calls, two pairs
```

We would use [Brackett-Rozinsky and Lemire's method](sparse-sampling.md)
to choose several positions together. In the first copy we would
take the largest group that fits. In the second we would work
backwards from the last choice. For each possible group size we
would add its expected calls to the fewest expected calls for the
remaining choices. We would keep the size with the smallest total.
We would include this calculation in the timings.

## What we would measure

On the laptop and Koelsch we would time returning assignments
and computing an upper-tail rank test separately. We would use
1,000 and 10,000 assignments. We would rotate the order of the
three methods across seeds 901, 902 and 903. We would record
peak memory in a separate R process for each timing.

We would include 100 and 101 treated among 4,000 because fastRI
reuses its list of units through 4,000 / 40 = 100 treated.
We would also mix strata of different sizes and treated fractions.
For each method we would replay its assignments to check every
rank sum, including ties at the observed sum. We would check that
both computers reproduce the same draws for each method.

The [tests](../dev/grouped-draws/) cover the group sizes, assignment
probabilities, seeded draws and p-values.

May I implement and time the two alternatives on the laptop and Koelsch?

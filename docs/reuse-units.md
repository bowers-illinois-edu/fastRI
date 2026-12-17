# Reusing the list of units in cpp_smaller

We [timed a private version](reuse-timing.md) of `cpp_smaller` that fills
the list of unit numbers once per batch. We would require the
same assignments in the same order for the same seed.

## Which work could we avoid?

In the [earlier comparison](sparse-timing.md) we treated two of
10,000 units. With subset numbers the rank test took 0.70 ms on
the laptop. With `cpp_smaller` it took 8.28 ms. We changed both
how we chose the units and how often we filled the list.
This time we would keep the same calls to R for random numbers.

Suppose we start with units 1 through 6. If R chooses position 2
we select unit 2. We move unit 6 to position 2. We no longer
need the sixth slot for a unit, so we can record the changed
position there. If R chooses position 2 again, we select unit 6.
We move unit 5 there and record 2 in the fifth slot.

| Step | Available units in order | Saved positions |
|---|---|---|
| Start | 1 2 3 4 5 6 | |
| First choice | 1 6 3 4 5 | 2 |
| Second choice | 1 5 3 4 | 2 2 |

After we finish scoring the assignment we read the saved positions
from left to right. For each we restore the original unit in that
position and in the slot we just read. Restoring position 2 twice
still leaves unit 2 there. Each saved position lies at or before
the slot where we recorded it, so we cannot overwrite an unread
position. We use no second list.

## How we would compare

We would check every ordered triple from six units, including
the unselected units and all the slots after restoration. We
would compare the assignments with R's `sample.int()` and the
existing sampler. We would check the next random draws, batch
sizes, interleaved strata, treated sums and ties.

We would repeat the [seven designs](sparse-sampling.md) on
the laptop and Koelsch, adding 820 and 1,229 treated out of
2,049 to see whether restoring many positions slows us down.
For 1,000 and 10,000 assignments we would time returning labels
and computing the rank test separately. Each method would run
first for two of the four seeds. We would record peak process
memory and verify the draws outside the timed process.

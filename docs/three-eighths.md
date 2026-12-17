# Starting at 3/8 for 40% and 60% treated

I recommend testing nearby treatment fractions before choosing where
fastRI should use this method. At both 40% and 60% the C++ prototype
finished the full treated-sum test before libcoin and the current
`cpp_auto` on both machines. The public samplers still give the same
draws as before.

## Time to compute one upper-tail p-value

We drew 10,000 assignments of 10,000 units. We report median seconds
over seeds 901, 902 and 903. We counted ties and added the observed
assignment once. We used libcoin's individual-row method.

| Machine | Treated | Current cpp_auto | Prototype | libcoin |
|---|---|---:|---:|---:|
| Laptop | 40% | 0.823 | 0.293 | 0.414 |
| Laptop | 60% | 0.854 | 0.309 | 0.408 |
| Laptop | Mixed strata | 0.561 | 0.490 | 0.516 |
| Koelsch | 40% | 3.180 | 1.160 | 2.127 |
| Koelsch | 60% | 3.014 | 1.244 | 2.120 |
| Koelsch | Mixed strata | 1.803 | 1.654 | 1.925 |

The reduction at 40% on the laptop was about $1-0.293/0.823=64\%$.
We also timed returning the treatment labels without computing a
statistic. At 40% the laptop time fell from 0.835 to 0.276 seconds.

With 10,000 assignments the prototype finished first for every seed
in all three designs on both machines. At 1,000 assignments the
median times had the same ordering at 40% and 60%. On the laptop
at 60% the difference was only $0.041-0.040=0.001$ seconds.
We reproduced the ordered sums and final random states for each
method across machines. Changing methods changes the seeded draws.

In the mixed design we changed the method in only 20 of 140 strata.
We ran all three seeds for a method together. I would repeat close
comparisons under different loads before drawing conclusions about
small differences. The load average on Koelsch was about 40 on 40
logical processors when we started.

## Why try 3/8?

With 4,000 treated we currently select 4,000 units one at a time.
In the prototype we generate up to 30 independent marks at once.
We mark each unit with probability 3/8. We then add or remove
uniformly selected marks until exactly 4,000 units have marks.
At 60% treated we mark controls. We [expect about 1,410 calls](storage-and-draws.md#a-candidate-for-40-and-60)
to R's uniform integer generator per assignment.

Every initial set of a given size has the same probability.
At every switch we give every eligible unit the same chance.
Renumbering the units therefore leaves the distribution unchanged.
Any two sets of 4,000 differ only by such a renumbering, so each
has the same probability.

We checked [all ten pairs and all ten triples at five units](../dev/storage-and-draws/three-eighths/test-start.R).
Each had probability 1/10 in its respective design. The two pairs
tied at a rank sum of six contributed 2/10 to the upper-tail
probability of 6/10. We also checked that the C++ sums preserved
ties when subtracting the control sum from a rounded total would
have changed the p-value.

## What to compare next

We have [timings at two fractions and in mixed strata](../dev/storage-and-draws/three-eighths/README.md).
I would vary the smaller arm from 30% through 45% in steps of one percentage
point. Near 30% we may spend more time correcting the count
than selecting units directly. Near 45% we might do better starting
with the [fair tosses we already use](auto-sampler.md). We should
test both treatment and control as the smaller arm.

We then [compared all three methods and libcoin](sampler-range.md)
on both machines.

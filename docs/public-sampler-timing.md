# Timing the public fastRI samplers

I recommend `sampler = "cpp_smaller"` for new studies with both
pairs and strata larger than 56 units with a treated majority.
To reproduce earlier draws we need the original sampler and seed.

We timed one upper-tail test of a treated sum with integer scores
from -2 to 2. We included ties and added the observation once.
We used `sample_rank_sums()` for fastRI. For libcoin we included
the time to compute moments and extract the sampled sums. These are
times for the full test. We cannot infer from them how fast we
could return assignment matrices or compute other statistics.

## Where we saved time

With half of 100,000 units in pairs we can compare two fastRI
options that draw the pairs identically. With `cpp_smaller` we
select controls in the larger strata with a treated majority.
With `cpp_pairs` we select treated units there. At 10,000 assignments
we saved $1-2.097/4.811=56\%$ of the time on the laptop and
$1-4.850/9.275=48\%$ on Koelsch, rounded to whole percentages.
With everyone in pairs we use the same algorithm in both options.

Without pairs we had previously taken longer than libcoin.
At 100,000 units and 10,000 draws we now used
$1-4.762/7.784=39\%$ less time on the laptop and
$1-7.523/10.081=25\%$ less on Koelsch.
Compared with libcoin, we used about 7 MiB more on the laptop
and 6 MiB more on Koelsch.

## Median seconds and peak memory

We report median elapsed seconds over seeds 901 through 903.
In parentheses we report the median peak memory for the whole
R process in MiB, rounded to the nearest MiB. In the complete
experiment we treated 90% of the units. For the nonpaired strata
we varied the treated fraction within each [group of 500](../dev/smaller-group/public/README.md#designs-and-order).
We omitted `cpp_pairs` without pairs because it gives the same draws
as `cpp`.

### 10,000 assignments

| Units | Design | Machine | cpp | cpp_pairs | cpp_smaller | libcoin |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 10,000 | Complete | Laptop | 2.877 (75) | - | 0.652 (75) | 0.623 (73) |
| 10,000 | Complete | Koelsch | 3.413 (68) | - | 0.714 (68) | 0.981 (67) |
| 10,000 | No pairs | Laptop | 1.143 (75) | - | 0.478 (75) | 0.736 (74) |
| 10,000 | No pairs | Koelsch | 1.636 (68) | - | 0.751 (68) | 1.012 (67) |
| 10,000 | Half in pairs | Laptop | 1.064 (76) | 0.656 (75) | 0.299 (75) | 0.720 (75) |
| 10,000 | Half in pairs | Koelsch | 2.014 (68) | 0.970 (68) | 0.484 (68) | 1.082 (68) |
| 10,000 | All pairs | Laptop | 0.945 (76) | 0.105 (76) | 0.107 (77) | 0.676 (75) |
| 10,000 | All pairs | Koelsch | 2.422 (69) | 0.213 (69) | 0.212 (70) | 1.093 (68) |
| 100,000 | No pairs | Laptop | 11.806 (89) | - | 4.762 (89) | 7.784 (82) |
| 100,000 | No pairs | Koelsch | 16.569 (82) | - | 7.523 (82) | 10.081 (76) |
| 100,000 | Half in pairs | Laptop | 7.962 (98) | 4.811 (99) | 2.097 (98) | 6.545 (86) |
| 100,000 | Half in pairs | Koelsch | 20.141 (87) | 9.275 (87) | 4.850 (87) | 10.477 (79) |
| 100,000 | All pairs | Laptop | 6.720 (103) | 0.734 (102) | 0.743 (102) | 5.223 (90) |
| 100,000 | All pairs | Koelsch | 23.863 (94) | 2.132 (94) | 2.109 (93) | 10.954 (83) |

### 1,000 assignments

| Units | Design | Machine | cpp | cpp_pairs | cpp_smaller | libcoin |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 10,000 | Complete | Laptop | 0.293 (74) | - | 0.065 (74) | 0.062 (75) |
| 10,000 | Complete | Koelsch | 0.347 (68) | - | 0.073 (67) | 0.101 (67) |
| 10,000 | No pairs | Laptop | 0.116 (74) | - | 0.047 (75) | 0.072 (74) |
| 10,000 | No pairs | Koelsch | 0.167 (67) | - | 0.078 (67) | 0.105 (67) |
| 10,000 | Half in pairs | Laptop | 0.106 (75) | 0.071 (75) | 0.034 (75) | 0.074 (75) |
| 10,000 | Half in pairs | Koelsch | 0.209 (68) | 0.100 (68) | 0.055 (68) | 0.136 (67) |
| 10,000 | All pairs | Laptop | 0.097 (75) | 0.014 (76) | 0.014 (76) | 0.067 (75) |
| 10,000 | All pairs | Koelsch | 0.250 (69) | 0.031 (69) | 0.031 (69) | 0.114 (68) |
| 100,000 | No pairs | Laptop | 1.160 (88) | - | 0.478 (88) | 0.686 (84) |
| 100,000 | No pairs | Koelsch | 1.657 (81) | - | 0.771 (81) | 1.032 (76) |
| 100,000 | Half in pairs | Laptop | 1.461 (96) | 0.765 (97) | 0.421 (98) | 0.908 (86) |
| 100,000 | Half in pairs | Koelsch | 2.088 (87) | 0.997 (87) | 0.554 (87) | 1.084 (79) |
| 100,000 | All pairs | Laptop | 0.687 (102) | 0.108 (102) | 0.106 (104) | 0.508 (90) |
| 100,000 | All pairs | Koelsch | 2.488 (94) | 0.316 (94) | 0.355 (94) | 1.124 (83) |

## Complete randomization

On the laptop libcoin had the shorter median time at both draw
counts in the first comparison. We repeated that experiment
separately, rotating which method we ran first. We timed each
method six more times with seeds 901 through 906.

| Assignments | Machine | Public cpp_smaller | Private prototype | libcoin |
| ---: | --- | ---: | ---: | ---: |
| 1,000 | Laptop | 0.0365 (74) | 0.0485 (74) | 0.0420 (74) |
| 1,000 | Koelsch | 0.0740 (68) | 0.0730 (68) | 0.1025 (67) |
| 10,000 | Laptop | 0.3655 (74) | 0.3740 (74) | 0.4170 (74) |
| 10,000 | Koelsch | 0.7060 (68) | 0.7055 (68) | 0.9905 (67) |

The laptop ranking reversed at both draw counts. At 10,000 draws
the times for all three original seeds fell for both methods.
I would leave the laptop ranking for complete randomization open.
On Koelsch, we obtained the shorter median with `cpp_smaller` at
both draw counts in both comparisons with libcoin.

## Reproducing the comparisons

For each method and seed we obtained the same ordered sums and
final random number state on both machines. We reproduced the ordered sums of
the [private prototype](smaller-group-timing.md) in all 38 cases
we could compare. The [scripts and measurements](../dev/smaller-group/public/README.md)
give the individual times and the [credits](credits.md) identify
the sources of the algorithms.

We then [compared 10%, 50% and 90% treated](complete-fractions.md).
We obtained the shortest median times for fastRI at 50% treated.
We [compared 49%, 50% and 51% treated](near-balance.md) on both machines.
We [timed the private sampler](unequal-sampler.md) with unequal groups.
We [compared six more allocations and tested the public option](auto-sampler.md).

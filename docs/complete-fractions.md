# Complete randomization with 10%, 50% or 90% treated

We obtained the shortest median times with exactly half the units
treated. Only at 50% does fastRI use its [method for equal groups](complete-sampler.md).

## Full upper-tail tests

We kept the same 10,000 units and integer scores throughout.
For each method we computed the observed treated sum, sampled
assignments, computed the sums and calculated the upper-tail
p-value. We included ties and added the observation once.
For libcoin we included moment calculations and the time to
extract the simulated sums. We supplied the scores to both
packages. We did not time ranking or returning assignment matrices.

Each cell gives median seconds across seeds 901 through 906.
In parentheses we give the median peak memory of the whole R
process in MiB. We used [the same benchmark](public-sampler-timing.md)
on both machines.

| Assignments | Treated | Machine | cpp | cpp_smaller | libcoin |
| ---: | ---: | --- | ---: | ---: | ---: |
| 1,000 | 10% | Laptop | 0.0310 (73.7) | 0.0305 (74.1) | 0.0430 (73.8) |
| 1,000 | 10% | Koelsch | 0.0495 (67.3) | 0.0500 (67.4) | 0.1000 (67.0) |
| 1,000 | 50% | Laptop | 0.0135 (73.9) | 0.0180 (74.3) | 0.0430 (73.9) |
| 1,000 | 50% | Koelsch | 0.0330 (67.3) | 0.0330 (67.4) | 0.1015 (67.0) |
| 1,000 | 90% | Laptop | 0.1935 (74.0) | 0.0370 (73.8) | 0.0425 (73.5) |
| 1,000 | 90% | Koelsch | 0.3445 (67.6) | 0.0750 (67.6) | 0.1015 (67.1) |
| 10,000 | 10% | Laptop | 0.2940 (74.0) | 0.2930 (74.1) | 0.4185 (75.0) |
| 10,000 | 10% | Koelsch | 0.4655 (68.0) | 0.4645 (68.0) | 0.9765 (67.1) |
| 10,000 | 50% | Laptop | 0.1510 (74.0) | 0.1215 (74.1) | 0.4220 (74.2) |
| 10,000 | 50% | Koelsch | 0.3045 (67.9) | 0.3050 (67.8) | 0.9835 (67.3) |
| 10,000 | 90% | Laptop | 1.9330 (74.3) | 0.3780 (74.4) | 0.4185 (74.0) |
| 10,000 | 90% | Koelsch | 3.4015 (68.0) | 0.7055 (68.0) | 0.9905 (67.3) |

## When drawing controls saved time

At 90% treated, `cpp_smaller` drew 1,000 controls per assignment
where `cpp` drew 9,000 treated units. We added the 9,000 treated
scores directly with both methods to [preserve ties](assignment-theory.md#reproducibility-and-ties).
For 10,000 assignments we used $1-0.3780/1.9330=80\%$ less time
on the laptop and $1-0.7055/3.4015=79\%$ less on Koelsch,
rounded to whole percentages.

At 10% treated both fastRI options selected 1,000 treated units.
At 50% both generated fair labels in groups of 30 and switched
randomly selected labels until exactly 5,000 units were treated.
At both fractions we obtained the same ordered sums and the
same final random number state with the two options. We cannot
attribute timing differences there to sampling controls.

## The comparison with libcoin

With `cpp_smaller` we obtained a shorter median time than with
libcoin in every setting here. The smallest advantage at 10,000
assignments was on the laptop at 90% treated. We used
$1-0.3780/0.4185=9.7\%$ less time. In five of six runs we finished
sooner. At seed 904 we took 0.414 seconds versus 0.413 for libcoin.
In the [earlier study](public-sampler-timing.md#complete-randomization)
the laptop ranking changed when we repeated this design.

We saved [the scripts, individual times and checks](../dev/smaller-group/fractions/README.md).
We [compared 49%, 50% and 51% treated](near-balance.md) on both machines.
We [timed the private sampler](unequal-sampler.md) with unequal groups.
We [compared six more allocations and tested the public option](auto-sampler.md).

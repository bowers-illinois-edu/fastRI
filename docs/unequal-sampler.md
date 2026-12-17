# Drawing treatment labels for unequal groups

We tried the equal-group method at 49% and 51% treated in a
private copy. We later [compared six more allocations](auto-sampler.md)
before adding `cpp_auto` to fastRI 0.0.0.9006.

## Time for one upper-tail test

We used complete randomization of 10,000 units. We supplied integer
scores from -2 to 2. We timed the observed treated sum, 10,000
assignments, the simulated sums and the upper-tail p-value.
Each entry gives median seconds over seeds 901 through 906.
We used `cpp_smaller` in current fastRI.

| Machine | Treated | Current fastRI | Private sampler | libcoin |
| --- | ---: | ---: | ---: | ---: |
| Laptop | 49% | 1.0115 | 0.1795 | 0.4130 |
| Laptop | 50% | 0.1195 | 0.1565 | 0.4100 |
| Laptop | 51% | 1.0315 | 0.2200 | 0.4145 |
| Koelsch | 49% | 1.8695 | 0.3655 | 0.9825 |
| Koelsch | 50% | 0.3075 | 0.3055 | 0.9895 |
| Koelsch | 51% | 1.8720 | 0.3720 | 0.9820 |

At 49% and 51%, the private sampler finished before both other
methods for every seed on both machines. We saw the same ordering
with [1,000 assignments](../dev/smaller-group/near-balance/prototype/summary.csv).
For example, at 49% on the laptop we used
$1 - 0.1795 / 1.0115 = 82.3\%$ less time than current fastRI
and $1 - 0.1795 / 0.4130 = 56.5\%$ less time than libcoin.

At 50% we used the same sampling method in both builds.
We reproduced every sum and the final random state. The laptop
times varied from 0.119 to 0.215 seconds for the private sampler.
I would keep the existing code at 50%.

## What changed at 49% and 51%

At 49% we previously selected 4,900 treated units one at a time.
At 51% we did the same for 4,900 controls. In the private copy we
drew up to 30 fair labels at once. We then switched randomly chosen
units until we reached the requested number treated. The
[probability argument](near-balance.md#how-we-could-treat-4900-units)
applies to either allocation.

At a given seed we get different assignments when we change methods.
We used the R calculations in the [tests](../dev/smaller-group/near-balance/test-unequal.R)
to check the new C++ draws. For the timed runs we also drew the
labels again and recomputed every sum from those labels.
On each machine all $3 \times 6 \times (1000 + 10000) = 198000$
sums matched. We kept the public package unchanged during this experiment.

## Where to compare next

The farther we move from half, the more labels we expect to
switch. Meanwhile we need fewer draws to select the smaller group
directly. We can [calculate the number of draws](near-balance.md#when-would-we-save-work).
We need timings to choose between methods. We have measured speed
here only for one sum under complete randomization.

We saved the [code, measurements and reproduction commands](../dev/smaller-group/near-balance/prototype/README.md).

We [compared six more allocations and tested the public option](auto-sampler.md).

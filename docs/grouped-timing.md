# Timing grouped choices for the rank test

I recommend keeping the current samplers available for reproducing
published draws. I would test a separate option for grouping choices.
We saved time in several designs. In others we spent time planning
groups only to make the same individual choices as before.

## Four treated among 820

We [predicted](grouped-draws.md) that on average we would need
5.00 calls to R's generator with individual choices, 5.16 with
three choices then one and 4.00 with two pairs. The last option
took the least time on both machines.

We timed the upper-tail rank test for 10,000 assignments. Here
and below we report median milliseconds over three seeds. We
included the time to choose the groups. We computed the ranks
before timing.

| Machine | Individual | Three then one | Two pairs |
|---|---:|---:|---:|
| Laptop | 1.084 | 1.195 | 0.872 |
| Koelsch | 3.107 | 2.879 | 2.519 |

For two pairs the time fell by 1 - 0.872/1.084 = 20% on the
laptop and 1 - 2.519/3.107 = 19% on Koelsch. We saved time on
each of the three seeds at both 1,000 and 10,000 assignments.

## What changes with the design

We planned groups only in strata with more than 56 units where
both arms were present and differed in size. For 2 of 4,096 we chose two single draws. We still spent
time planning. For 10 of 100 we cut expected calls from 13.42 to
6.08. The median time fell only on the laptop. On Koelsch we saved
time on two of the three seeds despite a higher median.

| Treated | Laptop current | Laptop planned | Koelsch current | Koelsch planned |
|---|---:|---:|---:|---:|
| 2 of 4,096 | 0.417 | 0.465 | 1.510 | 1.595 |
| 10 of 100 | 1.825 | 0.783 | 4.721 | 4.906 |
| 10 of 10,000 | 2.933 | 1.409 | 5.837 | 4.067 |
| 100 of 4,000 | 9.356 | 7.396 | 27.952 | 24.036 |
| Mixed strata | 52.608 | 48.203 | 99.763 | 90.705 |

Of [11 designs](../dev/grouped-draws/summary.csv) at 10,000
assignments, the planned method took less time for the rank
test in 10 on the laptop and 9 on Koelsch. For returning labels
alone we saw lower median times in 10 on each computer. Some
differences were small. Others varied across seeds. For 816 of
820 treated, the planned method took 6.76, 6.81 and 26.42 ms
on the laptop. The load on Koelsch varied during the runs.
I would repeat close comparisons before choosing a default.

## Reproducibility

For each method on each machine we checked all
11 x 3 x (1,000 + 10,000) = 363,000 rank sums by replaying
the labels. The two computers agreed on the ordered labels,
final random states, ties and p-values. We [recovered the exact
stored values](../dev/grouped-draws/README.md#saving-p-values)
when two printed decimals differed. Changing the grouping can
change which assignments a seed gives.

Should we test a separate sampler that skips planning when it
cannot save calls to R's generator?

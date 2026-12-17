# Predicting times farther above 2,048 units

## What we will compare

Can we pick a faster method than the winner at 1,025 units by
accounting for how often R retries? We will compare 2,304, 3,072
and 3,840 units. We chose them because R rejects 43.75%, 25% and
6.25% of attempts respectively when choosing from the full stratum.

We use the four treated counts from [the earlier study](../2048/protocol.md)
at 2,048 units. We preserve the fractions as closely as possible,
rounding halves up. Each entry gives the number treated.

| Earlier count at 1,025 | At 2,048 | At 2,304 | At 3,072 | At 3,840 |
|---:|---:|---:|---:|---:|
| 320 | 640 | 720 | 960 | 1,200 |
| 330 | 660 | 743 | 990 | 1,238 |
| 440 | 880 | 990 | 1,320 | 1,650 |
| 451 | 902 | 1,015 | 1,353 | 1,691 |

## How we extend the prediction

In the previous experiment we added only one unit. We now have
to account for more units and for changes in how often R retries
during direct selection. We assume that the time apart from retries
grows in proportion to the number of units. We also assume that one
retry takes the same time across methods within a task and machine.
We will test those assumptions together.

Let $n$ be the number of units and $m$ the number in the smaller
group. At each selection from $s$ units, R needs an expected
$r(s)=2^{\lceil\log_2 s\rceil}/s-1$ retries. We count attempts
that R rejects before it returns an integer. When fastRI marks
units, it may have to propose several rows to switch one label.
Each such proposal requires another integer from R.

For direct selection, the expected number of retries per assignment is
$R(n,m)=\sum_{s=n-m+1}^n r(s)$. With either marking method it is
$R(n,m)=r(n)A_q(n,m)$, using the [expected number of proposals](../../../docs/sampler-switching.md)
for a start at probability $q$. R accepts every attempt when
generating the initial 30-bit integers.

For each task on each machine, we use the earlier increase in
time for the 1/2 start at 820 treated between 2,048 and 2,049
units. We divide that increase by the expected retries for the
1/2 start at 2,049 with 820 treated. Call this ratio $c$. At
2,048 there are no retries for this method.

For each method we start with its earlier time $T_0$ for
10,000 assignments of the corresponding $m_0$ at 2,048 units.
We subtract the estimated time for retries before scaling by
the size of the new design. Then we add the estimated time for
retries in that design. We predict seconds per 10,000 assignments.

$$
\widehat{T}(n,m) =
\frac{n}{2048}\{T_0-cR(2048,m_0)\}+cR(n,m).
$$

The factor of 10,000 is already in $c$ because we used a time
for 10,000 assignments and a retry count per assignment.

## How we will judge the choices

We will save predictions before collecting any new times. For
each of 12 designs we will measure the time to return labels,
one treated sum or three treated sums on the laptop and Koelsch.
We use the private build, numerical thread limits, random seeds
and checks from the [earlier experiment](../boundary/README.md).
We time all methods separately and use the median of three seeds.

Our primary comparison is between the predicted method and the
winner at 1,025 units for the same computer, task and row of the
table. We will report both the cases where they disagree and all
72 comparisons. We will also score the 32% and 43% rule.

For each rule we divide the time for its choice by the fastest
measured time. We count ratios within 1e-10 of one as ties for
fastest. We report the number of fastest choices and the largest
ratio. We will also count how often the predicted choice beats
the earlier winner head to head. We choose the first method in
the order direct, 3/8, 1/2 if predicted times tie.
